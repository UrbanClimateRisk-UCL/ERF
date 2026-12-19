"""Compare matched double-precision MPI/NetCDF ERF builds on one rank.

Run directly inside a CUDA allocation. Both builds read the same synthetic
inputs. The mapped sounding uses prescribed radiation. Optional --rrtmgp
selects live radiation at the Metgrid exchange cadence.

Only continuous CPU/CUDA fields allow round-off. The pointwise bound is
ATOL[field] + 1e-8 * abs(CPU), in native output units. Absolute floors cover
near-zero values, including sign changes in velocity and flux. Coordinates,
metadata, discrete fields, prescribed inputs and CUDA restart comparisons
are exact. These are regression limits for the short cases only.
"""
import argparse
import datetime as dt
import json
from pathlib import Path
import shutil
import subprocess

from netCDF4 import Dataset
import numpy as np

from check import HERE, PIN, check, digest, with_rrtmgp
import check_map as mapped
import check_metgrid as met


RTOL = 1.e-8
ATOL = {
    "density": 1.e-10, "qv": 1.e-12, "temp": 1.e-9, "pressure": 1.e-6,
    "x_velocity": 1.e-9, "y_velocity": 1.e-9, "z_velocity": 1.e-9,
    "suews_tair_c": 1.e-9, "suews_pressure_hpa": 1.e-8, "suews_wind_ms": 1.e-9,
    "suews_ustar": 1.e-10, "suews_qh": 1.e-7, "suews_qe": 1.e-7,
    "sw_flux_dn": 1.e-7, "lw_flux_dn": 1.e-7, "suews_heat_added": 1.e-5,
    "suews_evap_mm": 1.e-11, "suews_water_added": 1.e-11,
    "suews_rain_mm": 1.e-10, "suews_cumulative": 1.e-10, "precip_rain_accum": 1.e-10,
}


def prepare(root, kcl, terrain, rrtmgp):
    root.mkdir()
    mapped.write_sites(root, kcl)
    ids = met.IDS if terrain else mapped.IDS
    mapped.write_map(root / "map.nc", ids)
    ny, nx = ids.shape
    # Both existing verify() functions also launch multi-rank and negative
    # tests. Share their fixtures and readers, keeping just one deck per pair.
    skip = ("#", "erf.suews.grid_id", "erf.suews.yaml", "amr.n_cell",
            "geometry.prob_extent", "erf.input_sounding_file")
    if terrain:
        skip += ("erf.prob_name", "erf.init_type", "erf.sounding_type", "start_datetime",
                 "geometry.is_periodic", "erf.suews.diagnostics", "erf.plot_int_1")
    text = "\n".join(line for line in (HERE / "inputs").read_text().splitlines()
                     if not line.startswith(skip))
    text += f"""
amrex.verbose = 1
amrex.the_arena_is_managed = 0
amrex.the_arena_init_size = 268435456
amrex.use_gpu_aware_mpi = 0
amr.n_cell = {nx} {ny} 8
amr.max_grid_size = 8
amr.blocking_factor = 4
geometry.prob_extent = {1000*nx} {1000*ny} {1120 if terrain else 640}
erf.suews.grid_file = ../map.nc
erf.suews.yaml = ../shared.yml
erf.plot2d_file_1 = surface
erf.plotfile2d_type_1 = netcdf
erf.plot2d_int_1 = {150 if terrain else 75}
erf.plot2d_vars_1 = {' '.join(met.SURFACE if terrain else mapped.FIELDS)}
"""
    if terrain:
        met.weather(root / "start.nc", 12)
        met.weather(root / "next.nc", 18)
        text += f"""
erf.prob_name = Metgrid
erf.init_type = Metgrid
erf.nc_init_file_0 = ../start.nc ../next.nc
start_datetime = "2012-01-01 12:00:00"
geometry.is_periodic = 0 0 0
erf.terrain_type = StaticFittedMesh
erf.terrain_z_levels = 0 60 120 200 300 440 620 850 1120
erf.real_width = 3
erf.real_bdy_nudge_rho = true
erf.suews.diagnostics = false
erf.plot_int_1 = 150
erf.plot_file_1 = atmos
erf.plotfile_type_1 = netcdf
erf.plot_vars_1 = {' '.join(met.ATMOS)}
"""
        if rrtmgp:
            text = with_rrtmgp(text, root, rrtmgp, 150)
    else:
        (root / "sounding").symlink_to(HERE / "sounding")
        text += "erf.input_sounding_file = ../sounding\n"
    (root / "inputs").write_text(text)


def run(exe, root, backend, *options, suffix=""):
    name = backend + suffix
    print(f"Running {root.name}/{name}", flush=True)
    dest = met.simulate(exe, root, name, *options, ranks=1)
    log = dest / "run.log"
    lines = log.read_text().splitlines()
    check("MPI initialized with 1 MPI processes" in lines, f"expected one MPI rank in {log}")
    markers = ("CUDA initialized with", "HIP initialized with", "SYCL initialized with")
    devices = [s for s in lines if s.startswith(markers)]
    expected = ["CUDA initialized with 1 device."] if backend == "gpu" else []
    check(devices == expected, f"unexpected {backend} device initialisation {devices} in {log}")
    return dest


def check_stress_abort(exe, root, backend):
    """Excessive stress must stop the very next step, with a host diagnostic."""
    invalid = root / (backend + "_bad_stress")
    shutil.copytree(root / backend / "chk00225", invalid)
    # SUEWS persists skin temperature in field 0 and friction velocity in
    # field 9. Give the latter the identical grid but the former's values.
    # The unmodified restart above demonstrates that this checkpoint works.
    level = invalid / "Level_0"
    temperature = level / "LsmData0_H"
    stress = level / "LsmData9_H"
    check(temperature.is_file() and stress.is_file(), "missing held land fields")
    shutil.copyfile(temperature, stress)
    dest = met.simulate(exe, root, backend + "_unstable", f"erf.restart=../{invalid.name}",
                        error="SUEWS: unstable surface stress, reduce fixed_dt at ")
    log = (dest / "run.log").read_text()
    check("Restored SUEWS columns after 225 atmospheric steps" in log and
          "Coarse STEP 226 ends" not in log, "expected failure on first post-restart step")
    print(f"{root.name}/{backend} reported unstable stress at step 226", flush=True)


def compare_metadata(reference, actual, step, stream):
    name = f"{stream}{step:05d}_d01.nc"

    def attributes(obj):
        return {k: np.asarray(obj.getncattr(k)).tolist() for k in obj.ncattrs()}

    def schema(ds):
        return ({k: len(d) for k, d in ds.dimensions.items()}, attributes(ds),
                [(k, v.dimensions, v.dtype, attributes(v)) for k, v in ds.variables.items()])

    with Dataset(reference / name) as a, Dataset(actual / name) as b:
        check(len(a.dimensions["num_blocks"]) > 1, f"expected multiple boxes in {reference/name}")
        check(schema(a) == schema(b), f"NetCDF metadata mismatch in {actual/name}")
        for key in ("probLo", "probHi", "Geom.smallend", "Geom.bigend", "CellSize",
                    "x_grid", "y_grid", "z_grid"):
            np.testing.assert_array_equal(b[key][:], a[key][:], err_msg=f"{actual/name} {key}")


def compare_checkpoint(reference, actual, step, terrain, live, feedback, exact):
    a, b = (path / f"chk{step:05d}" for path in (reference, actual))
    for name in ("Header", "lsm_step", "suews_restart/Header"):
        check((a / name).read_bytes() == (b / name).read_bytes(), f"changed {b/name}")
    check((b / "lsm_step").read_text().split() == [str(step)], f"wrong LSM clock in {b}")
    ids = met.IDS if terrain else mapped.IDS
    origin = dt.datetime(2012, 1, 1, 12) if terrain else dt.datetime(2012, 1, 1, 11, 45)
    epoch = int(origin.replace(tzinfo=dt.timezone.utc).timestamp())
    header, applied = (b / "suews_restart/Header").read_text().splitlines()
    prefix = f"ERF_SUEWS_{4 if terrain else 3} 0 {step} 150 {epoch} 0 {int(feedback)} {int(live)} "
    check(header.startswith(prefix) and applied == str(int(feedback)), f"wrong clock or mode in {b}")
    last = origin + dt.timedelta(seconds=300*(step // 150))
    sha = digest(actual.parent / "shared.yml")
    for j, i in np.ndindex(ids.shape):
        name = f"suews_restart/{i}_{j}.json"
        if exact:
            check(digest(a / name) == digest(b / name), f"changed native state in {b/name}")
        else:
            # The native evolution and its checksum depend on the forcing.
            # Check the adapter identity and clock independently on both sides.
            expected = dict(version=1, suews=PIN, grid_id=ids[j, i], yaml_sha256=sha,
                            last=[2012, 1, last.hour, last.minute])
            for path in (a / name, b / name):
                p = json.loads(path.read_text())["payload"]
                check(p.pop("checkpoint") and p == expected, f"wrong native state or clock in {path}")
    if exact:
        # Single rank, identical box order. These FABs contain no ghost cells.
        for field in ("Cell", "XFace", "YFace", "ZFace", *(f"LsmData{n}" for n in range(12))):
            name = f"Level_0/{field}_D_00000"
            check(digest(a / name) == digest(b / name), f"changed {b/name}")
        name = "suews_restart/Exchange_D_00000"
        check(digest(a / name) == digest(b / name), f"changed {b/name}")


def compare(reference, actual, expected, observed, terrain, live, *, exact=False, feedback=True):
    maxima = {}
    for (step, stream), data in observed.items():
        compare_metadata(reference, actual, step, stream)
        for key, value in data.items():
            target = expected[step, stream][key]
            label = f"{actual} {step} {stream} {key}"
            if (exact or key not in ATOL or (not live and key in ("sw_flux_dn", "lw_flux_dn"))
                    or np.all(target == -999)):
                np.testing.assert_array_equal(value, target, err_msg=label)
            else:
                np.testing.assert_allclose(value, target, rtol=RTOL, atol=ATOL[key],
                                           equal_nan=False, err_msg=label)
                maxima[key] = max(maxima.get(key, 0.), np.max(abs(value - target)))
    for step in ((450,) if exact else (225, 450)):
        compare_checkpoint(reference, actual, step, terrain, live, feedback, exact)
    if exact:
        print(f"{actual.parent.name}/{actual.name} restart matches the uninterrupted run exactly")
    else:
        print(f"{actual.parent.name}/{actual.name} maximum absolute differences from CPU",
              " ".join(f"{key}={value:.3g}" for key, value in maxima.items()))


def mapped_plots(dest, resumed=False):
    plots = {n: mapped.surface(dest, n) for n in range(225 if resumed else 0, 451, 75)}
    if not resumed:
        mapped.check_trace(dest, plots)
        check(np.ptp(plots[150]["suews_qh"]) > 1.e-8, f"no site contrast in {dest}")
    for n in (225, 375):
        if n - 75 in plots:
            for key in mapped.FIELDS:
                np.testing.assert_array_equal(plots[n][key], plots[n-75][key], err_msg=key)
    return {(n, "surface"): data for n, data in plots.items()}


def metgrid_plots(dest, live, resumed=False, feedback_on=None):
    plots = {}
    prev = None
    for n in range(300 if resumed else 0, 451, 150):
        s = plots[n, "surface"] = met.snapshot(dest, n, "surface")
        a = plots[n, "atmos"] = met.snapshot(dest, n, "atmos")
        np.testing.assert_array_equal(s["mapfac"][0], met.MAP.astype("f4"))
        np.testing.assert_array_equal(s["landmask"], 1)
        if feedback_on is not None:
            on = feedback_on[n, "atmos"]
            if n <= 150:
                for key in a:
                    np.testing.assert_array_equal(a[key], on[key], err_msg=key)
            else:
                for key in ("temp", "x_velocity", "y_velocity", "qv"):
                    check(np.max(abs(a[key][0] - on[key][0])) > 1.e-9, f"missing response in {key}")
        if n == 0:
            met.boundary_pressure(dest, a)
            h = a["height"][0] - met.HEIGHT.astype("f4")
            ps = a["pressure"][0] + h*a["density"][0]*(1 + a["qv"][0])*9.81
            np.testing.assert_allclose(ps, met.PSFC.astype("f4"), atol=1.e-7, rtol=0)
            for key in met.SURFACE:
                if key.startswith("suews_") or key in ("sw_flux_dn", "lw_flux_dn"):
                    np.testing.assert_array_equal(s[key], -999., err_msg=key)
            continue
        for key in met.SURFACE:
            check((s[key] != -999).all(), f"missing {key} in {dest} at {n}")
        np.testing.assert_array_equal(s["suews_grid_id"][0], met.IDS)
        np.testing.assert_array_equal(s["suews_exchange_time"], 2*n)
        z = a["height"] - s["height"]
        weight = (40 - z[0]) / (z[1] - z[0])
        p = a["pressure"][0] + weight*(a["pressure"][1] - a["pressure"][0])
        np.testing.assert_allclose(s["suews_pressure_hpa"][0], p/100, rtol=0, atol=1.e-9)
        if not resumed:
            active = feedback_on is None and prev is not None
            np.testing.assert_allclose(s["suews_heat_added"], 300*prev["suews_qh"] if active else 0,
                                       rtol=0, atol=1.e-5)
            np.testing.assert_allclose(s["suews_water_added"], prev["suews_evap_mm"] if active else 0,
                                       rtol=0, atol=1.e-12)
            accum = s["precip_rain_accum"]
            rain = accum - (prev["precip_rain_accum"] if prev else 0.)
            check(rain.max() > 1.e-4 and rain.min() >= 0, f"expected rain in {dest} at {n}")
            np.testing.assert_allclose(s["suews_cumulative"], accum, rtol=0, atol=1.e-10)
            np.testing.assert_allclose(s["suews_rain_mm"], rain, rtol=0, atol=1.e-10)
        prev = s
    if live and not resumed:
        check((dest / "run.log").read_text().count("Radiation advancing level") == 3,
              f"expected three radiation solves in {dest}")
        for key in ("sw_flux_dn", "lw_flux_dn"):
            check(np.ptp(prev[key]) > 0 and prev[key].min() > 0, f"expected varying {key}")
    return plots


def verify(cpu, gpu, kcl, output, rrtmgp, workers=1):
    check(workers > 0, "workers must be positive")
    check(not cpu.samefile(gpu), "supply distinct CPU and CUDA executables")
    output.mkdir(parents=True, exist_ok=False)
    for name, exe in (("cpu", cpu), ("gpu", gpu)):
        link = subprocess.check_output(["ldd", exe], text=True)
        (output / f"{name}-ldd.log").write_text(link)
        check("liberf_suews.so" in link and "not found" not in link, f"missing library for {exe}")
    for terrain in (False, True):
        root = output / ("metgrid" if terrain else "mapped")
        live = terrain and rrtmgp is not None
        prepare(root, kcl, terrain, rrtmgp)
        host = run(cpu, root, "cpu")
        option = f"erf.suews.workers={workers}"
        device = run(gpu, root, "gpu", option)
        if workers > 1:
            check(f"workers per rank = {workers}" in (device / "run.log").read_text(),
                  "missing SUEWS worker setting")
        cpu_on = metgrid_plots(host, live) if terrain else mapped_plots(host)
        gpu_on = metgrid_plots(device, live) if terrain else mapped_plots(device)
        compare(host, device, cpu_on, gpu_on, terrain, live)
        restart = ["erf.restart=../gpu/chk00225"]
        if terrain:
            restart.append("erf.erfbdy_file=../gpu/erfbdy")
        resumed = run(gpu, root, "gpu", *restart, suffix="_resumed")
        check("Restored SUEWS columns after 225 atmospheric steps" in (resumed / "run.log").read_text(),
              f"missing mid-window restart in {resumed}")
        restored = metgrid_plots(resumed, live, resumed=True) if terrain else mapped_plots(resumed, True)
        compare(device, resumed, gpu_on, restored, terrain, live, exact=True)
        if not terrain:
            check_stress_abort(cpu, root, "cpu")
            check_stress_abort(gpu, root, "gpu")
        if terrain:
            off = "erf.suews.feedback=false"
            host_off = run(cpu, root, "cpu", off, suffix="_off")
            device_off = run(gpu, root, "gpu", off, option, suffix="_off")
            compare(host_off, device_off, metgrid_plots(host_off, live, feedback_on=cpu_on),
                    metgrid_plots(device_off, live, feedback_on=gpu_on), terrain, live, feedback=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("cpu", "gpu", "yaml", "output", "rrtmgp"):
        parser.add_argument("--" + option, type=Path, required=option != "rrtmgp")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    verify(args.cpu.resolve(), args.gpu.resolve(), args.yaml, args.output.resolve(), args.rrtmgp, args.workers)
