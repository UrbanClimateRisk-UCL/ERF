"""Check ERF's two surface writers with the optional exchange trace disabled."""
import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess

from netCDF4 import Dataset
import numpy as np

from check import HERE, check, fab

# Deliberately mix catalogue order, native ERF and land-surface fields.
SCHEME = ("suews_qh suews_exchange_time sw_flux_dn lw_flux_dn suews_rain_mm "
          "suews_qe suews_evap_mm suews_qh_applied suews_heat_added suews_water_added "
          "suews_ustar suews_feedback albedo t_sfc suews_tsurf_c suews_lw_up").split()
FLUX = "sens_flux laten_flux sensible_heat_flux latent_heat_flux".split()
SOURCE = "surface_diagnostic_source"
FIELDS = SCHEME + FLUX + [SOURCE]
STEPS = range(0, 451, 75)


def read(directory, step, nx=4, dual=False):
    with Dataset(directory / f"surface{step:05d}_d01.nc") as ds:
        check(ds.current_time == 2 * step and ds.number_variables == len(FIELDS), "plot clock or count")
        origin = "23:55:00" if directory.name == "cold" else "11:45:00"
        check(ds.current_time_units == f"seconds since 2012-01-01 {origin} UTC", "wrong origin")
        for axis, coords in (("x", np.tile(np.arange(nx), 4)),
                             ("y", np.repeat(np.arange(4), nx))):
            np.testing.assert_array_equal(ds[axis + "_grid"][:], 1000 * (coords + 0.5))
        np.testing.assert_array_equal(ds["z_grid"][:], 40.)
        fields = {}
        for name in FIELDS:
            var = ds[name]
            check(var.dimensions == ("nz", "ny", "nx") and var.shape == (1, 4, nx), name)
            check(bool(var.units) and bool(var.long_name), name)
            if name != SOURCE:
                check(var.missing_value == -999., name)
            else:
                check("missing_value" not in var.ncattrs(), "source 0 is a valid code")
            var.set_auto_mask(False)
            fields[name] = var[0]
            check(np.isfinite(fields[name]).all(), name)
        if dual:
            plot = directory / f"native{step:05d}"
            meta = json.loads((plot / "2DMetadata.json").read_text())["variables"]
            header = (plot / "Header").read_text().splitlines()
            check([m["name"] for m in meta] == header[2:2 + len(FIELDS)], "AMReX order")
            check({m["name"] for m in meta} == set(FIELDS), "AMReX fields")
            data = np.array(fab(plot, "Cell")).reshape(len(meta), 4, nx)
            for k, m in enumerate(meta):
                name = m["name"]
                check(m["component_index"] == k and ds[name].units == m["units"]
                      and ds[name].long_name == m["long_name"], name)
                np.testing.assert_array_equal(data[k], fields[name], err_msg=name)
        return fields


def check_timing(directory, enabled):
    previous = None
    for step in STEPS:
        fields = read(directory, step, dual=True)
        active = enabled and step > 150
        np.testing.assert_array_equal(fields[SOURCE], 2 if active else 0)
        if active:
            np.testing.assert_array_equal(fields["sensible_heat_flux"], 1004.5 * fields["sens_flux"])
            np.testing.assert_array_equal(fields["latent_heat_flux"], 2.5e6 * fields["laten_flux"])
            np.testing.assert_allclose(fields["laten_flux"] * 300, previous["suews_evap_mm"],
                                       atol=1e-11, rtol=0)
        else:
            for name in FLUX:
                np.testing.assert_array_equal(fields[name], -999.)
        if step < 150:
            for name in SCHEME:
                np.testing.assert_array_equal(fields[name], -999.)
            continue
        check(all((fields[name] != -999).all() for name in SCHEME), "missing exchange")
        if step % 150:
            for name in SCHEME:
                np.testing.assert_array_equal(fields[name], previous[name], err_msg=name)
            continue
        np.testing.assert_array_equal(fields["suews_exchange_time"], 2 * step)
        np.testing.assert_array_equal(fields["suews_feedback"], float(enabled))
        np.testing.assert_array_equal(fields["sw_flux_dn"], [200, 220, 210][step // 150 - 1])
        heat = previous["suews_qh"] if active else 0.
        water = previous["suews_evap_mm"] if active else 0.
        np.testing.assert_allclose(fields["suews_heat_added"], 300 * heat, rtol=0, atol=1e-5)
        np.testing.assert_allclose(fields["suews_qh_applied"], heat, rtol=0, atol=1e-7)
        np.testing.assert_allclose(fields["suews_water_added"], water, rtol=0, atol=1e-11)
        lw = 0.98 * 5.670374419e-8 * fields["t_sfc"]**4 + 0.02 * fields["lw_flux_dn"]
        np.testing.assert_allclose(lw, fields["suews_lw_up"], atol=1e-9, rtol=0)
        previous = fields


def verify(exe, site, root):
    root.mkdir(parents=True, exist_ok=False)
    launcher = shlex.split(os.environ.get("MPIEXEC", "mpiexec"))

    def run(name, *opts, dual=False, ranks=1, invalid=None):
        dest = root / name
        dest.mkdir()
        (dest / "sounding").symlink_to(HERE / "sounding")
        (dest / "kcl.yml").symlink_to(site.resolve())
        cmd = [*launcher, "-n", str(ranks)] if ranks > 1 else []
        cmd += [str(exe.resolve()), str(HERE / "inputs"), "erf.suews.diagnostics=false", *opts]
        for n, prefix, fmt in [(1, "surface", "netcdf"), (2, "native", "amrex")][:2 if dual else 1]:
            cmd.extend([f"erf.plot2d_int_{n}=75", f"erf.plot2d_file_{n}={prefix}",
                        f"erf.plotfile2d_type_{n}={fmt}", f"erf.plot2d_vars_{n}=" + " ".join(FIELDS)])
        path = dest / "run.log"
        with path.open("w") as log:
            r = subprocess.run(cmd, cwd=dest, stdout=log, stderr=subprocess.STDOUT, timeout=300)
        text = path.read_text()
        check("SUEWS_EXCHANGE " not in text, "unexpected text trace")
        if invalid:
            check(r.returncode != 0 and invalid in text, f"expected {invalid}, see {path}")
        else:
            check(r.returncode == 0 and "finalized" in text, f"run failed, see {path}")
        return dest

    on = run("on", dual=True)
    check_timing(on, True)
    check_timing(run("off", "erf.suews.feedback=false", dual=True), False)
    print("AMReX and NetCDF agree with feedback on and off, including between exchanges")

    # Exercise real cooling outside the range of the Noah-MP sentinel filter.
    (root / "dry").write_text("1000 285 4\n0 285 4 4 1\n640 288 4 4 1\n")
    cold = run("cold", 'start_datetime="2012-01-01 23:55:00"', "erf.input_sounding_file=../dry",
               "erf.suews.sw_down=0 0 0", "erf.suews.lw_down=100 100 100")
    cooling = read(cold, 300)["suews_heat_added"]
    check((cooling < -9990).all(), "masked cooling")
    np.testing.assert_allclose(cooling, 300 * read(cold, 150)["suews_qh"], rtol=0, atol=1e-5)

    layout = ["amr.n_cell=16 4 8", "geometry.prob_extent=16000 4000 640",
              "amr.max_grid_size=8", "amr.blocking_factor=4"]
    two = run("two", *layout, ranks=2)
    resumed = run("resumed", *layout, "erf.restart=../two/chk00225")
    for step in range(225, 451, 75):
        before, after = read(two, step, nx=16), read(resumed, step, nx=16)
        for name in FIELDS:
            np.testing.assert_array_equal(before[name], after[name], err_msg=f"{step} {name}")
    print("Grid coordinates and all fields match across a two-to-one-rank restart during rain")

    # Emulate the previous format without a diagnostic snapshot. The first
    # resumed plot must be missing, then the normal trajectory must recover.
    old = root / "old"
    shutil.copytree(on / "chk00225", old, ignore=shutil.ignore_patterns("Exchange_*"))
    header = old / "suews_restart/Header"
    line = header.read_text().splitlines()[0]
    check(line.startswith("ERF_SUEWS_3 ") and " suews_wind_ms" in line, "unexpected version")
    header.write_text(line.split(" suews_wind_ms")[0].replace("ERF_SUEWS_3 ", "ERF_SUEWS_2 ") + "\n")
    legacy = run("legacy", "erf.restart=../old")
    values = read(legacy, 225)
    for name in SCHEME + FLUX:
        np.testing.assert_array_equal(values[name], -999.)
    np.testing.assert_array_equal(values[SOURCE], 0)
    for step in (300, 375, 450):
        original, restored = read(on, step), read(legacy, step)
        for name in FIELDS:
            np.testing.assert_array_equal(original[name], restored[name], err_msg=name)
    header.write_text(line + " wrong_schema\n1\n")
    run("wrong_schema", "erf.restart=../old", invalid="incompatible restart header")
    print("Large cooling, legacy checkpoint recovery and schema rejection passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("exe", "site", "root"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    verify(args.exe, args.site, args.root)
