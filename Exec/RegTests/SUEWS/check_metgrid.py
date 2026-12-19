"""Exercise a small three-dimensional SUEWS case without external weather data."""
import argparse
from pathlib import Path
import os
import shlex
import subprocess

from netCDF4 import Dataset
import numpy as np

from check import HERE, check, with_rrtmgp
from check_map import write_map, write_sites


NX, NY = 16, 12
Y, X = np.indices((NY, NX))
IDS = np.where((X + 2*Y) % 5 == 0, 17, 1)
HEIGHT = 6.0 + 0.3*X + 3*np.cos(0.7*Y)
MAP = 0.998 + 1.e-5*X + 2.e-5*Y
PSFC = 101700 * np.exp(-HEIGHT/8500)
SURFACE = ("suews_grid_id suews_exchange_time suews_tair_c suews_wind_ms suews_pressure_hpa "
           "sw_flux_dn lw_flux_dn suews_qh suews_evap_mm suews_heat_added suews_water_added "
           "suews_rain_mm suews_cumulative precip_rain_accum mapfac landmask").split()
ATMOS = "density temp pressure x_velocity y_velocity z_velocity qv".split()


def weather(path, hour):
    """Create two WPS records. Even the lowest level varies in both directions."""
    levels = np.arange(100., 1600., 100.)
    z = np.concatenate([HEIGHT[None], np.broadcast_to(levels[:, None, None],
                                                       (len(levels), NY, NX))])
    with Dataset(path, "w") as ds:
        ds.setncattr("WEST-EAST_GRID_DIMENSION", np.int32(NX + 1))
        ds.setncattr("SOUTH-NORTH_GRID_DIMENSION", np.int32(NY + 1))
        ds.DX = ds.DY = np.float32(1000)
        for name, count in dict(Time=1, DateStrLen=19, west_east=NX, south_north=NY,
                                west_east_stag=NX+1, south_north_stag=NY+1,
                                num_metgrid_levels=len(z)).items():
            ds.createDimension(name, count)
        stamp = f"2012-01-01_{hour:02}:00:00"
        ds.createVariable("Times", "S1", ("Time", "DateStrLen"))[0] = list(stamp)

        def field(name, values, volume=False, stagger=None):
            dims = ["Time"] + (["num_metgrid_levels"] if volume else [])
            dims += ["south_north_stag" if stagger == "y" else "south_north",
                     "west_east_stag" if stagger == "x" else "west_east"]
            ds.createVariable(name, "f4", dims)[0] = values

        # Deliberately supersaturate a layer aloft to exercise sedimentation
        # and the rain counter across the mid-exchange checkpoint.
        rh = np.where((z >= 400) & (z <= 800), 130., 67+0.01*z)
        for key, a in dict(GHT=z, PRES=101700*np.exp(-z/8500), TT=290-0.005*z, RH=rh).items():
            field(key, a, volume=True)
        field("UU", 4+hour/6+0.002*z[:, :, :1], True, "x")
        field("VV", 3+0.001*z[:, :1, :], True, "y")
        for key, a in dict(PSFC=PSFC-60*(hour-12), MAPFAC_M=MAP, HGT_M=HEIGHT, LANDMASK=1,
                           XLAT_M=51+Y/100, XLONG_M=-0.2+X/100, SKINTEMP=290).items():
            field(key, a)
        field("MAPFAC_U", np.pad(MAP, ((0, 0), (0, 1)), "edge"), stagger="x")
        field("MAPFAC_V", np.pad(MAP, ((0, 1), (0, 0)), "edge"), stagger="y")


def simulate(exe, root, name, *options, ranks=1, error=None):
    dest = root / name
    dest.mkdir()
    launcher = shlex.split(os.environ.get("MPIEXEC", "mpiexec"))
    cmd = [*launcher, "-n", str(ranks)] if ranks > 1 else []
    cmd += [str(exe), "../inputs", *options]
    log = dest / "run.log"
    with log.open("w") as stream:
        rc = subprocess.run(cmd, cwd=dest, stdout=stream,
                            stderr=subprocess.STDOUT, timeout=300).returncode
    text = log.read_text()
    if error:
        check(rc != 0 and error in text, f"expected {error}, see {log}")
    else:
        check(rc == 0 and "finalized" in text, f"run failed, see {log}")
    return dest


def snapshot(path, step, stream):
    name = path / f"{stream}{step:05d}_d01.nc"
    with Dataset(name) as ds:
        check(ds.current_time == 2*step and
              ds.current_time_units == "seconds since 2012-01-01 12:00:00 UTC", str(name))
        shape = (1 if stream == "surface" else 8, NY, NX)
        for key, a in (("x_grid", X), ("y_grid", Y)):
            np.testing.assert_array_equal(ds[key][:].reshape(shape),
                                          np.broadcast_to(1000*(a+0.5), shape))
        keys = SURFACE if stream == "surface" else ATMOS
        data = {key: np.asarray(ds[key][:]) for key in keys}
        data["height"] = ds["z_grid"][:].reshape(shape)
        own = "z_surf" if stream == "surface" else "z_phys"
        if own in ds.variables:
            np.testing.assert_array_equal(ds[own][:], data["height"])
        for key, a in data.items():
            check(a.shape == shape and np.all(np.isfinite(a)) and np.max(abs(a)) < 1.e8,
                  f"{name} {key}")
        return data


def boundary_pressure(run, data):
    """Use the three independent boundary fields to recover each input PSFC."""
    for index in (0, 1):
        path = run / "erfbdy" / f"Time_{index:06d}"

        def face(component):
            with (path / f"BdyData_xlo_var{component}").open("rb") as stream:
                header = stream.readline()
                check(header.startswith(b"FAB") and b"(8 7 6 5 4 3 2 1)" in header,
                      "expected a little-endian double FAB")
                return np.fromfile(stream, dtype="<f8").reshape(8, NY, 3)[0]

        theta, qv, density = (face(n) for n in (2, 3, 4))
        p = 1.e5 * (density*287*theta*(1 + qv*461.505/287)/1.e5)**1.4
        h = data["height"][0, :, :3] - HEIGHT.astype("f4")[:, :3]
        predicted = p + density*(1 + qv)*9.81*h
        expected = (PSFC-360*index).astype("f4")[:, :3]
        np.testing.assert_allclose(predicted, expected, atol=1.e-7, rtol=0)


def verify(exe, kcl, root, rrtmgp=None):
    root.mkdir(parents=True)
    write_sites(root, kcl)
    write_map(root / "map.nc", IDS)
    weather(root / "start.nc", 12)
    weather(root / "next.nc", 18)
    skip = ("erf.prob_name", "erf.init_type", "erf.sounding_type", "erf.input_sounding_file",
            "erf.suews.grid_id", "erf.suews.yaml", "erf.suews.diagnostics", "start_datetime",
            "geometry.", "amr.n_cell", "erf.plot_int_1")
    text = "\n".join(line for line in (HERE / "inputs").read_text().splitlines()
                     if not line.startswith(("#", *skip)))
    if rrtmgp:
        text = with_rrtmgp(text, root, rrtmgp, 150)
    (root / "inputs").write_text(text + f"""
erf.prob_name = Metgrid
erf.init_type = Metgrid
erf.nc_init_file_0 = ../start.nc ../next.nc
start_datetime = "2012-01-01 12:00:00"
geometry.is_periodic = 0 0 0
geometry.prob_extent = 16000 12000 1120
amr.n_cell = {NX} {NY} 8
amr.blocking_factor = 4
amr.max_grid_size = 8
erf.terrain_type = StaticFittedMesh
erf.terrain_z_levels = 0 60 120 200 300 440 620 850 1120
erf.real_width = 3
erf.real_bdy_nudge_rho = true
erf.suews.grid_file = ../map.nc
erf.suews.yaml = ../shared.yml
erf.suews.diagnostics = false
erf.plot_int_1 = 150
erf.plot_file_1 = atmos
erf.plotfile_type_1 = netcdf
erf.plot_vars_1 = {' '.join(ATMOS)} z_phys
erf.plot2d_int_1 = 150
erf.plot2d_file_1 = surface
erf.plotfile2d_type_1 = netcdf
erf.plot2d_vars_1 = {' '.join(SURFACE)} z_surf
""")
    on = simulate(exe, root, "on", ranks=2)
    off = simulate(exe, root, "off", "erf.suews.feedback=false")
    resumed = simulate(exe, root, "resumed", "erf.restart=../on/chk00225",
                       "erf.erfbdy_file=../on/erfbdy", "erf.plot_vars_1=" + " ".join(ATMOS),
                       "erf.plot2d_vars_1=" + " ".join(SURFACE))
    prev = None
    for step in (0, 150, 300, 450):
        s = snapshot(on, step, "surface")
        a = snapshot(on, step, "atmos")
        b = snapshot(off, step, "atmos")
        np.testing.assert_array_equal(s["mapfac"][0], MAP.astype("f4"))
        np.testing.assert_array_equal(s["landmask"], 1)
        z = a["height"] - s["height"]
        check(np.min(np.diff(z, axis=0)) > 0 and np.ptp(s["height"]) > 1, "flat terrain")
        if step == 0:
            boundary_pressure(on, a)
            ps = (a["pressure"][0] + (a["height"][0] - HEIGHT.astype("f4"))
                  * a["density"][0]*(1+a["qv"][0])*9.81)
            np.testing.assert_allclose(ps, PSFC.astype("f4"), atol=1.e-7, rtol=0)
        if step <= 150:
            for key in a:
                np.testing.assert_array_equal(a[key], b[key])
        else:
            for key in ("temp", "x_velocity", "y_velocity", "qv"):
                check(np.max(abs(a[key][0]-b[key][0])) > 1.e-9, f"missing feedback in {key}")
            for stream, expected in (("surface", s), ("atmos", a)):
                actual = snapshot(resumed, step, stream)
                for key in expected:
                    np.testing.assert_array_equal(actual[key], expected[key], err_msg=key)
        if step == 0:
            continue
        np.testing.assert_array_equal(s["suews_grid_id"][0], IDS)
        np.testing.assert_array_equal(s["suews_exchange_time"], 2*step)
        np.testing.assert_allclose(s["suews_heat_added"], 300*prev["suews_qh"] if prev else 0,
                                   rtol=0, atol=1.e-5)
        np.testing.assert_allclose(s["suews_water_added"], prev["suews_evap_mm"] if prev else 0,
                                   rtol=0, atol=1.e-12)
        accum = s["precip_rain_accum"]
        np.testing.assert_allclose(s["suews_cumulative"], accum, rtol=0, atol=1.e-10)
        rain = accum - (prev["precip_rain_accum"] if prev else 0.)
        check(np.max(rain) > 1.e-4 and np.min(rain) >= 0, "expected measurable rain")
        np.testing.assert_allclose(s["suews_rain_mm"], rain, rtol=0, atol=1.e-10)
        weight = (40-z[0]) / (z[1]-z[0])

        def sample(key):
            return a[key][0] + weight*(a[key][1]-a[key][0])

        for field, value in (("tair_c", sample("temp")-273.15),
                             ("pressure_hpa", sample("pressure")/100),
                             ("wind_ms", np.hypot(sample("x_velocity"), sample("y_velocity")))):
            np.testing.assert_allclose(s["suews_"+field][0], value, rtol=0, atol=1.e-9)
        prev = s
    if rrtmgp:
        log = (on / "run.log").read_text()
        check(log.count("Radiation advancing level") == 3, "one radiation solve per exchange")
        for var in ("sw_flux_dn", "lw_flux_dn"):
            check(np.ptp(s[var]) > 0 and s[var].min() > 0, "expected spatially varying " + var)
        simulate(exe, root, "wrong_radiation", "erf.rad_freq_in_steps=10",
                 error="RRTMGP requires every step")
        simulate(exe, root, "changed_stride", "erf.restart=../on/chk00225",
                 "erf.erfbdy_file=../on/erfbdy", "erf.rad_freq_in_steps=1",
                 error="incompatible restart header")
    simulate(exe, root, "wrong_density", "erf.restart=../on/chk00225",
             "erf.erfbdy_file=../on/erfbdy", "erf.real_bdy_nudge_rho=false",
             error="Regenerate erfbdy")
    # A fresh Metgrid column starts at the ground even without a land
    # scheme, density nudging or surface output.
    simulate(exe, root, "split_column", "erf.land_surface_model=None",
             "erf.real_bdy_nudge_rho=false", "erf.plot2d_int_1=-1",
             "amr.max_grid_size_z=4", error="Metgrid requires full-height boxes")
    simulate(exe, root, "too_high", "erf.terrain_z_levels=0 100 180 260 340 440 620 850 1120",
             error="unbracketed measurement height")
    with Dataset(root / "next.nc", "r+") as ds:
        ds["LANDMASK"][0, 3, 10] = 0
    simulate(exe, root, "later_water", error="requires LANDMASK = 1")
    with Dataset(root / "next.nc", "r+") as ds:
        ds["LANDMASK"][0, 3, 10] = 1
        ds.renameVariable("PSFC", "no_PSFC")
    simulate(exe, root, "later_pressure", error="require PSFC at every time")
    with Dataset(root / "start.nc", "r+") as ds:
        ds.renameVariable("RH", "no_RH")
    simulate(exe, root, "absent_rh", error="requires RH")
    # Metgrid has no WRF low-file clock. The last SKINTEMP must not
    # override the initial MOST temperature when an SST field is present.
    for hour in (12, 18):
        path = root / f"most-{hour}.nc"
        weather(path, hour)
        with Dataset(path, "r+") as ds:
            ds.createVariable("SST", "f4", ds["SKINTEMP"].dimensions)[:] = 287.
            ds["SKINTEMP"][:] = 290. if hour == 12 else 305.
    most = simulate(exe, root, "most", "max_step=1", "erf.land_surface_model=None",
                    "erf.nc_init_file_0=../most-12.nc", "../most-18.nc",
                    "zlo.type=surface_layer", "erf.most.zref=40", "erf.most.surf_temp=295",
                    "erf.les_type=Smagorinsky", "erf.Cs=0.1", "erf.plot2d_vars_1=t_surf")
    with Dataset(most / "surface00000_d01.nc") as ds:
        np.testing.assert_array_equal(ds["t_surf"][:], 295.)
    print("Metgrid pressure, terrain, sampling, feedback and rainy 2-to-1 restart verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("exe", "kcl", "root"):
        parser.add_argument(opt, type=Path)
    parser.add_argument("--rrtmgp", type=Path)
    args = parser.parse_args()
    verify(args.exe.resolve(), args.kcl, args.root, args.rrtmgp)
