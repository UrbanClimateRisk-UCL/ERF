"""Check native London NetCDF streams, exchange budgets and the lower atmosphere."""
import argparse
import json
from datetime import timedelta
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

from london import DX, INTERIOR, NX, NY, START, VARIANTS

UTC_UNITS = "seconds since 2012-08-15 00:00:00 UTC"
DT = 10
INTERVAL = 300
STRIDE = INTERVAL // DT
NZ = 40


def require(ok, message):
    if not ok:
        raise ValueError(message)


def snapshot(path, step, surface):
    name = "surface" if surface else "atmos"
    source = path / f"{name}{step:05d}_d01.nc"
    with Dataset(source) as ds:
        ds.set_auto_maskandscale(False)
        require(ds.current_time_units == UTC_UNITS and ds.current_time == step*DT,
                f"Wrong simulation clock in {source}")
        shape = (1 if surface else NZ, NY, NX)
        fields = {}
        for key, var in ds.variables.items():
            if var.ndim == 3:
                require(var.dimensions == ("nz", "ny", "nx") and var.shape == shape,
                        f"Unexpected {key} axes in {source}")
                data = var[:]
                require(np.isfinite(data).all() and (abs(data) < 1.e20).all(),
                        f"Invalid {key} in {source}")
                fields[key] = data[0] if surface else data
        if step == 0:
            for k, a in (("x_grid", np.arange(NX)), ("y_grid", np.arange(NY)[:, None])):
                np.testing.assert_array_equal(ds[k][:].reshape(shape),
                                              np.broadcast_to(DX*(a+0.5), shape))
        z = fields["z_surf" if surface else "z_phys"]
        np.testing.assert_array_equal(z.ravel(), ds["z_grid"][:])
    return fields


def forcing(a, s):
    """Reconstruct the 80 m AGL primitives from the 3D files alone."""
    h = a["z_phys"][:2] - s["z_surf"]
    weight = (80 - h[0])/(h[1] - h[0])
    require(np.all((weight >= 0) & (weight <= 1)), "80 m is outside the first two cells")

    def interpolate(k):
        return a[k][0] + weight*(a[k][1] - a[k][0])

    t = interpolate("temp")
    p = interpolate("pressure")/100
    r = interpolate("qv")
    speed = np.hypot(interpolate("x_velocity"), interpolate("y_velocity"))
    # ERF's Flatau saturation pressure over water, in hPa.
    es = np.polynomial.polynomial.polyval(t - 273.16,
        [6.11239921, 0.443987641, 0.0142986287, 0.000264847430, 3.02950461e-6,
         2.06739458e-8, 6.40689451e-11, -9.52447341e-14, -9.76195544e-16])
    rh = 100*p*r/((287/461.505 + r)*es)
    return {"tair_c": t-273.15, "pressure_hpa": p, "wind_ms": np.maximum(speed, 0.01), "rh_pct": rh}


def verify(work, run, variant, feedback, minutes, plot_minutes, cache=None):
    require(0 < minutes <= 11520 and plot_minutes > 0 and plot_minutes % 5 == 0
            and minutes % plot_minutes == 0, "Inconsistent run length or output interval")
    with Dataset(work / "setups" / variant / "sites.nc") as ds:
        sites = {k: np.asarray(v[:]) for k, v in ds.variables.items()}
    times = minutes//5
    worst = {}
    analysis_pressure = {}
    prev = None
    for n in range(times+1):
        step = n*STRIDE
        s = snapshot(run, step, True)
        if cache:
            cache("surface", n, s)

        def equal(name, actual, expected, tolerance=0, *, step=step):
            error = float(np.max(abs(actual - expected)))
            require(error <= tolerance, f"{name} at step {step}, error {error} > {tolerance}")
            worst[name] = max(worst.get(name, 0), error)

        equal("latitude", s["lat_m"], sites["latitude"])
        equal("longitude", s["lon_m"], sites["longitude"])
        equal("landmask", s["landmask"], 1)
        equal("area_m2", (DX/s["mapfac"])**2, sites["area"], 1.e-7)
        if step % (plot_minutes*60//DT) == 0:
            a = snapshot(run, step, False)
            if cache:
                cache("atmos", n*5//plot_minutes, a)
            require(np.all(np.diff(a["z_phys"], axis=0) > 0), "Non-monotonic height")
            require(np.all(a["pressure"] > 0) and np.all(a["density"] > 0), "Invalid 3D state")
            if step:
                for k, field in forcing(a, s).items():
                    equal(k, s["suews_"+k], field, 1.e-8)
                equal("rho_theta", s["suews_rho_theta"], a["density"][0]*a["theta"][0], 1.e-10)
                equal("rho_qv", s["suews_rho_qv"], a["density"][0]*a["qv"][0], 1.e-12)
            if n % 72 == 0:
                # Compare pressures at the same elevation at each analysis.
                stamp = START + timedelta(seconds=n*INTERVAL)
                with Dataset(work / "met" / f"met_em.d01.{stamp:%Y-%m-%d_%H_%M_%S}.nc") as ds:
                    psfc = np.asarray(ds["PSFC"][0], dtype=float)
                dz = a["z_phys"][0] - sites["elevation"]
                ps = a["pressure"][0] + 9.81*dz*a["density"][0]*(1+a["qv"][0])
                if step == 0:
                    equal("initial_pressure_Pa", ps, psfc, 1.e-7)
                analysis_pressure[str(stamp)] = float(np.mean((ps-psfc)[INTERIOR])/100)
        if n == 0:
            for k in s:
                if k.startswith("suews_"):
                    equal("initial_missing", s[k], -999)
            continue
        for k in s:
            if k.startswith("suews_"):
                require(np.all(s[k] != -999), f"Missing exchange in {k} at step {step}")
        equal("grid_id", s["suews_grid_id"], sites["suews_grid_id"])
        equal("feedback", s["suews_feedback"], int(feedback))
        equal("clock_s", s["suews_exchange_time"], INTERVAL*n)
        equal("height_m", s["suews_height"], 80)
        for k in ("z0m", "zdm"):
            equal(k, s["suews_"+k], sites[k], 1.e-10)
        hour, frac = divmod(n, 12)
        qf = sites["anthropogenic_heat"]
        target = ((12-frac)*qf[hour % 24] + frac*qf[(hour+1) % 24])/12
        equal("heat_profile_W_m2", s["suews_qf"], target, 1.e-8)
        equal("net_radiation_W_m2", s["suews_qn"],
              s["sw_flux_dn"] + s["lw_flux_dn"] - s["suews_sw_up"] - s["suews_lw_up"], 1.e-8)
        # Check the ERF radiative temperature with the coincident five-minute
        # fluxes. The SUEWS aerodynamic temperature follows a separate balance.
        require(np.all(s["t_sfc"] > 0), f"Invalid skin temperature at step {step}")
        equal("longwave_W_m2", s["suews_lw_up"],
              0.98*5.670374419e-8*s["t_sfc"]**4 + 0.02*s["lw_flux_dn"], 1.e-8)
        equal("energy_W_m2", s["suews_qh"]+s["suews_qe"]+s["suews_qs"],
              s["suews_qn"]+s["suews_qf"], 1.e-8)
        accum = s["precip_rain_accum"]
        equal("precipitation_mm", s["suews_cumulative"], accum, 1.e-9)
        equal("rain_mm", s["suews_rain_mm"], accum-(prev["precip_rain_accum"] if prev else 0), 1.e-9)
        equal("applied_W_m2", s["suews_qh_applied"], s["suews_heat_added"]/INTERVAL, 1.e-10)
        active = feedback and n > 1
        equal("heat_J_m2", s["suews_heat_added"], INTERVAL*prev["suews_qh"] if active else 0, 1.e-5)
        equal("water_kg_m2", s["suews_water_added"], prev["suews_evap_mm"] if active else 0, 1.e-11)
        prev = s
    return {"exchanges": times, "columns": NX*NY, "maximum_errors": worst,
            "interior_mean_ground_pressure_bias_hPa": analysis_pressure}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("run", type=Path)
    parser.add_argument("--variant", choices=VARIANTS, default="mapped")
    parser.add_argument("--feedback", choices=("true", "false"), default="true")
    parser.add_argument("--minutes", type=int, default=30)
    parser.add_argument("--plot-minutes", type=int, default=30)
    args = parser.parse_args()
    args.feedback = args.feedback == "true"
    print(json.dumps(verify(**vars(args)), indent=2))
