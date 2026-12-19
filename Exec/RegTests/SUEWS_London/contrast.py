"""Compare mapped and uniform surfaces, including the passive-atmosphere control."""
import argparse
import csv
from pathlib import Path

import numpy as np

from london import INTERIOR
from product import HEIGHTS, interpolate
from verify import DT, STRIDE, require, snapshot


def pair(work, feedback, minutes, skip, control):
    require(0 <= skip < minutes <= 11520 and minutes % 30 == 0 and skip % 30 == 0,
            "Use complete half-hours and leave some output after spin-up")
    paths = [work / f"{name}-{str(feedback).lower()}" for name in ("mapped", control)]
    rows = []
    total = {}
    for n in range(minutes//5 + 1):
        step = n*STRIDE
        a, b = (snapshot(path, step, True) for path in paths)
        if n:
            for s in (a, b):
                np.testing.assert_array_equal(s["suews_feedback"], int(feedback))
                np.testing.assert_array_equal(s["suews_exchange_time"], step*DT)
            for name in ("suews_qh", "suews_qe", "suews_qf", "suews_qn", "suews_qs",
                         "suews_qh_applied", "sw_flux_dn", "lw_flux_dn"):
                total[name] = total.get(name, 0.) + (a[name]-b[name])/6
        if not feedback and n:
            for name in ("suews_wind_ms", "suews_rh_pct", "suews_tair_c", "suews_pressure_hpa",
                         "suews_rain_mm", "sw_flux_dn", "lw_flux_dn"):
                np.testing.assert_array_equal(a[name], b[name], err_msg=f"{step} {name}")
        if n % 6:
            continue
        atm = [snapshot(path, step, False) for path in paths]
        require(atm[0].keys() == atm[1].keys(), "Requested fields differ")
        for name in ("mapfac", "lat_m", "lon_m", "z_surf", "suews_grid_id"):
            np.testing.assert_array_equal(a[name], b[name], err_msg=name)
        np.testing.assert_array_equal(atm[0]["z_phys"], atm[1]["z_phys"])
        if not n or not feedback:
            for name, field in atm[0].items():
                np.testing.assert_array_equal(field, atm[1][name], err_msg=f"{step} {name}")
        if n*5 > skip:
            z = atm[0]["z_phys"] - a["z_surf"]
            delta = {**total, "T80_K": a["suews_tair_c"] - b["suews_tair_c"]}
            for h in HEIGHTS:
                fields = [interpolate(z, state, h) for state in atm]
                delta[f"T{h}_K"] = fields[0]["temp"] - fields[1]["temp"]
            for name, change in delta.items():
                diff = change[INTERIOR]
                cell = a["mapfac"][INTERIOR]**-2
                rows.append({
                    "minutes": n*5, "name": name, "delta": np.average(diff, weights=cell),
                    "rms": np.sqrt(np.average(diff**2, weights=cell)),
                    "min": diff.min(), "max": diff.max()
                })
        total = {}

    def peak(key):
        return max(r["rms"] for r in rows if r["name"] == key)

    require(peak("suews_qh") > 0, "Check the land inputs")
    require((peak("T80_K") > 0) == feedback, "Check the feedback setting")
    mode = "coupled" if feedback else "passive"
    dest = work / f"mapped_vs_{control}_{mode}.csv"
    with dest.open("w", newline="") as f:
        writer = csv.DictWriter(f, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print("Wrote", dest, "after checking", minutes//30+1, "atmospheric records per run")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="directory containing mapped-true, mean-true etc.")
    parser.add_argument("--feedback", choices=("true", "false"), default="true")
    parser.add_argument("--control", choices=("mean", "interior_mean"), default="interior_mean")
    parser.add_argument("--minutes", type=int, default=11520)
    parser.add_argument("--skip", type=int, default=1440)
    args = parser.parse_args()
    args.feedback = args.feedback == "true"
    pair(**vars(args))
