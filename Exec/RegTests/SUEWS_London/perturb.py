"""Trace the atmospheric response to nine changed QF profiles in central London."""
import argparse
import csv
from pathlib import Path

import numpy as np

from london import INTERIOR
from sites import IDS, PATCH
from verify import STRIDE, require, snapshot, verify


def trace(work, runs, out):
    mean, patch = runs / "mean-true", runs / "patch-true"
    away = INTERIOR & ~PATCH
    # Prove the control and intervention differ only at the intended cells.
    for uid, changed in zip(IDS.ravel(), PATCH.ravel()):
        name = f"sites/site_{uid}.yml"
        source = "heat" if changed else "mean"
        require((work / "setups/patch" / name).read_bytes() ==
                (work / "setups" / source / name).read_bytes(), f"Unexpected YAML at site {uid}")
    for variant, path in (("patch", patch), ("mean", mean)):
        verify(work, path, variant, True, 120, 5)
    rows = []
    for n in range(25):
        def difference(surface, step):
            control = snapshot(mean, step, surface)
            test = snapshot(patch, step, surface)
            require(control.keys() == test.keys(), "Different output requests")
            return {k: test[k] - a for k, a in control.items()}

        a = difference(False, n * STRIDE)
        s = difference(True, n * STRIDE)
        if n <= 1:
            for k, field in a.items():
                np.testing.assert_array_equal(field, 0, err_msg=f"early atmospheric change in {k}")
        if n == 0:
            continue
        changed = abs(s["suews_qf"]) > 1.e-9
        np.testing.assert_array_equal(changed, PATCH)
        if n == 1:
            np.testing.assert_array_equal(s["suews_qh"][~PATCH], 0)
            require(np.all(abs(s["suews_qh"][PATCH]) > 1.e-6), "No initial QH response")
        t = a["temp"]
        np.testing.assert_array_equal(a["z_phys"], 0)
        wind = np.hypot(a["x_velocity"], a["y_velocity"])
        rows.append({"minutes": 5*n, "qf_patch_mean_W_m2": s["suews_qf"][PATCH].mean(),
                     "qh_patch_mean_W_m2": s["suews_qh"][PATCH].mean(),
                     "t_patch_mean_K": t[0, PATCH].mean(), "t_patch_abs_max_K": abs(t[0, PATCH]).max(),
                     "t_outside_abs_max_K": abs(t[0, away]).max(),
                     "t_layer2_outside_abs_max_K": abs(t[1, away]).max(),
                     "outside_cells_over_0p01K": int((abs(t[0, away]) > 0.01).sum()),
                     "wind_outside_max_ms": wind[0, away].max()})
    for key in ("t_patch_abs_max_K", "t_outside_abs_max_K", "t_layer2_outside_abs_max_K",
                "wind_outside_max_ms"):
        require(max(r[key] for r in rows) > 1.e-6, f"No resolved change in {key}")
    with out.open("w", newline="") as f:
        writer = csv.DictWriter(f, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print("Nine-cell thermal perturbation verified, see", out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("runs", type=Path)
    parser.add_argument("out", type=Path)
    trace(**vars(parser.parse_args()))
