#!/usr/bin/env python3
"""Compare two SLUCM_Smoke work directories run at different MPI rank counts.

    python3 compare_ranks.py --a WORK_NP1 --b WORK_NP2 [--case urban_nbs]

For the chosen case it compares, sample by sample, every variable of the
Noah-MP land output (lnd<step>/Level_0.nc) and of the 2-D NetCDF plotfiles
(plt2d<step>_d01.nc) between the two runs. Noah-MP and SLUCM are column
physics, so the land state must not depend on how the domain is split; the
atmosphere, however, is solved with different halo and reduction orders, so
round-off can differ. The script therefore reports the largest difference per
variable and fails only above --rtol (relative to the field's magnitude),
printing the bit-identical count separately so a regression to exact
reproducibility is visible.
"""

from __future__ import annotations

import argparse
import glob
import os
import re
import sys

import numpy as np
from netCDF4 import Dataset


def samples(rundir: str, pattern: str, rx: str) -> dict[int, str]:
    out = {}
    for f in glob.glob(os.path.join(rundir, pattern)):
        m = re.search(rx, f)
        if m:
            out[int(m.group(1))] = f
    return out


SENTINELS = (-9999.0, -999.0)


def compare(fa: str, fb: str, rtol: float, undefined: float) -> tuple[list[str], int, int, float]:
    fails, n_exact, n_vars, worst = [], 0, 0, 0.0
    with Dataset(fa) as a, Dataset(fb) as b:
        va, vb = set(a.variables), set(b.variables)
        if va != vb:
            fails.append(f"{os.path.basename(os.path.dirname(fa)) or fa}: variable sets differ "
                         f"({sorted(va ^ vb)})")
        for name in sorted(va & vb):
            xa = np.array(a.variables[name][:], dtype=np.float64)
            xb = np.array(b.variables[name][:], dtype=np.float64)
            if xa.shape != xb.shape:
                fails.append(f"{fa}: {name} shapes {xa.shape} vs {xb.shape}")
                continue
            if xa.size == 0 or name in ("Times", "time"):
                continue
            n_vars += 1
            # Sentinels: Noah-MP's -9999 (land files), the 2-D writer's -999
            # (plotfiles) and any |value| >= --undefined. They are compared as a
            # pattern and kept out of the magnitude, so a field defined only on
            # urban cells is judged against its urban values, not against 9999.
            und_a = (np.abs(xa) >= undefined) | np.isin(xa, SENTINELS)
            und_b = (np.abs(xb) >= undefined) | np.isin(xb, SENTINELS)
            if np.any(und_a != und_b) or np.any(xa[und_a] != xb[und_a]):
                fails.append(f"{fa}: {name} undefined-sentinel pattern or value differs")
                continue
            # A cell finite in one run and NaN/Inf in the other is a failure,
            # not a cell to leave out of the comparison.
            if np.any((np.isfinite(xa) != np.isfinite(xb)) & ~und_a):
                fails.append(f"{fa}: {name} finite in one run, non-finite in the other")
                continue
            ok = ~und_a & np.isfinite(xa) & np.isfinite(xb)
            if not np.any(ok):
                n_exact += 1
                continue
            d = float(np.abs(xa[ok] - xb[ok]).max())
            scale = max(float(np.abs(xa[ok]).max()), 1.0e-30)
            rel = d / scale
            worst = max(worst, rel)
            if d == 0.0:
                n_exact += 1
            elif rel > rtol:
                fails.append(f"{fa}: {name} max |diff| {d:.4g} (rel {rel:.3g} > {rtol:g})")
    return fails, n_exact, n_vars, worst


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--a", required=True, help="first work directory (e.g. --np 1)")
    p.add_argument("--b", required=True, help="second work directory (e.g. --np 2)")
    p.add_argument("--case", default="urban_nbs")
    p.add_argument("--rtol", type=float, default=1.0e-6,
                   help="relative tolerance per variable (default 1e-6)")
    p.add_argument("--undefined", type=float, default=1.0e17,
                   help="|value| at or above which a cell is the undefined sentinel")
    args = p.parse_args(argv)

    da, db = os.path.join(args.a, args.case), os.path.join(args.b, args.case)
    failures: list[str] = []
    total_exact = total_vars = 0
    worst = 0.0
    for kind, pattern, rx in (("land", "lnd*/Level_0.nc", r"lnd(\d+)/Level_0\.nc$"),
                              ("plt2d", "plt2d*_d01.nc", r"plt2d(\d+)_d01\.nc$")):
        sa, sb = samples(da, pattern, rx), samples(db, pattern, rx)
        if not sa or sorted(sa) != sorted(sb):
            failures.append(f"{kind}: sample steps differ or are empty ({sorted(sa)} vs {sorted(sb)})")
            continue
        for step in sorted(sa):
            f, ne, nv, w = compare(sa[step], sb[step], args.rtol, args.undefined)
            failures += f
            total_exact += ne
            total_vars += nv
            worst = max(worst, w)
        print(f"{kind}: {len(sa)} samples compared")
    print(f"{total_exact} of {total_vars} variable-samples bit-identical; "
          f"worst relative difference {worst:.3g}")
    if failures:
        for f in failures:
            print(f"FAIL: {f}")
        return 1
    print(f"PASS: {args.case} is invariant to the rank count within rtol {args.rtol:g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
