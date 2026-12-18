"""Compare independent batch SuPy and sequential external-library executions."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from supy import SUEWSForcing, SUEWSSimulation

from common import DATE_FORMAT, SITES, TIMES, check_pin, digest, read_rows, require

OUTPUT = {"QH": "qh", "QE": "qe", "QS": "qs", "QN": "qn", "QF": "qf",
          "Evap": "evap_mm", "RO": "runoff_mm", "Ts": "tsurf_c", "AlbBulk": "albedo",
          "z0m": "z0m", "zdm": "zdm", "UStar": "ustar", "Lup": "lw_up", "Kup": "sw_up"}
FORCING = {"year": "iy", "doy": "id", "hour": "it", "minute": "imin",
           "wind_ms": "U", "rh_pct": "RH", "tair_c": "Tair", "pressure_hpa": "pres",
           "rain_mm": "rain", "sw_down": "kdown", "lw_down": "ldown"}
ATOL, RTOL = 1e-8, 1e-10


def reference(case, site, dest):
    raw = pd.read_csv(case / "forcing.csv", float_precision="round_trip")
    require(raw.time_utc.tolist() == TIMES.strftime(DATE_FORMAT).tolist(), "Wrong UTC axis")
    f = raw[list(FORCING)].rename(columns=FORCING).set_axis(TIMES)
    for key, expected in zip(["iy", "id", "it", "imin"],
                             [TIMES.year, TIMES.dayofyear, TIMES.hour, TIMES.minute]):
        require(np.array_equal(f[key], expected), "Inconsistent ABI calendar")
    # Unused input fields are missing. Pressure in memory is already hPa.
    for k in "qn qh qe qs qf snow fcld Wuh sm lai kdiff kdir wdir".split():
        f[k] = -999.
    sim = SUEWSSimulation(case / "supy.yml")
    sim.update_forcing(SUEWSForcing(f))
    result = sim.run(n_jobs=1)
    result.kernel_warnings.to_csv(dest / "kernel_warnings.csv", index=False)
    data = result.df["SUEWS"].xs(1, level="grid")
    require(data.index.equals(TIMES), "Unexpected SuPy timestamps")
    for k, name in [("Rain", "rain"), ("Kdown", "kdown"), ("Ldown", "ldown")]:
        np.testing.assert_allclose(data[k], f[name], atol=ATOL, rtol=RTOL)
    data = data[list(OUTPUT)].rename(columns=OUTPUT)
    data.insert(0, "site", site)
    data.to_csv(dest / "supy.csv", index_label="time_utc", date_format=DATE_FORMAT)


def compare(work, site, library):
    case = work / "cases" / site
    dest = work / "offline" / site
    dest.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((case / "case.json").read_text())
    require(manifest["site"] == site and manifest["gridiv"] == 1, "Wrong tower")
    for filename in ("config.yml", "supy.yml", "forcing.csv"):
        require(digest(case / filename) == manifest["sha256"][filename], filename)
    reference(case, site, dest)
    with (case / "forcing.csv").open() as src, (dest / "adapter.csv").open("w") as out:
        subprocess.run([work.resolve() / "replay", site, case / "config.yml"],
                       stdin=src, stdout=out, check=True)
    columns = list(OUTPUT.values())
    ref = read_rows(dest / "supy.csv", site, TIMES, columns)
    abi = read_rows(dest / "adapter.csv", site, TIMES, columns)
    np.testing.assert_allclose(ref.qf, manifest["qf"], atol=ATOL, rtol=RTOL)
    errors = (abi[columns] - ref[columns]).abs()
    failures = errors > (ATOL + RTOL * ref[columns].abs())
    summary = pd.DataFrame({"n": errors.count(), "max_abs": errors.max(),
                            "atol": ATOL, "rtol": RTOL, "failures": failures.sum()})
    print(site, summary.to_string(), sep="\n")
    summary.to_csv(dest / "equivalence.csv", index_label="field")
    (dest / "run.json").write_text(json.dumps({
        "site": site, "case_sha256": digest(case / "case.json"),
        "adapter_sha256": digest(dest / "adapter.csv"),
        "supy_sha256": digest(dest / "supy.csv"),
        "library_sha256": digest(library), "driver_sha256": digest(work / "replay")
    }, indent=2) + "\n")
    return not failures.any().any()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("prefix", type=Path)
    args = parser.parse_args()
    check_pin(args.root)
    library = (args.prefix / "lib/liberf_suews.so").resolve()
    linkage = subprocess.check_output(["ldd", args.work / "replay"], text=True)
    (args.work / "linkage.log").write_text(linkage)
    require(f"liberf_suews.so => {library} " in linkage, "Unexpected adapter linkage")
    passed = [compare(args.work, site, library) for site in SITES]
    require(all(passed), "ABI and SuPy disagree, see equivalence.csv")
