"""Compare paired UK log and native runs without modifying either dataset."""

import argparse
from pathlib import Path
from types import SimpleNamespace

from netCDF4 import Dataset
import numpy as np
import pandas as pd

from common import SITES, STEP, TIMES, require
from score import scored_host
from surface import TIME_UNITS, filenames, snapshot


def check_reader(path):
    # Corrupt only in-memory copies. A bad value outside (0, 0) must still fail.
    with Dataset(path) as ds:
        snapshot(ds, STEP, path)
        try:
            shifted = SimpleNamespace(current_time=STEP, current_time_units="seconds since 2000-01-01",
                                      variables=ds.variables)
            snapshot(shifted, STEP, path)
        except ValueError:
            pass
        else:
            raise AssertionError("Accepted the wrong simulation start date")
        for name, bad in (("suews_exchange_time", 0), ("suews_wind_ms", np.ma.masked)):
            plane = np.ma.array(ds[name][:], copy=True)
            plane.dimensions = ds[name].dimensions
            plane[0, -1, -1] = bad
            damaged = SimpleNamespace(current_time=STEP, current_time_units=TIME_UNITS,
                                      variables={**ds.variables, name: plane})
            try:
                snapshot(damaged, STEP, path)
            except ValueError:
                continue
            raise AssertionError(f"Accepted invalid {name} outside the tower column")


def check(work, log_work, site, flag):
    require(work.resolve() != log_work.resolve(), "Expected two independent experiments")
    check_reader(work / "column" / site / flag / filenames()[1])
    native, actual = scored_host(work, site, flag == "true", "netcdf")
    legacy, expected = scored_host(log_work, site, flag == "true", "log")
    pd.testing.assert_frame_equal(native, legacy, check_exact=False, atol=1e-10, rtol=1e-12)
    for name in ("exchanges.csv", "metrics.csv", "pairs.csv", "diurnal.csv"):
        pd.testing.assert_frame_equal(pd.read_csv(actual / name, float_precision="round_trip"),
                                      pd.read_csv(expected / name, float_precision="round_trip"),
                                      check_exact=False, atol=1e-10, rtol=1e-12, obj=name)
    print(f"{site} feedback={flag}: {len(TIMES)} exchanges, scores and rejection checks passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("log_work", type=Path)
    parser.add_argument("site", choices=SITES)
    parser.add_argument("feedback", choices=("true", "false"))
    args = parser.parse_args()
    check(args.work, args.log_work, args.site, args.feedback)
