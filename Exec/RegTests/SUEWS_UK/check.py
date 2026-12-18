"""Independent checks of real replay outputs against the raw v1 tower files."""

import argparse
import json
from pathlib import Path

from netCDF4 import Dataset, date2index
import numpy as np
import pandas as pd

from common import FLUXES, SITES, TIMES, read_rows, require
from score import aggregate

EXPECTED_N = {"UK-KCL": [327, 276, 218, 218, 336], "UK-SWN": [335, 284, 203, 221, 336]}


def check_site(site, inputs, work):
    case = work / "cases" / site
    meta = json.loads((case / "case.json").read_text())
    dest = work / "offline" / site
    model = read_rows(dest / "adapter.csv", site, TIMES, FLUXES)
    forcing = pd.read_csv(case / "forcing.csv")
    net = forcing.sw_down + forcing.lw_down - model.sw_up.values - model.lw_up.values
    np.testing.assert_allclose(model.qn, net, atol=1e-8, rtol=1e-10)
    np.testing.assert_allclose(model.z0m, meta["z0m_m"], rtol=1e-10)
    np.testing.assert_allclose(model.zdm, meta["zdm_m"], rtol=1e-10)
    require(pd.read_csv(dest / "kernel_warnings.csv").empty, "Kernel warnings present")
    for bad in (model.iloc[1:], model.iloc[::-1], model.shift(1)):
        try:
            aggregate(bad)
        except ValueError:
            continue
        raise RuntimeError("Incomplete, reversed or missing data accepted")

    # Use native time lookup and labelled resampling independently of prepare
    # and score. Compare the entire paired series before checking error moments.
    times = pd.date_range("2012-08-16 00:30", "2012-08-23 00:00", freq="30min")
    expected = model[FLUXES].resample("30min", closed="right", label="right").mean().loc[times]
    observed = {}
    with Dataset(inputs / f"{SITES[site]}_clean_observations_v1.nc") as ds:
        idx = date2index(times.to_pydatetime(), ds["time"], select="exact")
        for name, key in (("Qh", "qh"), ("Qle", "qe"), ("SWup", "sw_up"), ("LWup", "lw_up"),
                          ("SWdown", "sw_down"), ("LWdown", "lw_down")):
            values = ds[name][idx].astype(float).filled(np.nan)
            observed[key] = np.where(ds[name + "_qc"][idx] == 0, values, np.nan)
    obs = pd.DataFrame(observed, index=times)
    obs["qn"] = obs.sw_down + obs.lw_down - obs.sw_up - obs.lw_up
    pairs = pd.read_csv(dest / "pairs.csv", parse_dates=["time_utc"]).set_index("time_utc")
    metrics = pd.read_csv(dest / "metrics.csv").set_index("flux")
    cycle = pd.read_csv(dest / "diurnal.csv")
    for key, n in zip(FLUXES, EXPECTED_N[site], strict=True):
        actual = pairs[pairs.flux == key]
        tower = obs[key].dropna()
        require(len(tower) == metrics.loc[key, "N"] == n and
                actual.index.tz_convert(None).equals(tower.index), f"{site} {key} QC/time mismatch")
        np.testing.assert_allclose(actual.obs, tower, atol=1e-10, rtol=1e-12)
        np.testing.assert_allclose(actual.model, expected.loc[tower.index, key], atol=1e-10, rtol=1e-12)
        e = actual.model.to_numpy() - actual.obs.to_numpy()
        np.testing.assert_allclose(metrics.loc[key, ["MAE", "RMSE", "MBE"]].astype(float),
                                   [np.linalg.norm(e, 1)/n, np.linalg.norm(e)/np.sqrt(n), sum(e)/n],
                                   atol=1e-10, rtol=1e-12)
        bins = cycle[cycle.flux == key].set_index("start_utc")
        require(len(bins) == 48 and bins.N.sum() == n, "Wrong diurnal coverage")
        groups = tower.groupby(tower.index.strftime("%H:%M"))
        for end, group in groups:
            start = (pd.Timestamp("2012-08-16 " + end) - pd.Timedelta(minutes=30)).strftime("%H:%M")
            require(bins.loc[start, "N"] == len(group), "Wrong diurnal bin")
            np.testing.assert_allclose(bins.loc[start, ["obs_mean", "model_mean"]].astype(float),
                                       [group.mean(), expected.loc[group.index, key].mean()],
                                       atol=1e-10, rtol=1e-12)
    print(f"{site} verified QC, means, error metrics, cycle, radiation, roughness and rejection tests")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    for name in SITES:
        check_site(name, args.inputs, args.work)
