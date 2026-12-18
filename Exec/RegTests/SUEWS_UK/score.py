"""Score surface fluxes from the real adapter or an ERF diagnostics log."""

import argparse
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from common import (DATE_FORMAT, FLUXES, HALF, SITES, SPIN_END, STEP, TIMES, digest,
                    read_rows, require)

# Order at the SUEWS_EXCHANGE write in ERF_SUEWS.cpp.
EXCHANGE = ("n steps i j year doy hour minute wind_ms rh_pct tair_c pressure_hpa "
            "rain_mm sw_down lw_down qh qe evap_mm ustar tsurf_c albedo heat_added "
            "water_added rho_theta rho_qv cumulative qn qf qs runoff_mm sw_up lw_up").split()
HEADER = re.compile(r"SUEWS grid (\d+), z = ([\d.]+) m, steps per interval = (\d+), "
                    r"feedback = (0|1|true|false)")


def read_exchanges(path, column):
    rows, headers = [], set()
    with path.open() as stream:
        for line in stream:
            if match := HEADER.search(line):
                headers.add(match.groups())
            if "SUEWS_EXCHANGE " in line:
                row = line.split("SUEWS_EXCHANGE ", 1)[1].split()
                require(len(row) == len(EXCHANGE), "Unexpected ERF diagnostics layout")
                if (int(row[2]), int(row[3])) == tuple(column):
                    rows.append([float(x) for x in row])
    require(len(headers) == 1, "Need a unique SUEWS grid/height/stride/feedback header")
    require(rows, "Missing tower column")
    grid, z, stride, feedback = headers.pop()
    frame = pd.DataFrame(rows, columns=EXCHANGE)
    require(np.isfinite(frame).all().all() and not (frame[FLUXES] == -999).any().any(),
            "Invalid host diagnostics")
    np.testing.assert_allclose(frame.qn, frame.sw_down + frame.lw_down - frame.sw_up - frame.lw_up,
                               rtol=0, atol=1e-8)
    enabled = feedback in ("1", "true")
    # ERF applies the previous exchange over the following 300 s.
    heat = STEP * frame.qh.shift(1, fill_value=0) if enabled else 0
    water = frame.evap_mm.shift(1, fill_value=0) if enabled else 0
    np.testing.assert_allclose(frame.heat_added, heat, rtol=0, atol=1e-5)
    np.testing.assert_allclose(frame.water_added, water, rtol=0, atol=1e-11)
    return frame, int(grid), float(z), int(stride), enabled


def host_log(path, column, case):
    frame, grid, z, stride, enabled = read_exchanges(path, column)
    require(grid == case["gridiv"] and z == case["z_m"] and stride > 0,
            "Host grid or height mismatch")
    require(len(frame) == len(TIMES), "Need exactly 2304 exchanges at the chosen column")
    n = np.arange(1, len(TIMES) + 1)
    for name, expected in {"n": n, "steps": n * stride, "year": TIMES.year,
                           "doy": TIMES.dayofyear, "hour": TIMES.hour,
                           "minute": TIMES.minute}.items():
        require(np.array_equal(frame[name], expected), f"Host clock mismatch in {name}")
    np.testing.assert_allclose(frame.qf, case["qf"], atol=1e-8, rtol=1e-10)
    frame.index = TIMES
    return frame, "host_on" if enabled else "host_off"


def aggregate(frame):
    require(frame.index.equals(TIMES), "Missing, duplicated or shifted model rows")
    values = frame[FLUXES].to_numpy(dtype=float)
    require(np.isfinite(values).all() and not (values == -999).any(), "Invalid flux")
    means = values.reshape(len(HALF), 6, len(FLUXES)).mean(axis=1)
    return pd.DataFrame(means, index=HALF, columns=FLUXES)


def stats(paired):
    error = paired.model - paired.obs
    return {"N": len(paired), "obs_mean": paired.obs.mean(), "model_mean": paired.model.mean(),
            "MAE": error.abs().mean(), "RMSE": np.sqrt((error ** 2).mean()), "MBE": error.mean()}


def score(frame, obs, site, mode, dest):
    model = aggregate(frame)
    require(obs.index.equals(HALF), "Observation time mismatch")
    metrics, diurnal, pairs = [], [], []
    # Clock bins label interval starts, so an end at midnight belongs to 23:30.
    bins = (HALF[:48] - pd.Timedelta(minutes=30)).strftime("%H:%M")
    for key in FLUXES:
        both = pd.DataFrame({"model": model[key], "obs": obs[key]})
        both = both[(both.index > SPIN_END) & np.isfinite(both.obs)].copy()
        require(len(both) > 0, f"No QC=0 pairs for {key}")
        identity = {"site": site, "run": mode, "flux": key}
        metrics.append({**identity, **stats(both)})
        pairs.append(both.assign(**identity))
        clock = (both.index - pd.Timedelta(minutes=30)).strftime("%H:%M")
        for label in bins:
            diurnal.append({**identity, "start_utc": label, **stats(both[clock == label])})
    dest.mkdir(parents=True, exist_ok=True)
    pd.concat(pairs).to_csv(dest / "pairs.csv", date_format=DATE_FORMAT)
    pd.DataFrame(diurnal).to_csv(dest / "diurnal.csv", index=False)
    table = pd.DataFrame(metrics)
    table.to_csv(dest / "metrics.csv", index=False)
    print(table.to_string(index=False))


def evaluate(work, site, log=None, column=None):
    case = work / "cases" / site
    info = json.loads((case / "case.json").read_text())
    require(info["site"] == site, "Wrong case")
    obs_path = case / "observations.csv"
    require(digest(obs_path) == info["sha256"][obs_path.name], "Changed observations")
    obs = pd.read_csv(obs_path, float_precision="round_trip")
    require(obs.time_utc.tolist() == HALF.strftime(DATE_FORMAT).tolist(), "Wrong tower time axis")
    obs.index = HALF
    if log is None:
        mode = "offline"
        source = work / mode / site / "adapter.csv"
        run = json.loads((source.parent / "run.json").read_text())
        require(run["case_sha256"] == digest(case / "case.json") and
                run["adapter_sha256"] == digest(source), "Stale or modified replay")
        model = read_rows(source, site, TIMES, FLUXES)
        dest = source.parent
    else:
        source = log
        model, mode = host_log(log, column, info)
        dest = work / mode / site / f"i{column[0]}_j{column[1]}"
        dest.mkdir(parents=True, exist_ok=True)
        model.to_csv(dest / "exchanges.csv", date_format=DATE_FORMAT)
    score(model, obs, site, mode, dest)
    (dest / "scores.json").write_text(json.dumps({
        "run": mode, "site": site, "column": column, "source_sha256": digest(source),
        "case_sha256": digest(case / "case.json"), "units": "W/m2",
        "first_end_utc": HALF[HALF > SPIN_END][0].strftime(DATE_FORMAT),
        "last_end_utc": HALF[-1].strftime(DATE_FORMAT)}, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    offline = commands.add_parser("offline")
    offline.add_argument("work", type=Path)
    host = commands.add_parser("host")
    host.add_argument("work", type=Path)
    host.add_argument("site", choices=SITES)
    host.add_argument("log", type=Path)
    host.add_argument("column", type=int, nargs=2, metavar=("I", "J"))
    args = parser.parse_args()
    if args.command == "offline":
        for key in SITES:
            evaluate(args.work, key)
    else:
        evaluate(args.work, args.site, args.log, args.column)
