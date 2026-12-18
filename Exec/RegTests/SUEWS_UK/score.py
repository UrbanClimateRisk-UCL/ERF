"""Score surface fluxes from the real adapter, ERF diagnostics or ERF 2D plots."""

import argparse
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from common import (DATE_FORMAT, FLUXES, HALF, SITES, SPIN_END, START, STEP, TIMES, digest,
                    read_rows, require)
from surface import DT, EXCHANGE, NX, NY, STRIDE, VALUES, read_surface

HEADER = re.compile(r"SUEWS grid (\d+), z = ([\d.]+) m, steps per interval = (\d+), "
                    r"feedback = (0|1|true|false)")


def check_exchanges(values, enabled):
    """Time is the first axis for both the log column and the native grids."""
    net = values["sw_down"] + values["lw_down"] - values["sw_up"] - values["lw_up"]
    np.testing.assert_allclose(values["qn"], net, rtol=0, atol=1e-8)
    # ERF applies the previous exchange over the following 300 s.
    for added, flux, scale, tol in (("heat_added", "qh", STEP, 1e-5),
                                    ("water_added", "evap_mm", 1, 1e-11)):
        expected = np.zeros_like(values[added])
        if enabled:
            expected[1:] = scale * np.asarray(values[flux])[:-1]
        np.testing.assert_allclose(values[added], expected, rtol=0, atol=tol)


def check_budgets(values):
    np.testing.assert_allclose(values["cumulative"], np.cumsum(values["rain_mm"], axis=0),
                               atol=1e-9, rtol=0)
    np.testing.assert_allclose(values["qn"] + values["qf"],
                               values["qh"] + values["qe"] + values["qs"], atol=1e-8, rtol=0)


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
    enabled = feedback in ("1", "true")
    check_exchanges(frame, enabled)
    return frame, int(grid), float(z), int(stride), enabled


def read_host(path, column, case, fmt, feedback=None):
    if fmt == "netcdf":
        i, j = column
        require(0 <= i < NX and 0 <= j < NY, "Column outside UK grid")
        values, enabled, sha = read_surface(path, case)
        check_exchanges(values, enabled)
        check_budgets(values)
        stride = STRIDE
        elapsed = values["exchange_time"][:, j, i]
        ends = START + pd.to_timedelta(elapsed, unit="s")
        frame = pd.DataFrame({
            "n": elapsed / STEP, "steps": elapsed / DT, "i": i, "j": j,
            "year": ends.year, "doy": ends.dayofyear, "hour": ends.hour, "minute": ends.minute,
            **{key: values[key][:, j, i] for key in VALUES}
        }, columns=EXCHANGE, dtype=float)
    else:
        require(fmt == "log", "Unknown host format")
        frame, grid, z, stride, enabled = read_exchanges(path, column)
        require(grid == case["gridiv"] and z == case["z_m"] and stride > 0,
                "Host grid or height mismatch")
        values = frame
        sha = digest(path)
    require(feedback is None or enabled == feedback, "Unexpected host feedback")
    require(len(frame) == len(TIMES), "Need exactly 2304 exchanges at the chosen column")
    n = np.arange(1, len(TIMES) + 1)
    for name, expected in {"n": n, "steps": n * stride, "year": TIMES.year,
                           "doy": TIMES.dayofyear, "hour": TIMES.hour,
                           "minute": TIMES.minute}.items():
        require(np.array_equal(frame[name], expected), f"Host clock mismatch in {name}")
    np.testing.assert_allclose(values["qf"], case["qf"], atol=1e-8, rtol=1e-10)
    frame.index = TIMES
    return frame, "host_on" if enabled else "host_off", sha


def host_log(path, column, case):
    frame, mode, _ = read_host(path, column, case, "log")
    return frame, mode


def scored_host(work, site, enabled, fmt):
    """Reopen a column run and bind the existing scores to that exact source."""
    case = work / "cases" / site
    meta = json.loads((case / "case.json").read_text())
    flag = str(enabled).lower()
    run = work / "column" / site / flag
    require(meta["site"] == site and digest(run / "column.yml") == digest(case / "config.yml"),
            "Host used a different configuration")
    source = run if fmt == "netcdf" else run / (flag + ".log")
    frame, mode, sha = read_host(source, (0, 0), meta, fmt, enabled)
    if fmt == "log":  # Native runs already check the budgets on the full grid.
        check_budgets(frame)
    path = work / mode / site / "i0_j0"
    scores = json.loads((path / "scores.json").read_text())
    require(scores.get("format", "log") == fmt and scores["source_sha256"] == sha and
            scores["case_sha256"] == digest(case / "case.json") and scores["run"] == mode and
            scores["column"] == [0, 0] and scores["site"] == site, f"Stale or mismatched scores in {path}")
    return frame, path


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


def evaluate(work, site, source=None, column=None, fmt="log", feedback=None):
    case = work / "cases" / site
    info = json.loads((case / "case.json").read_text())
    require(info["site"] == site, "Wrong case")
    obs_path = case / "observations.csv"
    require(digest(obs_path) == info["sha256"][obs_path.name], "Changed observations")
    obs = pd.read_csv(obs_path, float_precision="round_trip")
    require(obs.time_utc.tolist() == HALF.strftime(DATE_FORMAT).tolist(), "Wrong tower time axis")
    obs.index = HALF
    provenance = {}
    if source is None:
        mode = "offline"
        source = work / mode / site / "adapter.csv"
        run = json.loads((source.parent / "run.json").read_text())
        sha = digest(source)
        require(run["case_sha256"] == digest(case / "case.json") and
                run["adapter_sha256"] == sha, "Stale or modified replay")
        model = read_rows(source, site, TIMES, FLUXES)
        dest = source.parent
    else:
        model, mode, sha = read_host(source, column, info, fmt, feedback)
        if fmt == "netcdf":
            provenance = {"format": fmt, "source_files": len(TIMES) + 1,
                          "source_digest": "sha256sum surface*_d01.nc | sha256sum"}
        dest = work / mode / site / f"i{column[0]}_j{column[1]}"
        dest.mkdir(parents=True, exist_ok=True)
        (dest / "scores.json").unlink(missing_ok=True)
        model.to_csv(dest / "exchanges.csv", date_format=DATE_FORMAT)
    score(model, obs, site, mode, dest)
    (dest / "scores.json").write_text(json.dumps({
        "run": mode, "site": site, "column": column, "source_sha256": sha, **provenance,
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
    host.add_argument("source", type=Path, help="Diagnostics log or native 2D plot directory")
    host.add_argument("column", type=int, nargs=2, metavar=("I", "J"))
    host.add_argument("--format", choices=("log", "netcdf"), default="log")
    host.add_argument("--feedback", choices=("true", "false"))
    args = parser.parse_args()
    if args.command == "offline":
        for key in SITES:
            evaluate(args.work, key)
    else:
        feedback = None if args.feedback is None else args.feedback == "true"
        evaluate(args.work, args.site, args.source, args.column, args.format, feedback)
