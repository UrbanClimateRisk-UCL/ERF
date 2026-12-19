"""Replay the column forcing through SuPy and score the nearest London grid cell."""
import argparse
import json
import sys
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import yaml
from netCDF4 import Dataset

from london import NX, NY, VARIANTS
from verify import STRIDE, require, snapshot

# The two examples share a revision, clock, QC convention and scoring code.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "SUEWS_UK"))
from common import DATE_FORMAT, HALF, TIMES, check_pin, digest
from offline import ATOL, FORCING, OUTPUT, RTOL, SUEWSForcing, SUEWSSimulation
from score import score

TOWER = "UK-KCL"
# Nearest to the tower, dense development, open green space and river corridor.
CELLS = (450, 449, 188, 428)
RADIATION = {"sw_flux_dn": "sw_down", "lw_flux_dn": "lw_down"}


def observations(case):
    info = json.loads((case / "case.json").read_text())
    require(info["site"] == TOWER, "Wrong observation site")
    for name in ("forcing.csv", "observations.csv", "supy.yml"):
        require(digest(case / name) == info["sha256"][name], f"Changed {name}")
    obs = pd.read_csv(case / "observations.csv", float_precision="round_trip")
    require(obs.time_utc.tolist() == HALF.strftime(DATE_FORMAT).tolist(), "Wrong UTC axis")
    return obs.set_axis(HALF)


def simulate(yml, uid, series, dest):
    # Pass the host's actual inputs with their original units and end labels.
    index = series.index
    require(index.equals(TIMES[:len(index)]), "Unexpected input clock")
    series = series.assign(year=index.year, doy=index.dayofyear,
                           hour=index.hour, minute=index.minute)
    f = series[list(FORCING)].rename(columns=FORCING)
    for key in ["qn", "qh", "qe", "qs", "qf", "snow", "fcld", "Wuh", "sm", "lai", "kdiff", "kdir", "wdir"]:
        f[key] = -999.
    sim = SUEWSSimulation(yml)
    sim.update_forcing(SUEWSForcing(f))
    result = sim.run(n_jobs=1)
    dest.mkdir(parents=True, exist_ok=True)
    result.kernel_warnings.to_csv(dest / "kernel_warnings.csv", index=False)
    data = result.df["SUEWS"].xs(uid, level="grid")
    require(data.index.equals(index), "Unexpected SuPy clock")
    for key, given in (("Rain", "rain"), ("Kdown", "kdown"), ("Ldown", "ldown")):
        np.testing.assert_allclose(data[key], f[given], atol=ATOL, rtol=RTOL)
    output = data[list(OUTPUT)].rename(columns=OUTPUT)
    require(np.isfinite(output).all().all() and not (output == -999).any().any(),
            "Invalid SuPy output")
    output.to_csv(dest / "supy.csv", index_label="time_utc", date_format=DATE_FORMAT)
    return output


def tower_controls(work, dest):
    """Modify land and QF independently under one measured forcing at 50.3 m."""
    case = work / "tower/cases" / TOWER
    obs = observations(case)
    f = pd.read_csv(case / "forcing.csv", float_precision="round_trip")
    require(f.time_utc.tolist() == TIMES.strftime(DATE_FORMAT).tolist(), "Wrong forcing time axis")
    base = yaml.load((case / "supy.yml").read_text(), Loader=yaml.CSafeLoader)
    mapped = work / "setups/mapped/sites" / f"site_{CELLS[0]}.yml"
    alternative = yaml.load(mapped.read_text(), Loader=yaml.CSafeLoader)["sites"][0]["properties"]
    for land in ("tower", "mapped"):
        for heat in ("fixed", "mean", "shape", "hourly"):
            doc = deepcopy(base)
            site, = doc["sites"]
            p = site["properties"]
            if land == "mapped":
                for key in ("land_cover", "z0m_in", "zdm_in"):
                    p[key] = alternative[key]
            # Change the 24 h mean and the normalised profile separately.
            qf = p["anthropogenic_emissions"]["heat"]
            other = alternative["anthropogenic_emissions"]["heat"]
            require(qf["popdensnighttime"] == other["popdensnighttime"], "Inconsistent QF base")
            if heat in ("mean", "hourly"):
                qf["qf_a"] = other["qf_a"]
            if heat in ("shape", "hourly"):
                qf["ahprof_24hr"] = other["ahprof_24hr"]
            label = f"{land}_{heat}"
            out = dest / label
            out.mkdir(parents=True, exist_ok=True)
            path = out / "config.yml"
            path.write_text(yaml.dump(doc, Dumper=yaml.CSafeDumper, sort_keys=False))
            output = simulate(path, site["gridiv"], f.set_axis(TIMES), out)
            score(output, obs, TOWER, label, out)


def check_nearest(work):
    with Dataset(work / "setups/mapped/sites.nc") as ds:
        dy = np.deg2rad(ds["latitude"][:] - 51.5118)
        dx = np.deg2rad(ds["longitude"][:] + 0.1167)
        d = np.sin(dy/2)**2 + (np.cos(np.deg2rad(ds["latitude"][:])) *
                                  np.cos(np.deg2rad(51.5118)) * np.sin(dx/2)**2)
        index = np.unravel_index(np.argmin(d), (NY, NX))
        require(ds["suews_grid_id"][index] == CELLS[0], "Check UK-KCL location")

def columns(run, count, cells):
    idx = np.array(cells, dtype=int)
    j, i = np.divmod(idx - 1, NX)
    data = []
    for n in range(1, count+1):
        fields = snapshot(run, n*STRIDE, True)
        np.testing.assert_array_equal(fields["suews_grid_id"][j, i], idx)
        np.testing.assert_array_equal(fields["suews_exchange_time"][j, i], n*300)
        data.append({RADIATION.get(k, k.removeprefix("suews_")): a[j, i]
                     for k, a in fields.items() if k.startswith("suews_") or k in RADIATION or k == "albedo"})
    return {uid: pd.DataFrame({k: [a[k][m] for a in data] for k in data[0]}, index=TIMES[:count])
            for m, uid in enumerate(cells)}


def compare(work, dest, variant, series):
    for uid, frame in series.items():
        require(frame.index.equals(TIMES[:len(frame)]), "Wrong sample times")
        require(np.all(frame.grid_id == uid), "Wrong grid ID")
        source = work / f"setups/{variant}/sites/site_{uid}.yml"
        out = dest / f"site_{uid}"
        with TemporaryDirectory() as temporary:
            if len(frame) != len(TIMES):
                doc = yaml.load(source.read_text(), Loader=yaml.CSafeLoader)
                doc["model"]["control"]["end_time"] = str(frame.index[-1])
                source = Path(temporary) / "sample.yml"
                source.write_text(yaml.dump(doc, Dumper=yaml.CSafeDumper, sort_keys=False))
            ref = simulate(source, uid, frame, out)
        actual = frame[list(OUTPUT.values())]
        errors = (actual - ref).abs()
        require(np.isfinite(errors).all().all(), "Non-finite replay error")
        report = pd.DataFrame({"n": errors.count(), "max_abs": errors.max(),
                               "failures": (errors > ATOL + RTOL*ref.abs()).sum()})
        report.to_csv(out / "equivalence.csv", index_label="field")
        require(report.failures.sum() == 0, f"Replay differs at {uid}, see {out}")
        print("Compared", uid, len(frame), "exchanges, maximum difference", report.max_abs.max())
    if len(series[CELLS[0]]) == len(TIMES):
        obs = observations(work / "tower/cases" / TOWER)
        score(series[CELLS[0]], obs, TOWER, dest.name, dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suews_root", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--run", type=Path,
                        help="Use the tower-only factorial design when omitted")
    parser.add_argument("--variant", choices=VARIANTS, default="mapped")
    parser.add_argument("--minutes", type=int, default=11520)
    args = parser.parse_args()
    check_pin(args.suews_root)
    check_nearest(args.work)
    if args.run:
        require(5 <= args.minutes <= 11520 and not args.minutes % 5, "Invalid replay window")
        compare(args.work, args.dest, args.variant, columns(args.run, args.minutes//5, CELLS))
    else:
        tower_controls(args.work, args.dest)
