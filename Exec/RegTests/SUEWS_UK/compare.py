"""Cross-check all five experiments against identical observations and forcing."""
import argparse
import json
import yaml
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import FLUXES, SITES, TIMES, digest, require
from score import aggregate, read_exchanges


def identity(case):
    """Check each digest first. Only the absolute source locator varies by directory."""
    meta = json.loads((case / "case.json").read_text())
    sha = meta["sha256"].pop("config.yml")
    require(sha == digest(case / "config.yml"), "Changed engine YAML")
    for name, expected in meta["sha256"].items():
        if (case / name).is_file():
            require(digest(case / name) == expected, f"Changed case file {name}")
    cfg = yaml.safe_load((case / "config.yml").read_text())
    require(Path(cfg.pop("_yaml_path")).resolve() == (case / "supy.yml").resolve(),
            "Unexpected engine YAML source")
    return meta, cfg


def compare(work, offline, tower, erf):
    work.mkdir(exist_ok=True, parents=True)
    metrics, water = [], []
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.4), sharex=True, sharey="row")
    fig.subplots_adjust(left=.095, right=.97, top=.76, bottom=.14, wspace=.11, hspace=.21)
    fig.text(.095, .922, "Surface heat fluxes at two UK towers", weight="bold", fontsize=20)
    fig.text(.095, .868, "16–22 August 2012    /    Mean diurnal cycle at matched times    /    W m⁻²", fontsize=11)
    for col, site in enumerate(SITES):
        directory = offline / "offline" / site
        obs = pd.read_csv(directory / "pairs.csv")
        case = offline / "cases" / site
        forcing = pd.read_csv(case / "forcing.csv")
        data = {"Offline": directory}
        for mode, root in [("Tower rain", tower), ("ERF rain", erf)]:
            require(identity(case) == identity(root / "cases" / site),
                    "Inputs differ between experiments")
            for enabled in (False, True):
                flag = str(enabled).lower()
                log = root / "column" / site / flag / (flag + ".log")
                require(digest(log.parent / "column.yml") == digest(root / "cases" / site / "config.yml"),
                        "Host used a different configuration")
                frame, _, _, _, feedback = read_exchanges(log, (0, 0))
                require(enabled == feedback and len(frame) == len(TIMES), "Unexpected host run")
                frame.index = TIMES
                np.testing.assert_allclose(frame[["sw_down", "lw_down"]], forcing[["sw_down", "lw_down"]],
                                           atol=1e-8, rtol=0)
                if mode == "Tower rain":
                    np.testing.assert_allclose(frame.rain_mm, forcing.rain_mm, atol=1e-10, rtol=0)
                np.testing.assert_allclose(frame.cumulative, frame.rain_mm.cumsum(), atol=1e-9, rtol=0)
                np.testing.assert_allclose(frame.qn + frame.qf, frame.qh + frame.qe + frame.qs,
                                           atol=1e-8, rtol=0)
                name = mode + (" · on" if enabled else " · off")
                path = root / ("host_on" if enabled else "host_off") / site / "i0_j0"
                data[name] = path
                means = aggregate(frame)
                pairs = pd.read_csv(path / "pairs.csv")
                pd.testing.assert_frame_equal(obs[["time_utc", "obs", "flux"]], pairs[["time_utc", "obs", "flux"]])
                for flux in FLUXES:
                    matched = pairs[pairs.flux == flux]
                    times = pd.to_datetime(matched.time_utc, utc=True).dt.tz_localize(None)
                    np.testing.assert_allclose(means.loc[times, flux], matched.model, atol=1e-8, rtol=0)
                water.append(dict(site=site, experiment=name, rain_mm=frame.rain_mm.sum(),
                                  tower_mm=forcing.rain_mm.sum(), evap_mm=frame.evap_mm.sum(),
                                  applied_mm=frame.water_added.sum(), min_wind_ms=frame.wind_ms.min()))
        for label, path in data.items():
            metrics.append(pd.read_csv(path / "metrics.csv").assign(experiment=label))
        axes[0, col].set_title(("London · King's College", "Swindon")[col], loc="left",
                               weight="bold", pad=11, fontsize=13)
        for row, (flux, title) in enumerate([("qh", "Sensible heat"), ("qe", "Latent heat")]):
            ax = axes[row, col]
            ax.axhline(0, lw=.7, color="#98a8b6")
            for key, colour, style in [("Offline", "#758391", "--"), ("Tower rain · on", "#007c85", "-"),
                                       ("ERF rain · on", "#c14b18", "-")]:
                frame = pd.read_csv(data[key] / "diurnal.csv")
                cycle = frame[frame.flux == flux]
                hours = np.arange(48) / 2 + .25
                if key == "Offline":
                    ax.plot(hours, cycle.obs_mean, "o-", ms=3.5, lw=1.2, color="#14263b", label="Tower")
                ax.plot(hours, cycle.model_mean, style, color=colour, lw=2, label=key.replace(" · on", ""))
            ax.grid(axis="y", color="#dfe6ee", lw=.65)
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.tick_params(length=0, pad=5)
            ax.set(xlim=(0, 24), xticks=range(0, 25, 4))
            if not col:
                ax.set_ylabel(title)
            if row:
                ax.set_xlabel("Hour (UTC)")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), bbox_to_anchor=(.085, .865),
               loc="upper left", ncol=4, frameon=False)
    fig.text(.095, .031, "Urban-PLUMBER v1  •  QC = 0 only. Both ERF runs use surface feedback, prescribed radiation and nudged winds and temperature.", fontsize=9)
    fig.savefig(work / "fluxes.png", dpi=180)
    pd.concat(metrics).to_csv(work / "metrics.csv", index=False)
    pd.DataFrame(water).to_csv(work / "rain.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["work", "offline", "tower", "erf"]:
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    compare(args.work, args.offline, args.tower, args.erf)
