"""Plot paired diurnal means, leaving gaps where no observed pairs exist."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import SITES


def plot(work):
    hours = np.arange(48) / 2 + 0.25
    fig, axes = plt.subplots(3, 2, figsize=(10, 8.6), sharex=True, sharey="row")
    fig.subplots_adjust(left=.1, right=.97, top=.82, bottom=.13, hspace=.25, wspace=.1)
    fig.text(.1, .94, "UK tower fluxes and offline SUEWS", fontsize=20, weight="bold")
    fig.text(.1, .9, "16–22 August 2012  /  Half-hour means at matching times", fontsize=11)
    for col, site in enumerate(SITES):
        dest = work / "offline" / site
        cycle = pd.read_csv(dest / "diurnal.csv")
        title = ("London · King's College", "Swindon")[col]
        axes[0, col].set_title(title, loc="left", weight="bold", pad=12)
        for row, (key, name) in enumerate([("qh", "Sensible heat"), ("qe", "Latent heat"),
                                          ("qn", "Net radiation")]):
            ax = axes[row, col]
            data = cycle[cycle.flux == key]
            ax.axhline(0, color="#b4bdc8", lw=.7)
            ax.plot(hours, data.obs_mean, color="#193952", marker="o", ms=3, lw=1.6,
                    label="Tower")
            ax.plot(hours, data.model_mean, color="#bf4816", lw=2, label="SUEWS")
            ax.set(xlim=(0, 24), xticks=range(0, 25, 4))
            ax.grid(axis="y", color="#e0e6ed", lw=.7)
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.tick_params(length=0, pad=6)
            ax.text(.98, .92, f"N = {data.N.sum()}", transform=ax.transAxes,
                    ha="right", va="top", fontsize=9)
            if col == 0:
                ax.set_ylabel(name + "\n(W m⁻²)")
            if row == 2:
                ax.set_xlabel("Hour (UTC)")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), bbox_to_anchor=(.98, .94),
               loc="upper right", ncol=2, frameon=False)
    fig.text(.1, .03, "Urban-PLUMBER v1 • QC = 0 only. Gaps indicate no pairs. "
             "Net radiation requires all four components.", fontsize=9)
    fig.savefig(work / "offline" / "diurnal.png", dpi=180)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    plot(parser.parse_args().work)
