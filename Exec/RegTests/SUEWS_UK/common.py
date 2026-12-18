"""Shared invariants for the UK tower evaluation (UTC interval ends)."""

import hashlib
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

PIN = (Path(__file__).resolve().parents[3] / "Source/LandSurfaceModel/SUEWS/adapter/SUEWS_REVISION").read_text().strip()
SITES = {"UK-KCL": "UK-KingsCollege", "UK-SWN": "UK-Swindon"}
START = pd.Timestamp("2012-08-15 00:00")
END = pd.Timestamp("2012-08-23 00:00")
SPIN_END = START + pd.Timedelta(days=1)
STEP = 300
HALF = pd.date_range(START, END, freq="30min", inclusive="right", name="time_utc")
TIMES = pd.date_range(START, END, freq="5min", inclusive="right", name="time_utc")
FLUXES = ["qh", "qe", "qn", "sw_up", "lw_up"]
DATE_FORMAT = "%Y-%m-%dT%H:%M:%SZ"


def require(valid, message):
    if not valid:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_pin(root):
    import supy

    root = root.resolve()
    git = ["git", "-C", str(root)]
    head = subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()
    require(head == PIN, f"Expected {PIN}, got {head}")
    require(not subprocess.check_output([*git, "status", "--porcelain", "--", "src"]),
            "Use a clean SUEWS source tree")
    require(Path(supy.__file__).resolve().is_relative_to(root / "src"),
            "Run make dev in the pinned checkout and activate its environment")
    print(f"SuPy {supy.__version__} @ {head}")


def read_rows(path, site, times, columns):
    df = pd.read_csv(path, float_precision="round_trip")
    require(df.site.eq(site).all(), f"Wrong site in {path}")
    require(df.time_utc.tolist() == times.strftime(DATE_FORMAT).tolist(),
            f"Expected complete ordered UTC interval ends in {path}")
    df.index = times
    values = df[columns].to_numpy(dtype=float)
    require(np.isfinite(values).all() and not (values == -999).any(),
            f"Missing model or forcing values in {path}")
    return df
