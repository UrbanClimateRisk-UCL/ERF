"""Fetch the August 2010 AH4GUC hourly climatology over London only."""
import argparse
import hashlib
import json
import re
import time
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

import numpy as np

BASE = "https://urbanclimate.tse.ens.isct.ac.jp/opendap/public/AHE/AH4GUC/present/"
# 30 arc seconds. Integer indices refer to pixel corners, starting at 180 W, 90 N.
WEST, NORTH = 21546, 4599
NX, NY = 75, 38
SCALE = 1.e-5


def retrieve(url):
    for attempt in range(4):
        try:
            with urlopen(url, timeout=60) as response:
                return response.read().decode()
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2 ** (attempt + 1))


def load(raw, name):
    lines = [line.split(", ") for line in raw.splitlines() if line.startswith("band_1.")]
    if name not in raw or len(lines) != NY + 1 or lines[0][0] != "band_1.easting":
        raise ValueError(f"Unexpected OPeNDAP response for {name}")
    east = np.asarray(lines[0][1:], dtype=float)
    if east.size != NX or not np.allclose(east, (np.arange(NX) + WEST)/120 - 180, rtol=0, atol=1.e-8):
        raise ValueError(f"Unexpected pixel longitudes in {name}")
    data = np.empty((NY, NX))
    for j, (label, *values) in enumerate(lines[1:]):
        m = re.fullmatch(r"band_1\.band_1\[band_1\.northing=([\d.]+)\]", label)
        if not m or abs(float(m[1]) - (90 - (NORTH+j)/120)) > 1.e-8 or len(values) != NX:
            raise ValueError(f"Unexpected pixel row in {name}")
        data[j] = np.asarray(values, dtype=np.int64) * SCALE
    if not np.all((data >= 0) & (data <= 10000)):
        raise ValueError(f"Invalid anthropogenic heat in {name}")
    return data


def fetch(dest):
    dest.mkdir(parents=True, exist_ok=True)
    bounds = quote(f"band_1[{NORTH}:{NORTH+NY-1}][{WEST}:{WEST+NX-1}]")
    records = {}
    fields = []
    for hour in range(24):
        name = f"AHE_SSP3_2010_08_{hour:02d}HR_UTC.tif"
        if hour == 0:
            das = retrieve(BASE + name + ".das")
            if not all(term in das for term in ("Float64 scale_factor 1e-05", "Float64 add_offset 0;",
                       'GeoTransform "-180 0.0083333333333333 0 90 0 -0.0083333333333333"')):
                raise ValueError("Unexpected AH4GUC scale, offset or extent")
        url = BASE + name + ".ascii?" + bounds
        path = dest / (name + ".txt")
        raw = path.read_text() if path.is_file() else retrieve(url)
        fields.append(load(raw, name))
        path.write_text(raw)
        records[name] = {"url": url, "sha256": hashlib.sha256(raw.encode()).hexdigest()}
        time.sleep(0.35)
    values = np.stack(fields)
    (dest/"sources.json").write_text(json.dumps(records, indent=2) + "\n")
    np.savez(dest/"august.npz", flux=values, west=WEST, north=NORTH)
    print("August AH4GUC, UTC", values.shape, values.min(), values.max(), "W m-2")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    fetch(parser.parse_args().dest)
