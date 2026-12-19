"""Recreate the London WPS v5 intermediate files from public ARCO-ERA5 analyses."""
import argparse
import hashlib
import json
import struct
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

from london import START

STORE = "gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
UPPER = (
    ("temperature", "TT", "K", "Temperature"),
    ("u_component_of_wind", "UU", "m s-1", "U"),
    ("v_component_of_wind", "VV", "m s-1", "V"),
    ("specific_humidity", "SPECHUMD", "kg kg-1", "Specific Humidity"),
    ("geopotential", "GHT", "m", "Height"),
)
SURFACE = (
    ("surface_pressure", "PSFC", "Pa", "Surface Pressure"),
    ("mean_sea_level_pressure", "PMSL", "Pa", "Sea-level Pressure"),
    ("skin_temperature", "SKINTEMP", "K", "Sea-surface skin temperature"),
    ("sea_surface_temperature", "SST", "K", "Sea-surface temperature"),
    ("2m_temperature", "TT", "K", "Temperature at 2 m"),
    ("2m_dewpoint_temperature", "DEWPT", "K", "Dewpoint at 2 m"),
    ("10m_u_component_of_wind", "UU", "m s-1", "U at 10 m"),
    ("10m_v_component_of_wind", "VV", "m s-1", "V at 10 m"),
    ("snow_depth", "SNOW", "kg m-2", "Water equiv snow depth"),
    ("land_sea_mask", "LANDSEA", "0/1 Flag", "Land/Sea flag"),
    ("sea_ice_cover", "SEAICE", "0/1 Flag", "Ice flag"),
)
LAYERS = ((0, 7), (7, 28), (28, 100), (100, 289))
SOIL = tuple((f"soil_temperature_level_{n}", f"ST{a:03}{b:03}", "K",
              f"T of {a}-{b} cm ground layer") for n, (a, b) in enumerate(LAYERS, 1)) + tuple(
             (f"volumetric_soil_water_layer_{n}", f"SM{a:03}{b:03}", "m3 m-3",
              f"Soil moisture {a}-{b} cm") for n, (a, b) in enumerate(LAYERS, 1))
# Omit three pressure levels absent from the original WPS stream.
LEVELS = (1000, 975, 950, 925, 900, 875, 850, 825, 800, 775, 750, 700, 650, 600, 550, 500,
          450, 400, 350, 300, 250, 200, 150, 100, 70, 50, 30, 20, 10, 7, 5, 3, 2, 1)


def retrieve(dataset, stamp):
    t = int((stamp - datetime(1900, 1, 1)).total_seconds() // 3600)
    if (dataset["time"].attrs["units"] != "hours since 1900-01-01 00:00:00" or
            dataset["time"][t] != t):
        raise ValueError("Unexpected ARCO time axis")
    lat, lon = dataset["latitude"][:], dataset["longitude"][:]
    np.testing.assert_array_equal(lat, np.arange(90, -90.25, -0.25))
    np.testing.assert_array_equal(lon, np.arange(0, 360, 0.25))
    levels = list(dataset["level"][:])
    indices = [levels.index(p) for p in LEVELS]
    # The store chunks cover the globe. Read each time-variable pair once.
    x = np.arange(-48, 41) % len(lon)
    for key, *_ in (*UPPER, *SURFACE, *SOIL):
        field = dataset[key][t, ..., 128:181, :]
        a = field[..., ::-1, :][..., x]
        if a.ndim == 3:
            a = a[indices]
        yield key, a


def write_field(f, stamp, meta, height, field):
    """One WPS v5 slab on a regular latitude/longitude grid, earth-relative wind."""
    def record(payload):
        size = struct.pack(">i", len(payload))
        f.write(size + payload + size)

    def fixed(text, length):
        return text.ljust(length).encode("ascii")

    _, name, units, title = meta
    if field.shape != (53, 89) or not np.isfinite(field).all():
        raise ValueError(f"Check {stamp} {name} at {height}")
    record(struct.pack(">i", 5))
    record(struct.pack(">24sf32s9s25s46sfiii", fixed(stamp.strftime("%Y-%m-%d_%H:%M:%S"), 24),
                       0., fixed("ARCO-ERA5", 32), fixed(name, 9), fixed(units, 25),
                       fixed(title, 46), height, 89, 53, 0))
    record(struct.pack(">8sfffff", b"SWCORNER", 45., -12., 0.25, 0.25, 6371229.))
    record(struct.pack(">i", 0))
    record(field.astype(">f4").tobytes())


def encode(f, stamp, fields):
    for item in UPPER:
        raw = fields[item[0]]
        if item[1] == "GHT":
            raw = raw / np.float32(9.80665)
        elif item[1] == "SPECHUMD":
            # Match the archived conversion for one negative packing residual.
            # Leave positive values below 1.e-8 and supersaturation untouched.
            if raw.min() < -2.e-8:
                raise ValueError("Unexpected negative specific humidity")
            raw = np.where(raw < 0., np.float32(1.e-8), raw)
        for p, slab in zip(LEVELS, raw, strict=True):
            write_field(f, stamp, item, p*100., slab)
    for item in (*SURFACE, *SOIL):
        field = fields[item[0]]
        name = item[1]
        if name == "SST":
            # WPS needs a dense array. The London domain is wholly inland.
            field = np.where(np.isnan(field), 300., field)
        elif name == "SEAICE":
            field = np.where(np.isnan(field), 0., field)
        elif name == "SNOW":
            field = 1000.*field
        write_field(f, stamp, item, 201300. if name == "PMSL" else 200100., field)


def fetch(dest, hours):
    """Resume from checksum-verified analyses. Keep WPS files outside the repo."""
    expected = json.loads(Path(__file__).with_name("era5.json").read_text())
    if expected["store"] != STORE or expected["interval_hours"] != 6:
        raise ValueError("Check the input manifest")
    dataset = None
    dest.mkdir(parents=True, exist_ok=True)
    for h in range(0, hours+1, 6):
        stamp = START + timedelta(hours=h)
        target = dest / f"ERA5:{stamp:%Y-%m-%d_%H}"
        candidate = target
        if not target.exists():
            if dataset is None:
                import zarr
                dataset = zarr.open_consolidated("gs://" + STORE, mode="r",
                                                 storage_options={"token": "anon"})
            candidate = target.with_suffix(".part")
            with candidate.open("wb") as f:
                encode(f, stamp, dict(retrieve(dataset, stamp)))
        digest = hashlib.sha256(candidate.read_bytes()).hexdigest()
        if digest != expected["files_sha256"][target.name]:
            raise ValueError(f"Check source version and conversion for {target}, got {digest}")
        if target != candidate:
            candidate.replace(target)
        print("Verified", target.name, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--hours", type=int, choices=range(6, 199, 6), default=198)
    fetch(**vars(parser.parse_args()))
