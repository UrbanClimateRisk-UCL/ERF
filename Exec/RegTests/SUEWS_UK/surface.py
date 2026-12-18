"""ERF 2D plot stream for the homogeneous UK column experiment."""

import hashlib

import numpy as np

from common import START, STEP, TIMES, digest, require

DT = 10
STRIDE = STEP // DT
NX = NY = 4
PREFIX = "surface"
TIME_UNITS = f"seconds since {START:%Y-%m-%d %H:%M:%S} UTC"

# Preserve the order at the SUEWS_EXCHANGE write in ERF_SUEWS.cpp.
VALUES = ("wind_ms rh_pct tair_c pressure_hpa rain_mm sw_down lw_down qh qe "
          "evap_mm ustar tsurf_c albedo heat_added water_added rho_theta rho_qv "
          "cumulative qn qf qs runoff_mm sw_up lw_up").split()
EXCHANGE = "n steps i j year doy hour minute".split() + VALUES

# The deck and reader use the same ERF variable names. Three exchange fields
# already have standard names in the surface catalogue.
FIELDS = {key: "suews_" + key for key in
          ["exchange_time", "grid_id", "height", "feedback", *VALUES, "qh_applied", "z0m", "zdm"]}
FIELDS.update(sw_down="sw_flux_dn", lw_down="lw_flux_dn", albedo="albedo", t_sfc="t_sfc")


def filenames():
    return [f"{PREFIX}{n * STRIDE:05d}_d01.nc" for n in range(len(TIMES) + 1)]


def snapshot(ds, elapsed, path):
    """Validate the entire horizontal plane, including the fill-only initial plot."""
    require(getattr(ds, "current_time_units", None) == TIME_UNITS, f"{path}: wrong UTC origin")
    time = getattr(ds, "current_time", None)
    require(np.ndim(time) == 0 and time == elapsed, f"{path}: expected current_time={elapsed}")
    fields = {}
    for key, name in FIELDS.items():
        var = ds.variables.get(name)
        require(var is not None and var.dimensions == ("nz", "ny", "nx") and
                var.shape == (1, NY, NX) and var.dtype.kind == "f",
                f"{path}: missing or malformed {name}")
        plane = var[0, :, :]
        # netCDF4 masks declared missing values. At startup inspect the stored
        # sentinel itself, and at every exchange reject even one masked cell.
        if elapsed == 0:
            require((np.ma.getdata(plane) == -999).all(), f"{path}: non-empty startup {name}")
        else:
            data = np.ma.getdata(plane)
            require(not np.ma.is_masked(plane) and np.isfinite(data).all() and (data != -999).all(),
                    f"{path}: invalid {name}")
            fields[key] = data
    if elapsed:
        require((fields["exchange_time"] == elapsed).all(), f"{path}: stale SUEWS exchange")
    return fields


def read_surface(directory, case):
    """Open one file at a time. The full eight-day set of 4x4 planes takes 9 MiB."""
    from netCDF4 import Dataset

    names = filenames()
    actual = {p.name for p in directory.glob(f"{PREFIX}*.nc")}
    mismatch = actual.symmetric_difference(names)
    if mismatch:
        raise ValueError(f"{directory}: missing or unexpected surface files {sorted(mismatch)[:3]}")

    fields = {key: np.empty((len(TIMES), NY, NX)) for key in FIELDS}
    manifest = hashlib.sha256()
    for n, name in enumerate(names):
        path = directory / name
        with Dataset(path) as ds:
            for key, plane in snapshot(ds, n * STEP, path).items():
                fields[key][n - 1] = plane
        # Reproducible with "sha256sum surface*_d01.nc | sha256sum", including startup.
        manifest.update(f"{digest(path)}  {name}\n".encode())

    for key, expected in (("grid_id", case["gridiv"]), ("height", case["z_m"])):
        require((fields[key] == expected).all(), f"Host {key} mismatch")
    flag = fields["feedback"][0, 0, 0]
    require(flag in (0, 1) and (fields["feedback"] == flag).all(), "Invalid or mixed feedback")
    for key in ("z0m", "zdm"):
        np.testing.assert_allclose(fields[key], case[key + "_m"], rtol=1e-10)
    require((fields["t_sfc"] > 0).all(), "Invalid surface temperature")
    np.testing.assert_allclose(fields["qh_applied"], fields["heat_added"] / STEP, rtol=0, atol=1e-8)
    return fields, bool(flag), manifest.hexdigest()
