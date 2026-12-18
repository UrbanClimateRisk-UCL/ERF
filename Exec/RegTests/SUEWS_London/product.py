"""Collect checked ERF snapshots into one NetCDF time series for a London run."""
import argparse
import json
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

from london import DX, INTERIOR, NX, NY, VARIANTS
from verify import INTERVAL, require, verify

HEIGHTS = (100, 300, 500, 1000, 2000)
# All names in the first two groups retain the ERF field name and units.
AVERAGE = {
    "suews_qh": "SUEWS sensible heat flux",
    "suews_qe": "SUEWS latent heat flux",
    "suews_qn": "SUEWS net radiation",
    "suews_qf": "Anthropogenic heat flux",
    "suews_qs": "Storage heat flux",
    "suews_qh_applied": "Sensible heat flux applied in ERF",
    "sw_flux_dn": "Downwelling shortwave radiation supplied to SUEWS",
    "lw_flux_dn": "Downwelling longwave radiation supplied to SUEWS",
    "suews_sw_up": "SUEWS upwelling shortwave radiation",
    "suews_lw_up": "SUEWS upwelling longwave radiation",
}
POINT = {
    "suews_tair_c": ("Air temperature at the SUEWS sampling height", "degree_Celsius"),
    "suews_pressure_hpa": ("Air pressure at the SUEWS sampling height", "hPa"),
    "suews_wind_ms": ("Wind speed supplied to SUEWS", "m s-1"),
    "suews_rh_pct": ("Relative humidity with respect to liquid water", "%"),
    "suews_tsurf_c": ("SUEWS aerodynamic surface temperature", "degree_Celsius"),
    "t_sfc": ("Radiative skin temperature from SUEWS longwave fluxes at emissivity 0.98", "K"),
    "suews_ustar": ("SUEWS friction velocity", "m s-1"),
    "albedo": ("SUEWS bulk albedo", "1"),
}
TOTAL = {
    "suews_rain_mm": ("Rain supplied by ERF", "mm"),
    "suews_evap_mm": ("Signed SUEWS evaporation", "mm"),
    "suews_runoff_mm": ("SUEWS runoff", "mm"),
    "suews_heat_added": ("Heat added to ERF", "J m-2"),
    "suews_water_added": ("Water added to ERF", "kg m-2"),
}
PROFILE = {
    "temp": ("Air temperature", "K"), "qv": ("Water vapour mixing ratio", "kg kg-1"),
    "qc": ("Cloud water mixing ratio", "kg kg-1"), "qp": ("Rain mixing ratio", "kg kg-1"),
    "x_velocity": ("Grid x wind", "m s-1"), "y_velocity": ("Grid y wind", "m s-1"),
    "z_velocity": ("Vertical velocity", "m s-1"),
}


def interpolate(z, data, height):
    """Linear point sample in physical height above the local ground."""
    j, i = np.indices(z.shape[1:])
    hi = np.sum(z < height, axis=0)
    require((hi > 0).all() and (hi < len(z)).all(), f"Cannot bracket {height} m")
    lower = (hi-1, j, i)
    upper = (hi, j, i)
    f = (height-z[lower]) / (z[upper]-z[lower])
    return {key: data[key][lower]+f*(data[key][upper]-data[key][lower]) for key in PROFILE}


def define(f, sites, variant, feedback, radiation):
    f.title = "London ERF and SUEWS, half-hour intervals ending in UTC"
    f.surface = variant
    f.radiation = radiation
    f.land_feedback = int(feedback)
    f.history = "Derived from native ERF NetCDF plots by SUEWS_London/product.py"
    f.sampling_height_agl_m = 80.
    f.exchange_interval_seconds = INTERVAL
    f.feedback_note = ("When enabled, the preceding exchange supplies the heat and water "
                       "applied over each five-minute interval. The first interval has no feedback.")
    f.analysis_note = "Use time > 86400 s and interior = 1 for the seven-day summary"
    for key, size in (("time", None), ("height", len(HEIGHTS)), ("y", NY), ("x", NX), ("nv", 2)):
        f.createDimension(key, size)

    def axis(name, unit, label):
        v = f.createVariable(name, "f8", (name,))
        v.long_name, v.units = label, unit
        return v

    t = axis("time", "seconds since 2012-08-15 00:00:00 +00:00", "End of interval")
    t.standard_name, t.calendar, t.bounds = "time", "standard", "time_bounds"
    f.createVariable("time_bounds", "f8", ("time", "nv"))
    h = axis("height", "m", "Height above ground")
    h.positive, h.standard_name = "up", "height"
    h[:] = HEIGHTS
    for name, size in (("x", NX), ("y", NY)):
        v = axis(name, "m", f"Projected {name} from the south-west corner")
        v.standard_name = f"projection_{name}_coordinate"
        v[:] = DX*(np.arange(size)+0.5)
    crs = f.createVariable("crs", "i4")
    crs.grid_mapping_name = "lambert_conformal_conic"
    crs.standard_parallel = [50., 53.]
    crs.longitude_of_central_meridian = -0.115
    crs.latitude_of_projection_origin = 51.51
    crs.earth_radius = 6370000.
    crs.false_easting, crs.false_northing = DX*NX/2, DX*NY/2
    crs.assignValue(0)
    for key, v in sites.variables.items():
        if v.dimensions == ("y", "x"):
            item = f.createVariable(key, v.dtype, v.dimensions, zlib=True)
            item.setncatts({k: v.getncattr(k) for k in v.ncattrs() if k != "_FillValue"})
            item[:] = v[:]
    f["elevation"].long_name = "WPS cell elevation used in the site metadata"
    ground = f.createVariable("z_surf", "f8", ("y", "x"), zlib=True)
    ground.long_name = "ERF fitted ground elevation used for height interpolation"
    ground.coordinates, ground.grid_mapping, ground.units = "latitude longitude", "crs", "m"
    mask = f.createVariable("interior", "i1", ("y", "x"))
    mask.long_name = "Cells outside the four-cell lateral boundary bands"
    mask[:] = INTERIOR

    def field(key, label, unit, method, profile=False):
        dims = ("time", "height", "y", "x") if profile else ("time", "y", "x")
        v = f.createVariable(key, "f4", dims, zlib=True, complevel=3, shuffle=True)
        v.long_name, v.units = label, unit
        v.coordinates, v.grid_mapping = "latitude longitude", "crs"
        v.cell_methods = f"time: {method}"

    for key, label in AVERAGE.items():
        field(key, label, "W m-2", "mean")
    for key, (label, unit) in POINT.items():
        field(key, label, unit, "point")
    for key, (label, unit) in TOTAL.items():
        field(key, label, unit, "sum")
    for key, (label, unit) in PROFILE.items():
        field(key, label, unit, "point", True)


class Collector:
    """Aggregate six completed exchanges and the matching atmospheric snapshot."""

    def __init__(self, f):
        self.f = f
        self.ground = None
        self.total = {}

    def __call__(self, kind, n, fields):
        if n == 0:
            if kind == "surface":
                self.ground = fields["z_surf"]
                self.f["z_surf"][:] = self.ground
            return
        if kind == "surface":
            for key in (*AVERAGE, *TOTAL):
                self.total[key] = self.total.get(key, 0.) + fields[key]
            if n % 6:
                return
            row = n//6 - 1
            end = n*INTERVAL
            self.f["time"][row] = end
            self.f["time_bounds"][row] = [end-6*INTERVAL, end]
            for key, a in self.total.items():
                self.f[key][row] = a / 6 if key in AVERAGE else a
            self.total.clear()
            for key in POINT:
                self.f[key][row] = fields[key]
        else:
            z = fields["z_phys"] - self.ground
            for k, height in enumerate(HEIGHTS):
                for key, a in interpolate(z, fields, height).items():
                    self.f[key][n-1, k] = a


def collect(work, run, variant, feedback, radiation, minutes):
    require(minutes % 30 == 0, "Use complete 30 min periods")
    dest = run / "analysis.nc"
    tmp = run / "analysis.nc.part"
    deck = (run / "inputs").read_text()
    has_live = "erf.radiation_model = RRTMGP" in deck
    require(has_live == (radiation == "rrtmgp"), "Check the radiation mode against inputs")
    with Dataset(work / "setups" / variant / "sites.nc") as sites, Dataset(tmp, "w") as f:
        define(f, sites, variant, feedback, radiation)
        result = verify(work, run, variant, feedback, minutes, 30, cache=Collector(f))
        require(f["time"].size == minutes//30, "Incomplete product")
    tmp.replace(dest)
    (run / "verification.json").write_text(json.dumps(result, indent=2) + "\n")
    print("Saved", dest, "and verification.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("run", type=Path)
    parser.add_argument("--variant", choices=VARIANTS,
                        default="mapped")
    parser.add_argument("--feedback", choices=("true", "false"), default="true")
    parser.add_argument("--radiation", choices=("tower", "rrtmgp"), default="tower")
    parser.add_argument("--minutes", type=int, default=30)
    args = parser.parse_args()
    args.feedback = args.feedback == "true"
    collect(**vars(args))
