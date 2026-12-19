"""Validate London met_em files and derive the relative humidity ERF consumes."""
import argparse
import shutil
from datetime import timedelta
from pathlib import Path

import numpy as np
from netCDF4 import Dataset, chartostring

from london import DX, NX, NY, START

# Match the gas constants and liquid saturation curve in ERF_MetgridUtils.H.
EPS = 287.0 / 461.505


def array(ds, name):
    a = ds[name][:]
    if np.ma.is_masked(a) or not np.isfinite(a).all():
        raise ValueError(f"{ds.filepath()} has missing or non-finite {name}")
    return np.asarray(a, dtype=float)


def saturation(t):
    return 611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65))


def derive(ds):
    """WPS has dewpoint in the surface slot and specific humidity aloft."""
    for key in ("GHT", "MAPFAC_M", "MAPFAC_U", "MAPFAC_V", "XLAT_M", "XLONG_M",
                "SKINTEMP", "PSFC", "UU", "VV"):
        array(ds, key)
    if not (array(ds, "LANDMASK") == 1).all():
        raise ValueError("Select an inland domain, including any water within SUEWS sites")
    pressure = array(ds, "PRES")
    temp = array(ds, "TT")
    q = array(ds, "SPECHUMD")[:, 1:]
    dewpoint = array(ds, "DEWPT")
    if not (pressure.shape == temp.shape == ds["SPECHUMD"].shape
            and np.all(pressure > 0) and np.all(np.diff(pressure[:, 1:], axis=1) < 0)
            and np.all((temp > 160) & (temp < 340))
            and np.all((dewpoint > 240) & (dewpoint < 320))
            and np.all((q >= 0) & (q < 0.06))):
        raise ValueError("Invalid thermodynamic input")
    # The coarse ERA5 orography differs from WPS. Reduce the analysed MSL
    # pressure to the local ground using an isothermal moist surface layer.
    mslp = array(ds, "PMSL")
    if not np.all((mslp > 90000) & (mslp < 110000)):
        raise ValueError("Expected PMSL in Pa")
    ground = array(ds, "HGT_M")
    vapour = np.empty_like(pressure)
    vapour[:, 0] = saturation(dewpoint)
    tv = temp[:, 0] / (1 - (1 - EPS) * vapour[:, 0] / mslp)
    psfc = mslp * np.exp(-9.81 * ground / (287.0 * tv))
    pressure[:, 0] = psfc
    vapour[:, 1:] = pressure[:, 1:] * q / (EPS + (1 - EPS) * q)
    rh = 100 * vapour / saturation(temp)
    if not np.all(np.isfinite(rh) & (rh >= 0) & (vapour < pressure)):
        raise ValueError("Invalid vapour pressure")
    # Do not clip to saturation. The ERF inverse must recover the input q.
    return rh, psfc


def prepare(src, dst, hours):
    if src.resolve() == dst.resolve():
        raise ValueError("Keep the original WPS output separate")
    dst.mkdir(parents=True, exist_ok=True)
    for h in range(0, hours + 1, 6):
        time = START + timedelta(hours=h)
        stamp = time.strftime("%Y-%m-%d_%H:%M:%S")
        source = src / f"met_em.d01.{stamp}.nc"
        path = dst / source.name.replace(":", "_")
        with Dataset(source) as ds:
            if (chartostring(ds["Times"][:]).tolist() != [stamp]
                    or ds["HGT_M"].shape != (1, NY, NX)
                    or ds.DX != DX or ds.DY != DX or "RH" in ds.variables):
                raise ValueError(f"Unexpected WPS file {source}")
            rh, psfc = derive(ds)
        shutil.copyfile(source, path)
        with Dataset(path, "r+") as ds:
            ds["PSFC"][:] = psfc
            ds["PRES"][:, 0] = psfc
            v = ds.createVariable("RH", "f4", ds["TT"].dimensions)
            v.units = "%"
            v.description = "Relative humidity with respect to liquid water"
            v[:] = rh
            ds.FLAG_RH = np.int32(1)
            ds.history = "London metgrid preparation from ARCO ERA5. PSFC reduced from PMSL to HGT_M."
        print(stamp, "RH (%)", round(float(rh.min()), 3), round(float(rh.max()), 3))


def configure(folder, template, wps, geog, hours):
    if wps is None or geog is None or not wps.is_dir() or not geog.is_dir():
        raise ValueError("Supply WPS and static geography directories")
    text = template.read_text()
    for key, value in (("@WPS@", wps), ("@GEOG@", geog)):
        path = str(value.resolve())
        if "'" in path or "\n" in path:
            raise ValueError(f"Unsupported namelist path {path!r}")
        text = text.replace(key, path)
    end = START + timedelta(hours=hours)
    text = text.replace("2012-08-23_06:00:00", end.strftime("%Y-%m-%d_%H:%M:%S"))
    (folder / "namelist.wps").write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("src", type=Path)
    parser.add_argument("dst", type=Path)
    parser.add_argument("--hours", type=int, choices=range(6, 199, 6), default=198)
    parser.add_argument("--namelist", type=Path)
    parser.add_argument("--wps", type=Path)
    parser.add_argument("--geog", type=Path)
    args = parser.parse_args()
    if args.namelist:
        configure(args.src, args.namelist, args.wps, args.geog, args.hours)
    else:
        prepare(args.src, args.dst, args.hours)
