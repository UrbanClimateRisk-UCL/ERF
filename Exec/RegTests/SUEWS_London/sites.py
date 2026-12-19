"""Map London surface properties and independent heat profiles to the ERF grid."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
import yaml
from netCDF4 import Dataset
from pyproj import Transformer

from heat import NORTH, WEST
from heat import NX as HEAT_NX
from heat import NY as HEAT_NY
from london import DX, INTERIOR, NX, NY, VARIANTS
from weather import array

SHA256 = "fcd7275a7a462d688a9de5247f3dfed24f99fbf73eab69268e01b071acaa8747"
HEIGHT = 80.0
COVER = ("paved", "bldgs", "evetr", "dectr", "grass", "bsoil", "water")
SOURCE = ("Paved", "Bldgs", "EveTr", "DecTr", "Grass", "Bsoil", "Water")
STRUCTURE = {
    "bldgs": ("Bldgs", "bldgh", "faibldg"),
    "evetr": ("EveTr", "height_evergreen_tree", "fai_evergreen_tree"),
    "dectr": ("DecTr", "height_deciduous_tree", "fai_deciduous_tree"),
}
# Match WPS's spherical Lambert grid. Projected x and y start at the domain centre.
PROJECT = Transformer.from_crs(4326, "+proj=lcc +lat_1=50 +lat_2=53 +lat_0=51.51 "
                               "+lon_0=-0.115 +R=6370000 +units=m", always_xy=True)
Y, X = np.indices((NY, NX))
IDS = Y * NX + X + 1
PATCH = (abs(X - 17) <= 1) & (abs(Y - 12) <= 1)  # 3 km square around UK-KCL


def grid(path):
    with Dataset(path) as f:
        lat, lon, z, scale = (array(f, key)[0] for key in
                              ("XLAT_M", "XLONG_M", "HGT_M", "MAPFAC_M"))
        if (lat.shape != (NY, NX) or f.DX != DX or f.DY != DX or (scale <= 0).any()
                or (array(f, "LANDMASK") != 1).any()):
            raise ValueError("Expected the inland London grid from namelist.wps")
    x, y = PROJECT.transform(lon, lat)
    for pos, index, n in ((x, X, NX), (y, Y, NY)):
        if np.max(np.abs(pos - DX * (index + 0.5 - n/2))) > 3:
            raise ValueError("WPS cell centres disagree with the London projection")
    return {"latitude": lat, "longitude": lon, "elevation": z, "area": (DX/scale)**2}


def properties(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Unexpected London SiteSelect revision")
    cols = (["Grid", "Year", "lat", "lng", "SurfaceArea", "z0", "zd"]
            + ["Fr_" + k for k in SOURCE]
            + [prefix + k[0] for k in STRUCTURE.values() for prefix in ("H_", "FAI_")])
    source = pd.read_csv(path, sep="\t", skiprows=1, usecols=cols)
    source = source[source.Grid > 0]  # omit the two -9 terminators
    x, y = PROJECT.transform(source.lng, source.lat)
    i, j = np.floor(x/DX + NX/2).astype(int), np.floor(y/DX + NY/2).astype(int)
    inside = (i >= 0) & (i < NX) & (j >= 0) & (j < NY)
    s = source[inside]
    if (not np.isfinite(s.values).all() or s.duplicated(["lat", "lng"]).any()
            or not (s.Year == 2015).all() or not (s.SurfaceArea == 1).all()):
        raise ValueError("Expected unique equal-area London samples with Year=2015")
    ids = j[inside]*NX + i[inside]
    count = np.bincount(ids, minlength=NX*NY).reshape(NY, NX)
    if count.min() < 90:
        raise ValueError("Insufficient London surface data in at least one cell")

    def average(values):
        return np.bincount(ids, weights=values).reshape(NY, NX) / count

    fractions = s[["Fr_" + k for k in SOURCE]].to_numpy()
    total = fractions.sum(axis=1)
    if (fractions < 0).any() or np.max(np.abs(total-1)) > 2.e-6:
        raise ValueError("Invalid source fractions")
    # Undo source text rounding before aggregating equal-area sample centres.
    props = {k: average(v) for k, v in zip(COVER, (fractions / total[:, None]).T)}
    props.update(z0m=average(s.z0), zdm=average(s.zd))
    for key, (suffix, h, fai) in STRUCTURE.items():
        height, frontal = s["H_" + suffix], s["FAI_" + suffix]
        if (height < 0).any() or (frontal < 0).any():
            raise ValueError(f"Unknown morphology for {key}")
        # Heights are conditional on cover. FAI is per unit plan area.
        numerator = average(height * fractions[:, COVER.index(key)] / total)
        props[h] = np.divide(numerator, props[key], out=np.zeros_like(numerator),
                             where=props[key] > 0)
        props[fai] = average(frontal)
    return props, count


def heat(path):
    # Polygon overlaps in the same Lambert projection as the target cells.
    with np.load(path) as f:
        if f["north"] != NORTH or f["west"] != WEST:
            raise ValueError("Unexpected heat tile origin")
        qf = f["flux"]
    if qf.shape != (24, HEAT_NY, HEAT_NX) or not np.isfinite(qf).all() or (qf < 0).any():
        raise ValueError("Invalid heat profiles")
    j, i = np.indices((HEAT_NY + 1, HEAT_NX + 1))
    pts = np.stack(PROJECT.transform((WEST+i)/120 - 180, 90 - (NORTH+j)/120), axis=-1)
    src = shapely.polygons(np.stack((pts[:-1, :-1], pts[:-1, 1:], pts[1:, 1:],
                                    pts[1:, :-1]), axis=-2)).ravel()
    x, y = (X-NX/2)*DX, (Y-NY/2)*DX
    target = shapely.box(x, y, x+DX, y+DX).ravel()
    dst, idx = shapely.STRtree(src).query(target, predicate="intersects")
    weights = shapely.area(shapely.intersection(target[dst], src[idx])) / DX**2
    if not np.allclose(np.bincount(dst, weights), 1, rtol=0, atol=1.e-9):
        raise ValueError("Incomplete AH4GUC tile")
    return np.asarray([np.bincount(dst, weights * a.ravel()[idx]).reshape(NY, NX)
                       for a in qf])


def field_mean(a, area):
    return np.broadcast_to(np.average(a, weights=area, axis=(-2, -1))[..., None, None], a.shape)


def uniform(props, area):
    out = {k: field_mean(a, area) for k, a in props.items()}
    for key, (_, h, _) in STRUCTURE.items():
        out[h] = field_mean(props[h], area * props[key])
    return out


def write_map(path, geo, fields, counts, profiles):
    with Dataset(path, "w") as f:
        f.createDimension("y", NY)
        f.createDimension("x", NX)
        f.createDimension("hour", 24)
        f.createVariable("hour", "i4", ("hour",))[:] = np.arange(24)
        f["hour"].long_name = "Hour of day in UTC"
        f.createVariable("suews_grid_id", "i4", ("y", "x"))[:] = IDS
        f.createVariable("sample_count", "i4", ("y", "x"))[:] = counts
        units = {"latitude": "degrees_north", "longitude": "degrees_east", "elevation": "m",
                 "area": "m2", "z0m": "m", "zdm": "m", **{h: "m" for _, h, _ in STRUCTURE.values()}}
        for key, a in {**geo, **fields}.items():
            v = f.createVariable(key, "f8", ("y", "x"))
            v.units = units.get(key, "1")
            v[:] = a
        v = f.createVariable("anthropogenic_heat", "f8", ("hour", "y", "x"))
        v.units = "W m-2"
        v.long_name = "AH4GUC August 2010 hourly profile supplied to J11"
        v[:] = profiles
        f.measurement_height_agl_m = HEIGHT
        f.source = "London SiteSelect (Year 2015), AH4GUC (August 2010), WPS geogrid"


def write_sites(dest, template, geo, props, profiles):
    """Use one resolved YAML per cell to avoid repeatedly decoding all sites."""
    doc = yaml.load(template.read_text(), Loader=yaml.CSafeLoader)
    doc = {k: v for k, v in doc.items() if not k.startswith("_")}
    site, = doc["sites"]
    p = site["properties"]
    heat_params = p["anthropogenic_emissions"]["heat"]
    density = heat_params["popdensnighttime"]
    if site["name"] != "UK-KCL" or density <= 0 or any(
            heat_params[key][day] != expected
            for day in ("working_day", "holiday")
            for key, expected in (("popdensdaytime", density), ("qf_b", 0), ("qf_c", 0))):
        raise ValueError("Use the resolved UK-KCL template with constant-limit J11")
    doc.update(name="London", description="London surface with AH4GUC hourly heat")
    root = dest / "sites"
    root.mkdir(exist_ok=True)
    for j, i in np.ndindex(IDS.shape):
        uid = int(IDS[j, i])
        site.update(gridiv=uid, name=f"London_{uid}")
        for key, source in (("lat", "latitude"), ("lng", "longitude"), ("alt", "elevation"),
                            ("surfacearea", "area"), ("z0m_in", "z0m"), ("zdm_in", "zdm")):
            data = geo if source in geo else props
            p[key] = {"value": float(data[source][j, i])}
        p["z"] = {"value": HEIGHT}
        for name in COVER:
            cover = p["land_cover"][name]
            cover["sfr"] = {"value": float(props[name][j, i])}
            if name in STRUCTURE:
                for key in STRUCTURE[name][1:]:
                    cover[key] = {"value": float(props[key][j, i])}
        # Keep the UK case's density as a normalisation only. The supplied
        # QF sets both the mean and the hourly pattern independently of QH.
        profile = profiles[:, j, i]
        mean = float(profile.mean())
        for day in ("working_day", "holiday"):
            heat_params["qf_a"][day] = mean / density
            heat_params["ahprof_24hr"][day] = {
                str(h+1): float(q/mean) if mean else 1.0 for h, q in enumerate(profile)}
        (root / f"site_{uid}.yml").write_text(
            yaml.dump(doc, Dumper=yaml.CSafeDumper, sort_keys=False))


def prepare(geo_file, source, heat_file, template, root, variants):
    geo = grid(geo_file)
    props, count = properties(source)
    profiles = heat(heat_file)
    for variant in variants:
        path = root / variant
        path.mkdir(parents=True, exist_ok=True)
        # Keep the boundary bands mapped in the interior contrasts. Use
        # exactly the cells that enter the statistics for the control means.
        interior = variant.startswith("interior_")
        region = INTERIOR if interior else np.ones_like(INTERIOR)
        area = geo["area"] * region
        mode = variant.removeprefix("interior_")
        land = props
        if mode not in ("mapped", "cover"):
            fields = uniform(props, area)
            land = {key: np.where(region, fields[key], a) for key, a in props.items()}
        flux = profiles
        if mode not in ("mapped", "heat"):
            flux = np.where(region, field_mean(profiles, area), profiles)
        if mode == "patch":
            # Only these nine hourly QF profiles differ from the mean case.
            flux = np.where(PATCH, profiles, flux)
        else:
            # Compare the integrated heat supply separately at every hour.
            np.testing.assert_allclose(field_mean(flux, area), field_mean(profiles, area),
                                       atol=1.e-10, rtol=0)
        for key in COVER:
            np.testing.assert_allclose(np.average(land[key], weights=area),
                                       np.average(props[key], weights=area),
                                       atol=1.e-12, rtol=0)
        if np.max(np.abs(sum(land[k] for k in COVER) - 1)) > 1.e-10:
            raise ValueError("Surface fractions do not close")
        if np.any(land["z0m"] <= 0) or np.any(land["zdm"] + land["z0m"] >= HEIGHT):
            raise ValueError("Invalid roughness at measurement height")
        write_map(path/"sites.nc", geo, land, count, flux)
        write_sites(path, template, geo, land, flux)
        print(variant, "sites", NX*NY, "samples", count.sum(), "QF", flux.min(), flux.max(),
              "roof", land["bldgs"].min(), land["bldgs"].max(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geo_file", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("heat_file", type=Path)
    parser.add_argument("template", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("variants", nargs="+", choices=VARIANTS)
    prepare(**vars(parser.parse_args()))
