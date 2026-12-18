"""Derive two independent SUEWS columns directly from Urban-PLUMBER v1."""

import argparse
import json
from pathlib import Path

from netCDF4 import Dataset, date2num
import numpy as np
import pandas as pd
import yaml

from common import (DATE_FORMAT, HALF, PIN, SITES, SPIN_END, STEP, TIMES, check_pin, digest,
                    require)

MET = {"Wind_N": "m/s", "Wind_E": "m/s", "Tair": "K", "PSurf": "Pa",
       "Qair": "kg/kg", "Rainf": "kg/m2/s", "Snowf": "kg/m2/s",
       "SWdown": "W/m2", "LWdown": "W/m2"}
OBS = {"qh": "Qh", "qe": "Qle", "sw_up": "SWup", "lw_up": "LWup",
       "sw_down": "SWdown", "lw_down": "LWdown"}


def window(ds, site, variables):
    require(ds.sitename == SITES[site] and ds.version == "v1", "Site/version mismatch")
    require(ds.time_shown_in == "UTC" and ds.local_utc_offset_hours == 0 and
            ds.timestep_interval_seconds == 1800, "Expected half-hourly UK UTC data")
    t = ds["time"]
    target = date2num(HALF.to_pydatetime(), t.units, calendar=t.calendar)
    actual = t[:]
    require(not np.ma.is_masked(actual) and np.all(np.diff(actual) > 0),
            "Missing, duplicate or unordered times")
    i = np.searchsorted(actual, target[0])
    rows = slice(i, i + len(HALF))
    require(np.array_equal(actual[rows], target), "Incomplete August window")
    data, flags = pd.DataFrame(index=HALF), pd.DataFrame(index=HALF)
    for var, unit in variables.items():
        v, q = ds[var], ds[var + "_qc"]
        require(v.units == unit and "0: observed" in q.flag_meanings,
                f"Unexpected units or flags for {var}")
        data[var] = v[rows].astype(float).filled(np.nan).reshape(len(HALF))
        flags[var] = q[rows].filled(-1).reshape(len(HALF))
    require(flags.isin(range(4)).all().all(), "Unknown QC flag")
    return data, flags


def make_forcing(met):
    require(np.isfinite(met).all().all() and (met.Snowf == 0).all(),
            "Need complete snow-free forcing")
    # Each block mean applies to the preceding six 300 s steps.
    x = met.loc[HALF.repeat(6)].set_axis(TIMES)
    tc = x.Tair - 273.15
    vapour_pa = x.Qair * x.PSurf / (0.622 + 0.378 * x.Qair)
    saturation_pa = 611.2 * np.exp(17.67 * tc / (243.5 + tc))
    frame = pd.DataFrame(dict(
        year=TIMES.year, doy=TIMES.dayofyear, hour=TIMES.hour, minute=TIMES.minute,
        wind_ms=np.hypot(x.Wind_E, x.Wind_N), rh_pct=100 * vapour_pa / saturation_pa,
        tair_c=tc, pressure_hpa=x.PSurf / 100, rain_mm=x.Rainf * STEP,
        sw_down=x.SWdown, lw_down=x.LWdown, u_ms=x.Wind_E, v_ms=x.Wind_N,
        q_kgkg=x.Qair, pressure_pa=x.PSurf, tair_k=x.Tair), index=TIMES)
    require(frame.rh_pct.between(0, 100).all() and (frame.rain_mm >= 0).all()
            and (frame.sw_down >= 0).all() and (frame.lw_down > 0).all()
            and frame.pressure_hpa.between(900, 1100).all(), "Invalid UK forcing")
    require(np.allclose(frame.rain_mm.to_numpy().reshape(-1, 6).sum(axis=1),
                        met.Rainf * 1800, rtol=1e-12, atol=0), "Rain mismatch")
    return frame


def site_config(ds, site, sample):
    # Take only common scheme/cover parameters. Do not inherit the sample
    # location, population, heat schedule, building geometry or winter state.
    base = sample["sites"][0]["properties"]

    def scalar(name, units="1"):
        v = ds[name]
        require(v.units == units and not np.ma.is_masked(v[:]), name)
        return round(float(v[:].item()), 5)

    roof = scalar("roof_area_fraction")
    trees = scalar("tree_area_fraction")
    fractions = dict(paved=round(scalar("impervious_area_fraction") - roof, 5),
                     bldgs=roof, evetr=0.2 * trees, dectr=0.8 * trees,
                     grass=scalar("grass_area_fraction"),
                     bsoil=scalar("bare_soil_area_fraction"),
                     water=scalar("water_area_fraction"))
    require(abs(sum(fractions.values()) - 1) < 1e-6 and min(fractions.values()) >= 0,
            f"Invalid surface fractions {fractions}")
    prop = {k: base[k] for k in ("surfacearea", "pipecapacity", "runofftowater", "conductance")}
    for k, name, unit in [
        ("lat", "latitude", "degrees_north"), ("lng", "longitude", "degrees_east"),
        ("alt", "ground_height", "m"), ("z", "measurement_height_above_ground", "m"),
        ("z0m_in", "roughness_length_momentum", "m"),
        ("zdm_in", "displacement_height", "m")]:
        prop[k] = {"value": scalar(name, unit)}
    prop["timezone"] = {"value": 0}
    heat = scalar("anthropogenic_heat_flux_mean", "W/m2")
    days = ["working_day", "holiday"]
    # Constant limit of J11. No fit to the measured energy fluxes.
    density = scalar("resident_population_density", "person/km2") / 100
    defaults = base["anthropogenic_emissions"]
    co2 = {k: v for k, v in defaults["co2"].items()
           if k.startswith(("emission_heat_", "fraction_fossil_", "emission_factor_co2_fuel"))}
    prop["anthropogenic_emissions"] = {"co2": co2, "heat": {
        **{k: defaults["heat"][k] for k in ("qf0_beu", "baset_heating", "baset_cooling")},
        "popdensnighttime": density,
        "popdensdaytime": dict.fromkeys(days, density),
        "qf_a": dict.fromkeys(days, heat / density),
        "qf_b": dict.fromkeys(days, 0.0),
        "qf_c": dict.fromkeys(days, 0.0),
        "ahprof_24hr": {day: {str(i): 1. for i in range(1, 25)} for day in days}}}
    land = prop["land_cover"] = {}
    initial = {}
    for cover, fraction in fractions.items():
        params = land[cover] = dict(base["land_cover"][cover])
        params["sfr"] = {"value": round(fraction, 6)}
        params["irrigation_fraction"] = {"value": 0.}
        if cover in ("dectr", "evetr"):
            tree = "deciduous" if cover == "dectr" else "evergreen"
            params[f"height_{tree}_tree"] = {"value": scalar("tree_mean_height", "m")}
        if cover == "bldgs":
            params["bldgh"] = {"value": scalar("building_mean_height", "m")}
        state = initial[cover] = {"soilstore": {"value": 0.8 * params["soil_store_capacity"]["value"]}}
        if "lai" in params:
            state["lai_id"] = {"value": params["lai"]["lai_max"]["value"]}
            state["alb_id"] = {"value": params["alb_max"]["value"]}
    physics = dict(sample["model"]["physics"])
    physics.pop("ref", None)
    physics["net_radiation"] = {"narp": {"ldown": "observed"}}
    physics["emissions"] = {"heat": "J11",
                            "co2": {"anthropogenic": "none", "biogenic": "none"}}
    control = {"tstep": STEP, "forcing": {"timestamp_reference": "local_standard_time",
                                          "file": None},
               "output": {"freq": STEP, "groups": ["SUEWS"], "timestamp_reference": "follow"},
               "start_time": TIMES[0].isoformat(), "end_time": TIMES[-1].isoformat()}
    return {"name": site, "schema_version": sample["schema_version"],
            "description": f"{site} Urban-PLUMBER v1 with shared SuPy surface parameters",
            "model": {"control": control, "physics": physics},
            "sites": [{"name": site, "gridiv": 1, "properties": prop,
                       "initial_states": initial}]}


def prepare(site, root, inputs, out):
    from supy.data_model import SUEWSConfig
    from supy._run_rust import config_to_engine_yaml

    out.mkdir(parents=True, exist_ok=True)
    sample = root / "src/supy/sample_data/sample_config.yml"
    forcing = inputs / f"{SITES[site]}_metforcing_v1.nc"
    obs = inputs / f"{SITES[site]}_clean_observations_v1.nc"
    with Dataset(forcing) as ds:
        met_heat = ds["anthropogenic_heat_flux_mean"][:].item()
        met, flags = window(ds, site, MET)
        require((flags < 3).all().all(), "Missing forcing")
        config = site_config(ds, site, yaml.safe_load(sample.read_text()))
    frame = make_forcing(met)
    frame.to_csv(out / "forcing.csv", date_format=DATE_FORMAT)
    with (out / "radiation.inputs").open("w") as handle:
        for key in ("sw_down", "lw_down"):
            handle.write(f"erf.suews.{key} = " + " ".join(map(str, frame[key])) + "\n")
    flags.to_csv(out / "forcing_qc.csv", date_format=DATE_FORMAT)
    counts = flags.loc[HALF > SPIN_END].apply(pd.Series.value_counts).T
    counts.reindex(columns=range(4)).fillna(0).astype(int).to_csv(
        out / "scored_period_forcing_qc.csv", index_label="variable")
    with Dataset(obs) as ds:
        raw, quality = window(ds, site, dict.fromkeys(OBS.values(), "W/m2"))
    clean = raw.where((quality == 0) & np.isfinite(raw)).rename(
        columns={v: k for k, v in OBS.items()})
    clean["qn"] = clean.sw_down - clean.sw_up + clean.lw_down - clean.lw_up
    clean.to_csv(out / "observations.csv", date_format=DATE_FORMAT)
    quality.to_csv(out / "observations_qc.csv", date_format=DATE_FORMAT)
    path = out / "supy.yml"
    path.write_text(yaml.safe_dump(config, sort_keys=False))
    cfg = SUEWSConfig.from_yaml(path)
    engine = config_to_engine_yaml(cfg, for_file_output=False)
    (out / "config.yml").write_text(engine)
    resolved = yaml.safe_load(engine)
    p = resolved["sites"][0]["properties"]
    require(len(resolved["sites"]) == 1 and resolved["sites"][0]["gridiv"] == 1 and
            resolved["model"]["control"]["tstep"] == STEP and
            resolved["model"]["physics"]["net_radiation"]["value"] == 1,
            "Unexpected resolved configuration")
    audit = {"site": site, "gridiv": 1, "z_m": p["z"]["value"],
             "suews": PIN, "data": "https://doi.org/10.5281/zenodo.7104984",
             "latitude": p["lat"]["value"], "longitude": p["lng"]["value"],
             "z0m_m": p["z0m_in"]["value"], "zdm_m": p["zdm_in"]["value"],
             "qf": float(met_heat),
             "cover": {k: v["sfr"]["value"] for k, v in p["land_cover"].items() if "sfr" in v},
             "rain_mm": float(frame.rain_mm.sum()),
             "sha256": {f.name: digest(f) for f in (forcing, obs, sample, path,
                        out / "config.yml", out / "forcing.csv", out / "observations.csv",
                        out / "radiation.inputs", out / "observations_qc.csv",
                        out / "forcing_qc.csv", out / "scored_period_forcing_qc.csv")}}
    (out / "case.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(site, audit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("cases", type=Path)
    args = parser.parse_args()
    check_pin(args.root)
    for key in SITES:
        prepare(key, args.root, args.inputs, args.cases / key)
