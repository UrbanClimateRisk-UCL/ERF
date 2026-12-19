"""Exercise the real SUEWS ABI through ERF. Run with make check."""
import argparse
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import shutil
import struct
import subprocess

import yaml

HERE = Path(__file__).resolve().parent
PIN = (Path(__file__).resolve().parents[3] / "Source/LandSurfaceModel/SUEWS/adapter/SUEWS_REVISION").read_text().strip()
COLS = [(i, j) for j in range(4) for i in range(4)]
NAMES = ("interval step i j year doy hour minute wind rh tair hpa rain sw lw "
         "qh qe evap ustar tsurf albedo heat water rt rv cumulative qn qf qs "
         "runoff sw_up lw_up").split()
ATM = ("Cell", "XFace", "YFace", "ZFace", "RainAccum")


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def close(actual, expected, tolerance, name):
    check(abs(actual - expected) <= tolerance, f"{name}: {actual} != {expected}")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fab(root, name):
    # This test fixes one little-endian double AMReX FAB per field, no AMR.
    path = root / "Level_0" / f"{name}_D_00000"
    header, data = path.read_bytes().split(b"\n", 1)
    check(b"(8 7 6 5 4 3 2 1)" in header, f"unexpected FAB header {header}")
    values = struct.unpack(f"<{len(data)//8}d", data)
    check(all(map(math.isfinite, values)), f"non-finite {path}")
    return values


def same_state(a, b, coupled):
    for name in ATM:
        check(fab(a, name) == fab(b, name), f"{a} vs {b}: {name}")
    # BaseState contains three layers of ghosts, reconstructed at restart.
    # Compare all five valid components, excluding only the padding.
    av, bv = fab(a, "BaseState"), fab(b, "BaseState")
    check(len(av) == len(bv) == 7000, "unexpected BaseState layout")
    for c in range(5):
        for k in range(8):
            for i, j in COLS:
                index = 1400*c + 100*(k+3) + 10*(j+3) + i+3
                check(av[index] == bv[index], f"BaseState {c,i,j,k}")
    if coupled:
        for n in range(12):
            check(fab(a, f"LsmData{n}") == fab(b, f"LsmData{n}"), f"LSM field {n}")
        for name in ["Header", *(f"{i}_{j}.json" for i, j in COLS)]:
            check(digest(a / "suews_restart" / name) == digest(b / "suews_restart" / name),
                  f"changed restart data {name}")


def exchanges(log, first=1):
    rows = {}
    for line in log.splitlines():
        if not line.startswith("SUEWS_EXCHANGE "):
            continue
        values = list(map(float, line.split()[1:]))
        check(len(values) == len(NAMES) and all(map(math.isfinite, values)), line)
        row = dict(zip(NAMES, values))
        key = row["interval"], row["i"], row["j"]
        check(key not in rows, f"duplicate {key}")
        rows[key] = row
    check(set(rows) == {(n, i, j) for n in range(first, 4) for i, j in COLS},
          f"missing or unexpected exchanges: {len(rows)}")
    return rows


def budgets(run, rows, feedback, live, yaml_digest):
    start, end = run / "chk00000", run / "chk00450"
    old, new = fab(start, "Cell"), fab(end, "Cell")
    check(len(old) == len(new) == 7*128, "unexpected Kessler state layout")
    close(math.fsum(new[:128]), math.fsum(old[:128]), 1e-10, "dry mass")
    rain = fab(end, "RainAccum")
    u, v = fab(end, "XFace"), fab(end, "YFace")
    # SuewsSurface::Field order. Check the mid-window integrals, and the
    # actual inputs left for the next radiation call, outside the step code.
    middle = run / "chk00225"
    heat, water = (fab(middle, f"LsmData{n}") for n in (10, 11))
    skin, albedo = (fab(end, f"LsmData{n}") for n in (0, 1))
    residuals = []
    for i, j in COLS:
        previous = None
        added = total = 0
        for n in range(1, 4):
            r = rows[n, i, j]
            t = dt.datetime(2012, 1, 1, 11, 45) + dt.timedelta(seconds=n*300)
            check([r[x] for x in ("year", "doy", "hour", "minute", "step")] ==
                  [t.year, t.timetuple().tm_yday, t.hour, t.minute, n*150], "clock")
            check(r["rain"] > 0 and r["evap"] > 0 and r["qh"] > 0 and r["ustar"] > 0,
                  f"missing rain or transfer at {n,i,j}")
            total += r["rain"]
            close(total, r["cumulative"], 1e-12, "accumulated precipitation")
            if live:
                check(0 < r["sw"] < 1400 and 100 <= r["lw"] <= 600, "live radiation")
            else:
                check((r["sw"], r["lw"]) == [(200, 320), (220, 325), (210, 325)][n-1],
                      "prescribed radiation")
            close(r["qn"], r["sw"] + r["lw"] - r["sw_up"] - r["lw_up"], 1e-8, "Q*")
            close(r["qn"] + r["qf"], r["qh"] + r["qe"] + r["qs"], 1e-8, "energy")
            active = feedback and previous is not None
            close(r["heat"], 300*previous["qh"] if active else 0, 1e-5, "heat J/m2")
            close(r["water"], previous["evap"] if active else 0, 1e-11, "water kg/m2")
            added += r["water"]
            previous = r

        # Check forcing against the actual final ERF state saved independently.
        p = j*4 + i
        first = rows[1, i, j]
        close(heat[p], 150*first["qh"] if feedback else 0, 1e-5, "half heat")
        close(water[p], first["evap"]/2 if feedback else 0, 1e-11, "half water")
        if live and not feedback:
            check((skin[p], albedo[p]) == (285, 0.06), "radiation changed with feedback off")
        else:
            close(0.98 * 5.670374419e-8 * skin[p]**4 + 0.02*r["lw"], r["lw_up"],
                  1e-9, "effective skin emission plus reflection")
            close(albedo[p], r["albedo"], 1e-12, "albedo")
        rho, rt, rv = new[p], new[128+p], new[512+p]
        qv = rv/rho
        pressure = 1e5*(287*rt*(1 + (461.505/287)*qv)/1e5)**1.4
        close(r["hpa"], pressure/100, 1e-9, "pressure")
        close(r["tair"], pressure/(rho*(287 + 461.505*qv)) - 273.15, 1e-9, "temperature")
        wind = math.hypot(u[5*j+i]+u[5*j+i+1], v[p]+v[p+4])/2
        close(r["wind"], wind, 1e-12, "wind")
        close(r["rv"], rv, 1e-14, "vapour")
        close(r["rt"], rt, 1e-12, "rho theta")
        # Independently recover vapour pressure from dry density times qv.
        # The Flatau fit here is for this warm sounding only (ERF_MicrophysicsUtils.H).
        es = 0
        for coef in (-0.976195544e-15, -0.952447341e-13, 0.640689451e-10,
                     0.206739458e-7, 0.302950461e-5, 0.264847430e-3,
                     0.142986287e-1, 0.443987641, 6.11239921):
            es = es * (r["tair"] - 0.01) + coef
        close(r["rh"], rv*461.505*(r["tair"]+273.15)/es, 1e-9, "RH percent")
        # RainAccum has three ghost cells on every side.
        close(total, rain[300 + 10*(j+3) + i+3], 1e-12, "rain vs Kessler")
        change = 80 * math.fsum(new[m] - old[m] for m in range(512+p, 896, 16))
        residuals.append(abs(change + total - added))
        payload = json.loads((end / "suews_restart" / f"{i}_{j}.json").read_text())["payload"]
        check(payload["suews"] == PIN and payload["grid_id"] == 1 and
              payload["yaml_sha256"] == yaml_digest and payload["last"] == [2012, 1, 12, 0]
              and payload["checkpoint"], "native SUEWS state or input identity")
    close(max(residuals), 0, 1e-7, "closed column water kg/m2")
    print(f"{run.name}: rain={total:.12g} mm, applied water={added:.12g} kg/m2, "
          f"max water residual={max(residuals):.3g} kg/m2")


def with_rrtmgp(inputs, output, rrtmgp, stride):
    """Use the same gas and cloud coefficients for both small cases."""
    coeff = output / "coeff"
    coeff.mkdir()
    for pattern in ("rrtmgp/data/rrtmgp-data-*.nc", "extensions/cloud_optics/*.nc"):
        for path in rrtmgp.glob(pattern):
            (coeff / path.name).symlink_to(path.resolve())
    inputs = "\n".join(line for line in inputs.splitlines()
                       if not line.startswith(("erf.suews.sw_down", "erf.suews.lw_down")))
    # Match ERF's no-LSM albedo before the first exchange.
    return inputs + f"""
erf.radiation_model = RRTMGP
erf.rad_freq_in_steps = {stride}
erf.rad_nvar = 64
erf.rad_do_subcol_sampling = false
erf.o3vmr = 3e-8
erf.rad_t_sfc = 285
erf.suews.initial_albedo = 0.06
erf.rrtmgp_file_path = ../coeff
"""


def main():
    parser = argparse.ArgumentParser()
    for name in ("exe", "yaml", "output", "baseline", "rrtmgp"):
        parser.add_argument("--" + name, type=Path, required=name in ("exe", "yaml", "output"))
    args = parser.parse_args()
    check(args.exe.is_file() and args.yaml.is_file(), "supply EXE and KCL files")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    config = yaml.safe_load(args.yaml.read_text())
    site, = [s for s in config["sites"] if s["gridiv"] == 1]
    properties = site["properties"]
    check(site["name"] == "KCL" and properties["z"]["value"] == 40 and
          properties["timezone"]["value"] == 0, "expected KCL at 40 m, UTC")
    link = subprocess.check_output(["ldd", args.exe], text=True)
    (output / "ldd.log").write_text(link)
    check("liberf_suews.so" in link and "not found" not in link, "missing shared library")
    live = args.rrtmgp is not None
    inputs = (HERE / "inputs").read_text()
    if live:
        inputs = with_rrtmgp(inputs, output, args.rrtmgp, 1)
        inputs += "erf.rad_cons_lat = 51.51\nerf.rad_cons_lon = -0.12\n"
    (output / "inputs").write_text(inputs)

    def run(name, *overrides, exe=args.exe, error=None):
        work = output / name
        work.mkdir()
        (work / "sounding").symlink_to(HERE / "sounding")
        (work / "kcl.yml").symlink_to(args.yaml.resolve())
        logfile = work / "run.log"
        with logfile.open("w") as stream:
            result = subprocess.run([exe.resolve(), "../inputs", *overrides], cwd=work,
                                    stdout=stream, stderr=subprocess.STDOUT, timeout=300)
        log = logfile.read_text()
        if error:
            check(result.returncode != 0 and error in log, f"expected {error}, see {logfile}")
        else:
            check(result.returncode == 0 and "AMReX (" in log and "finalized" in log and
                  (work / "chk00450").is_dir(), f"run failed, see {logfile}")
        return log

    none = "erf.land_surface_model=None"
    run("none", none)
    # Constant-dz microphysics must restore its sedimentation spacing even
    # when there is no active land model. This checkpoint is mid-rain.
    run("none_resumed", none, "erf.restart=../none/chk00225")
    same_state(output / "none/chk00450", output / "none_resumed/chk00450", False)
    print("No-LSM Kessler restart matches the uninterrupted case")
    if args.baseline:
        check("liberf_suews" not in subprocess.check_output(["ldd", args.baseline], text=True),
              "baseline must use a build without SUEWS")
        run("baseline", none, exe=args.baseline)
        run("baseline_resumed", none, "erf.restart=../baseline/chk00225", exe=args.baseline)
        same_state(output / "baseline/chk00450", output / "baseline_resumed/chk00450", False)
        same_state(output / "none/chk00450", output / "baseline/chk00450", False)
        print("Separate default build matches no-LSM control")
    off = exchanges(run("off", "erf.suews.feedback=false"))
    on = exchanges(run("on"))
    same_state(output / "none/chk00450", output / "off/chk00450", False)
    for name, rows in (("off", off), ("on", on)):
        budgets(output / name, rows, name == "on", live, digest(args.yaml))
    for i, j in COLS:
        check(off[1, i, j] == on[1, i, j], "premature feedback")
        for key in ("tair", "rv", "wind", "rt", "qh"):
            check(abs(on[2, i, j][key] - off[2, i, j][key]) > 1e-9, f"no response in {key}")
        if live:
            for key in ("sw", "lw"):
                check(abs(on[2, i, j][key] - off[2, i, j][key]) > 1e-6, f"no response in {key}")
    resumed = exchanges(run("resumed", "erf.restart=../on/chk00225"), first=2)
    check(resumed == {k: r for k, r in on.items() if k[0] >= 2}, "restart exchanges")
    same_state(output / "on/chk00450", output / "resumed/chk00450", True)
    for n in range(1, 4):
        r = on[n, 0, 0]
        print(f"interval {n}: " + " ".join(f"{k}={r[k]:.12g}" for k in
              ("sw", "lw", "rain", "qh", "qe", "evap", "heat", "water", "wind", "tair")))
    print("Exact no-LSM/off state and rainy restart. Heat, water, radiation and response passed.")

    # Use a private copy to exercise missing-state handling.
    damaged = output / "damaged"
    shutil.copytree(output / "on/chk00225", damaged, ignore=shutil.ignore_patterns("0_0.json"))
    run("missing", "erf.restart=../damaged", error="SUEWS load failed")
    run("clock", "erf.fixed_dt=7", error="fixed_dt must divide")
    run("height", "erf.suews.height=41", error="YAML forcing height")
    run("top", "erf.kessler_closed_rain_top=false", error="kessler_closed_rain_top")
    run("timezone", "erf.suews.utc_offset_minutes=60", error="UTC offset differs")
    run("duplicate", "erf.suews.rain_mm=0", error="cannot prescribe rain")
    run("grid", "erf.suews.grid_id=999", error="SUEWS create failed")
    run("wall", "zlo.theta_grad=0.01", error="requires an unforced")
    run("changed", "erf.restart=../on/chk00225", "erf.suews.feedback=false",
        error="incompatible restart header")
    if live:
        run("pool", "erf.rad_nvar=12", error="set erf.rad_nvar")
    else:
        external = ["erf.moisture_model=Kessler_NoRain", "erf.suews.rain_mm=0.2 0.1 0.4"]
        rainy = exchanges(run("external", *external))
        replay = exchanges(run("external_resume", *external,
                               "erf.restart=../external/chk00225"), first=2)
        check(replay == {k: r for k, r in rainy.items() if k[0] >= 2}, "external restart")
        for (n, i, j), row in rainy.items():
            close(row["rain"], [0.2, 0.1, 0.4][int(n)-1], 1e-12, "external rain")
        run("source_change", "erf.restart=../external/chk00225",
            error="incompatible restart header")
        print("External rain and restart verified")
        deck = (HERE / "sounding").read_text()
        (output / "calm").write_text(deck.replace(" 4 1\n", " 0 0\n"))
        calm = run("still", "erf.input_sounding_file=../calm")
        check(calm.count("SUEWS_WIND_FLOOR") == 3, "missing calm wind diagnostics")
        check(all(r["wind"] == 0.01 for r in exchanges(calm).values()), "invalid calm wind")
        for field in ("XFace", "YFace"):
            check(max(map(abs, fab(output / "still/chk00450", field))) < 1e-12, "spurious momentum")
        (output / "wet").write_text(deck.replace("294  3", "294 20").replace("297  1", "297 20"))
        wet = exchanges(run("wet_top", "erf.input_sounding_file=../wet"))
        budgets(output / "wet_top", wet, True, False, digest(args.yaml))
        if args.baseline:
            # Legacy wet-top behaviour must remain unchanged when SUEWS is off.
            legacy = [none, "erf.input_sounding_file=../wet", "erf.kessler_closed_rain_top=false"]
            run("legacy", *legacy)
            run("old", *legacy, exe=args.baseline)
            same_state(output / "legacy/chk00450", output / "old/chk00450", False)
            print("Wet-top legacy run matches independent control")
        print("Calm momentum and closed wet-top water balance passed")
        # Check the origin even for checkpoints before the first exchange.
        run("changed_origin", 'start_datetime="2012-01-01 23:55:00"',
            "erf.restart=../on/chk00000", error="incompatible restart header")
        (output / "dry").write_text("1000 285 4\n0 285 4 4 1\n640 288 4 4 1\n")
        log = run("rollover", 'start_datetime="2012-01-01 23:55:00"',
                  "erf.input_sounding_file=../dry", "erf.suews.sw_down=0 0 0")
        night = exchanges(log)
        check(all(r["rain"] == r["sw"] == 0 for r in night.values()), "dry night forcing")
        row = night[1, 0, 0]
        check([row[x] for x in ("year", "doy", "hour", "minute")] == [2012, 2, 0, 0],
              "local midnight rollover")
        print("Local midnight rollover and rejection of changed origin passed")
    print("Rejected missing state, invalid step, height, site and overlapping boundary forcing")


if __name__ == "__main__":
    main()
