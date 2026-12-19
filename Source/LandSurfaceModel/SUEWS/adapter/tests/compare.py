"""Run real SuPy offline, then drive the installed C ABI in separate processes."""

import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import supy as sp
import supy.suews_bridge as native_supy

VARIABLES = "QH QE QS QN QF Evap RO Ts AlbBulk z0m zdm UStar Lup Kup".split()
N = 432  # 36 hours, including the right-closed midnight interval
SPLIT = 286  # 23:50 in the rain, with rain still to come
OUT = Path(sys.argv[2]).resolve()
YAML = OUT / "kcl.yml"


def forcing(wet):
    times = pd.date_range("2012-01-01 00:05", freq="5min", periods=N)
    hour = (np.arange(N) + 1) / 12
    sun = np.maximum(0, np.sin(np.pi * (hour % 24 - 8) / 8))
    rain = np.zeros(N)
    if wet:
        rain[278:296] = 0.75
    data = pd.DataFrame(
        dict(U=3.0 + sun, RH=75.0 - 20 * sun, Tair=8.0 + 6 * sun, pres=1013.0,
             rain=rain, kdown=350 * sun, ldown=320.0 + 25 * sun),
        index=times,
    )
    for name in "Wuh fcld kdiff kdir lai qe qf qh qn qs sm snow wdir".split():
        data[name] = -999.0
    return data


def offline(label, df):
    sim = sp.SUEWSSimulation()
    sim.update_config(YAML, auto_load_forcing=False)
    sim.update_forcing(df)
    output = sim.run(start_date=df.index[0], end_date=df.index[-1])
    for key in ("Rain", "Evap", "RO"):
        assert output.units["SUEWS", key] == "mm"
    result = output.df["SUEWS"].xs(1, level="grid")
    np.testing.assert_array_equal(result.index, df.index)
    np.testing.assert_array_equal(result["Rain"], df.rain)
    np.testing.assert_array_equal(result["Ldown"], df.ldown)
    np.testing.assert_array_equal(result["Kdown"], df.kdown)
    rates = output.to_units({("SUEWS", v): "kg m-2 s-1" for v in ("Evap", "RO")})
    for name in ("Evap", "RO"):
        np.testing.assert_allclose(rates.df["SUEWS"][name] * 300, result[name], rtol=0, atol=1e-15)
    # This case has no external water use, extra inflow or soil overflow.
    # RO happens to go entirely to pipes here. Do not assume this in general.
    np.testing.assert_array_equal(result[["Irr", "FlowCh", "AddWater", "ROSoil"]], 0)
    np.testing.assert_allclose(result["RO"], result["ROPipe"], rtol=0, atol=1e-12)
    values = result[VARIABLES].to_numpy()
    assert np.isfinite(values).all()
    np.savetxt(OUT / f"{label}.txt", values, fmt="%.17g")
    state = sim.checkpoint.grid_states[1]
    (OUT / f"{label}.json").write_text(state)
    return values, json.loads(state), result["TotCh"].to_numpy()


def native(label, frames, reverse=False, resume="-", batch=False, workers=1):
    order = range(len(frames))
    lines = []
    for t in range(len(frames[0])):
        for i in (reversed(order) if reverse else order):
            dt = frames[i].index[t]
            stamp = (dt.year, dt.dayofyear, dt.hour, dt.minute)
            row = frames[i].iloc[t, :7]
            lines.append(" ".join(map(str, (i, *stamp, *row))))
    inputs = OUT / f"{label}.in"
    outputs = OUT / f"{label}.out"
    inputs.write_text("\n".join(lines) + "\n")
    with inputs.open() as src, outputs.open("w") as dst:
        subprocess.run(
            ["./drive", YAML, str(len(frames)), label, resume] + (["--batch", str(workers)] if batch else []),
            cwd=OUT, stdin=src, stdout=dst, check=True,
        )
    data = np.loadtxt(outputs, ndmin=2)
    assert data.shape == (len(lines), 1 + len(VARIABLES))
    assert np.isfinite(data).all()
    return [data[data[:, 0] == i, 1:] for i in order]


def snapshot(name, i):
    return json.loads((OUT / f"{name}{i}.json").read_text())["payload"]


def main():
    if not __debug__:
        raise RuntimeError("regression checks require Python assertions")
    root = Path(sys.argv[1]).resolve()
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    if not all(Path(m.__file__).resolve().is_relative_to(root) for m in (sp, native_supy)):
        raise RuntimeError("activate the pinned SUEWS make dev environment")
    print(f"SuPy {sp.__version__}, {N} x 300 s per column, split after row {SPLIT}")
    frames = [forcing(True), forcing(False)]
    reference = [offline(f"supy{i}", df) for i, df in enumerate(frames)]
    paired = native("paired", frames)
    reverse = native("reverse", frames, reverse=True)
    before = native("before", [df.iloc[:SPLIT] for df in frames])
    after = native("after", [df.iloc[SPLIT:] for df in frames], reverse=True, resume="before")
    batch = native("batch", frames, batch=True)
    batch_after = native("batch_after", [df.iloc[SPLIT:] for df in frames],
                         reverse=True, resume="before", batch=True)
    if workers > 1:
        threaded = native("threaded", frames, batch=True, workers=workers)
        resumed = native("threaded_after", [df.iloc[SPLIT:] for df in frames],
                         reverse=True, resume="before", batch=True, workers=workers)
        for i, actual in enumerate(paired):
            np.testing.assert_array_equal(actual, threaded[i])
            np.testing.assert_array_equal(actual[SPLIT:], resumed[i])
            assert snapshot("paired", i) == snapshot("threaded", i) == snapshot("threaded_after", i)
        print(f"PASS {workers} workers, including restart from the scalar run")
    for i, (expected, state, storage_change) in enumerate(reference):
        actual = paired[i]
        solo = native(f"solo{i}", [frames[i]])[0]
        diff = np.max(np.abs(actual - expected), axis=0)
        print(f"column {i}, maximum absolute differences", dict(zip(VARIABLES, diff.tolist())))
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10)
        for other in (solo, reverse[i], np.vstack([before[i], after[i]])):
            np.testing.assert_array_equal(actual, other)
        np.testing.assert_array_equal(actual, batch[i])
        np.testing.assert_array_equal(actual[SPLIT:], batch_after[i])
        assert snapshot("paired", i) == snapshot("batch", i) == snapshot("batch_after", i)
        payload = snapshot("paired", i)
        assert payload == snapshot("reverse", i) == snapshot("after", i) == snapshot(f"solo{i}", 0)
        assert payload["checkpoint"] == state, f"full SuPy checkpoint differs for column {i}"
        assert len(state["state"]["members"]) == 13
        assert payload["last"] == [2012, 2, 12, 0]
        assert snapshot("before", i)["last"] == [2012, 1, 23, 50]
        _, interim, _ = offline(f"interim{i}", frames[i].iloc[:SPLIT])
        assert snapshot("before", i)["checkpoint"] == interim
        assert (np.max(np.abs(actual[:, :5]), axis=0) > 1).all()
        x = pd.DataFrame(actual, columns=VARIABLES, index=frames[i].index)
        residuals = {
            "energy_W_m2": x.QN + x.QF - x.QH - x.QE - x.QS,
            "radiation_W_m2": frames[i].ldown + frames[i].kdown - x.Lup - x.Kup - x.QN,
            "water_mm": frames[i].rain - x.Evap - x.RO - storage_change,
        }
        for name, residual in residuals.items():
            np.testing.assert_allclose(residual, 0, rtol=0, atol=1e-10)
            print(f"column {i}, max |{name} residual|={residual.abs().max():.12g}")
        print(f"column {i}, 13 state members and timer equal, "
              f"Evap={actual[:, 5].sum():.12g} mm, RO={actual[:, 6].sum():.12g} mm")
    wet, dry = paired
    np.testing.assert_array_equal(wet[:278], dry[:278])
    assert wet[278:296, 6].sum() > dry[278:296, 6].sum()
    assert np.max(np.abs(wet[296:, 1] - dry[296:, 1])) > 1
    print("PASS offline SuPy, isolated and reordered columns, rain, drying and process restart")


if __name__ == "__main__":
    main()
