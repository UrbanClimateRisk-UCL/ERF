"""Exercise mapped SUEWS sites in an MPI + NetCDF build with make check-map."""
import argparse
from copy import deepcopy
import json
import os
from pathlib import Path
import shlex
import subprocess

from netCDF4 import Dataset
import numpy as np
import yaml

from check import HERE, NAMES, PIN, check, digest


# Two boxes, non-square and asymmetric in both axes. Both sites recur on
# either side of the box boundary, with different neighbours.
IDS = np.ones((4, 16), dtype=np.int32)
IDS[0, 2:5] = 17
IDS[1, 7:10] = 17
IDS[2, 1::4] = 17
IDS[3, 15] = 17
FIELDS = ("suews_grid_id suews_exchange_time suews_z0m suews_ustar suews_qh suews_qe "
          "suews_evap_mm suews_heat_added suews_water_added").split()


def write_sites(root, kcl):
    config = yaml.safe_load(kcl.read_text())
    first, = config["sites"]
    props = first["properties"]
    check(first["name"] == "KCL" and first["gridiv"] == 1 and props["z"]["value"] == 40
          and props["timezone"]["value"] == 0 and props["z0m_in"]["value"] == 1.9,
          "expected the resolved KCL example from make example")
    # Synthetic second site. Move five percentage points of paving to grass
    # and use fixed roughness as an independent marker of native site choice.
    second = deepcopy(first)
    second.update(name="KCL_variant", gridiv=17)
    other = second["properties"]
    other["z0m_in"]["value"] = 2.1
    land = other["land_cover"]
    land["paved"]["sfr"]["value"] -= 0.05
    land["grass"]["sfr"]["value"] += 0.05
    for name, sites in [("shared", [second, first]), ("site_1", [first]), ("site_17", [second])]:
        (root / f"{name}.yml").write_text(yaml.safe_dump(dict(config, sites=sites), sort_keys=False))


def write_map(path, data=IDS, dims=("y", "x"), dtype="i4", fill=None, missing=None):
    with Dataset(path, "w") as ds:
        for name, size in zip(dims, data.shape):
            ds.createDimension(name, size)
        ds.createVariable("latitude", "f8", dims)[:] = 51.5
        if dtype is not None:
            var = ds.createVariable("suews_grid_id", dtype, dims, fill_value=fill)
            if missing is not None:
                var.missing_value = np.array(missing, dtype=dtype)
            var[:] = data


def surface(directory, step, ids=IDS):
    path = directory / f"surface{step:05d}_d01.nc"
    with Dataset(path) as ds:
        check(ds.current_time == 2 * step and ds.number_variables == len(FIELDS), str(path))
        fields = {}
        for name in FIELDS:
            var = ds[name]
            check(var.dimensions == ("nz", "ny", "nx") and var.shape == (1, *IDS.shape),
                  f"{path} {name}")
            var.set_auto_mask(False)
            fields[name] = var[0]
            if step < 150:
                np.testing.assert_array_equal(fields[name], -999.)
            else:
                check(np.isfinite(fields[name]).all() and (fields[name] != -999).all(),
                      f"{path} {name}")
    if step >= 150:
        np.testing.assert_array_equal(fields["suews_exchange_time"], 300 * (step // 150))
        np.testing.assert_array_equal(fields["suews_grid_id"], ids)
        np.testing.assert_array_equal(fields["suews_z0m"], np.where(ids == 1, 1.9, 2.1))
    return fields


def native_states(directory, pattern=False):
    paths = {n: directory.parent / (f"site_{n}.yml" if pattern else "shared.yml") for n in (1, 17)}
    hashes = {n: digest(path) for n, path in paths.items()}
    states = {}
    for j, i in np.ndindex(IDS.shape):
        path = directory / "chk00450/suews_restart" / f"{i}_{j}.json"
        p = json.loads(path.read_text())["payload"]
        check(p["suews"] == PIN and p["grid_id"] == IDS[j, i] and
              p["yaml_sha256"] == hashes[IDS[j, i]] and p["last"] == [2012, 1, 12, 0]
              and p["checkpoint"], f"wrong native state in {path}")
        states[i, j] = p["checkpoint"]
    return states


def check_trace(directory, plots):
    sites, rows = {}, set()
    for line in (directory / "run.log").read_text().splitlines():
        if line.startswith("SUEWS_SITE "):
            i, j, grid = map(int, line.split()[1:])
            check((i, j) not in sites, line)
            sites[i, j] = grid
        elif line.startswith("SUEWS_EXCHANGE "):
            values = list(map(float, line.split()[1:]))
            check(len(values) == len(NAMES) and np.isfinite(values).all(), line)
            row = dict(zip(NAMES, values))
            step, i, j = (int(row[k]) for k in ("step", "i", "j"))
            check((step, i, j) not in rows and row["qh"] == plots[step]["suews_qh"][j, i], line)
            rows.add((step, i, j))
    check(sites == {(i, j): IDS[j, i] for j, i in np.ndindex(IDS.shape)}, "site trace mismatch")
    check(rows == {(step, i, j) for step in (150, 300, 450) for i, j in sites}, "exchange trace")


def verify(exe, kcl, root, workers=1):
    check(workers > 0, "workers must be positive")
    check(exe.is_file() and kcl.is_file(), "supply EXE and KCL files")
    root.mkdir(parents=True, exist_ok=False)
    link = subprocess.check_output(["ldd", exe.resolve()], text=True)
    (root / "ldd.log").write_text(link)
    check("liberf_suews.so" in link and "not found" not in link, "missing shared library")
    write_sites(root, kcl)
    write_map(root / "map.nc")
    deck = (HERE / "inputs").read_text().splitlines()
    omitted = ("erf.suews.grid_id", "erf.suews.yaml")
    (root / "inputs").write_text("".join(line + "\n" for line in deck if not line.startswith(omitted)))
    launcher = shlex.split(os.environ.get("MPIEXEC", "mpiexec"))

    def run(name, *opts, grid="map", sites="shared.yml", ranks=1, error=None):
        dest = root / name
        dest.mkdir()
        (dest / "sounding").symlink_to(HERE / "sounding")
        cmd = [*launcher, "-n", str(ranks)] if ranks > 1 else []
        cmd += [str(exe.resolve()), "../inputs", "amr.n_cell=16 4 8",
                "geometry.prob_extent=16000 4000 640", "amr.max_grid_size=8",
                "amr.blocking_factor=4", f'erf.suews.yaml="../{sites}"',
                "erf.plot2d_int_1=75", "erf.plot2d_file_1=surface",
                "erf.plotfile2d_type_1=netcdf", "erf.plot2d_vars_1=" + " ".join(FIELDS), *opts]
        if grid is not None:
            cmd.append(f"erf.suews.grid_file=../{grid}.nc")
        log = dest / "run.log"
        with log.open("w") as stream:
            result = subprocess.run(cmd, cwd=dest, stdout=stream, stderr=subprocess.STDOUT, timeout=300)
        text = log.read_text()
        if error:
            check(result.returncode != 0 and error in text, f"expected {error}, see {log}")
        else:
            check(result.returncode == 0 and "finalized" in text, f"run failed, see {log}")
        return dest

    one = run("one")
    plots = {step: surface(one, step) for step in range(0, 451, 75)}
    check_trace(one, plots)
    states = native_states(one)
    check(np.ptp(plots[150]["suews_qh"]) > 1.e-8, "no initial site contrast")
    # At the first exchange all cells have the same forcing, before any
    # surface feedback. Each site must reproduce its uniform run exactly.
    for grid in (1, 17):
        uniform = run(f"uniform{grid}", f"erf.suews.grid_id={grid}", "max_step=150", grid=None)
        reference = surface(uniform, 150, np.full_like(IDS, grid))
        for field in FIELDS:
            np.testing.assert_array_equal(plots[150][field][IDS == grid], reference[field][IDS == grid],
                                          err_msg=f"grid {grid} {field}")
    check(any(states[i, j] != states[0, 0] for i, j in states if IDS[j, i] == 1),
          "repeated grid 1 has no distinct native trajectories after feedback")
    for step in (300, 450):
        old, new = plots[step - 150], plots[step]
        np.testing.assert_allclose(new["suews_heat_added"], old["suews_qh"] * 300, atol=1e-5, rtol=0)
        np.testing.assert_allclose(new["suews_water_added"], old["suews_evap_mm"], atol=1e-11, rtol=0)

    two = run("two", "erf.suews.diagnostics=false", ranks=2)
    check("SUEWS_SITE " not in (two / "run.log").read_text(), "unexpected site trace")
    resumed = run("resumed", "erf.restart=../two/chk00225")
    pattern = run("pattern", sites="site_{grid_id}.yml")
    cases = [two, resumed, pattern]
    if workers > 1:
        threaded = run("threaded", f"erf.suews.workers={workers}")
        check(f"workers per rank = {workers}" in (threaded / "run.log").read_text(),
              "missing SUEWS worker setting")
        cases.extend([threaded, run("threaded_resumed", "erf.restart=../threaded/chk00225")])
    for dest in cases:
        for step, expected in plots.items():
            if dest.name in ("resumed", "threaded_resumed") and step < 225:
                continue
            actual = surface(dest, step)
            for field in FIELDS:
                np.testing.assert_array_equal(actual[field], expected[field],
                                              err_msg=f"{dest.name} {step} {field}")
        check(native_states(dest, dest == pattern) == states, f"changed native states in {dest}")
    print("Mapped sites, independent states, fluxes and two-to-one-rank restart agree")

    # Same YAML bytes and ID counts. Only the coordinate assignment changes.
    swapped = IDS.copy()
    swapped[0, 0], swapped[3, 15] = swapped[3, 15], swapped[0, 0]
    write_map(root / "swapped.nc", swapped)
    for step in (0, 225):
        run(f"swap{step}", f"erf.restart=../two/chk{step:05d}", grid="swapped",
            error="grid or YAML mismatch")
    (root / "changed.yml").write_bytes((root / "shared.yml").read_bytes() + b"\n")
    run("changed", "erf.restart=../one/chk00000", sites="changed.yml", error="grid or YAML mismatch")

    run("no_workers", "erf.suews.workers=0", error="erf.suews.workers must be positive")
    run("both", "erf.suews.grid_id=1", error="set exactly one")
    run("neither", grid=None, error="set exactly one")
    run("tokens", sites="site_{grid_id}_{grid_id}.yml", error="single {grid_id}")
    for name, options, message in [
        ("absent", dict(dtype=None), "suews_grid_id variable is missing"),
        ("transposed", dict(dims=("x", "y")), "dimensions (y,x)"),
        ("rank", dict(data=IDS[None], dims=("time", "y", "x")), "dimensions (y,x)"),
        ("size", dict(data=IDS[:, :-1]), "global (y,x) shape"),
        ("float", dict(dtype="f8"), "integer variable"),
        ("fill", dict(fill=17), "invalid or missing ID 17"),
        ("missing", dict(missing=[19, 17]), "invalid or missing ID 17"),
        ("default_fill", dict(dtype="u1", data=np.where(IDS == 17, 255, 1)), "invalid or missing ID 255"),
        ("zero", dict(data=np.where(IDS == 17, 0, 1)), "invalid or missing ID 0"),
        ("range", dict(dtype="i8", data=np.where(IDS == 17, 2**32 + 1, 1)), "cannot read as int"),
        ("unknown", dict(data=np.where(IDS == 17, 99, 1)), "no site with gridiv 99"),
    ]:
        write_map(root / f"{name}.nc", **options)
        run(name, grid=name, error=message)
    print("Rejected remapping before and after exchange, changed YAML and invalid grid inputs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("exe", "kcl", "root"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    verify(args.exe, args.kcl, args.root, args.workers)
