"""Set up an observation-constrained ERF column. No flux observations enter ERF."""
import argparse
import csv
import json
from pathlib import Path
from shutil import copyfile

from surface import DT, FIELDS, NX, NY, PREFIX, STRIDE, filenames


def clear_previous_plots(dest, fmt):
    """Only replace this driver's own stream, so a short rerun cannot inherit a tail."""
    plots = list(dest.glob(f"{PREFIX}*.nc"))
    if not plots:
        return
    previous = dest / "inputs"
    deck = previous.read_text().splitlines() if previous.is_file() else []
    owned = (f"erf.plot2d_file_1 = {PREFIX}" in deck and "erf.suews.yaml = column.yml" in deck
             and "erf.plotfile2d_type_1 = netcdf" in deck)
    if fmt == "log":
        if owned:
            raise ValueError(f"Keep the existing NetCDF run in {dest}. Use a separate WORK for logs")
        return
    expected = set(filenames())
    if not owned or any(p.name not in expected or not p.is_file() or p.is_symlink() for p in plots):
        raise ValueError(f"Unexpected surface files in {dest}. Use a dedicated WORK directory")
    for path in plots:
        path.unlink()


def plot_options(fmt):
    if fmt == "log":
        return "erf.suews.diagnostics = true"
    return f"""erf.suews.diagnostics = false
erf.plot2d_int_1 = {STRIDE}
erf.plot2d_file_1 = {PREFIX}
erf.plotfile2d_type_1 = netcdf
erf.plot2d_vars_1 = {' '.join(FIELDS.values())}"""


def generate(case, dest, rain, fmt="log"):
    meta = json.loads((case / "case.json").read_text())
    z = meta["z_m"]
    nz = 16 if z > 30 else 64
    top = nz * 2 * z
    with (case / "forcing.csv").open() as data:
        rows = list(csv.DictReader(data))
    if len(rows) != 2304 or rows[0]["time_utc"] != "2012-08-15T00:05:00Z":
        raise ValueError("Expected the eight-day, 300 s UK tower case")
    radiation = (case / "radiation.inputs").read_text()
    dest.mkdir(parents=True, exist_ok=True)
    clear_previous_plots(dest, fmt)
    copyfile(case / "config.yml", dest / "column.yml")

    # The half-hour means are targets at interval centres. Hold the endpoint
    # values to the edges. Ideal soundings impose a constant theta gradient
    # above the tower level. Only theta and horizontal winds are nudged by ERF.
    profiles = [(0, rows[0])]
    profiles.extend((900 + i*1800, row) for i, row in enumerate(rows[::6]))
    profiles.append((691200, rows[-1]))
    times, files = [], []
    for time, r in profiles:
        p = float(r["pressure_hpa"])
        t = float(r["tair_k"])
        q = float(r["q_kgkg"])
        mix = 1000*q/(1-q)
        u, v = float(r["u_ms"]), float(r["v_ms"])
        theta = t * (1000/p)**(287/1004.5)
        profile = dest / f"sounding_{time:06d}"
        profile.write_text(
            f"{p} {theta} {mix}\n"
            f"0 {theta} {mix} {u} {v}\n"
            f"{z} {theta} {mix} {u} {v}\n"
            f"{top} {theta+0.003*(top-z)} {0.5*mix} {u} {v}\n"
        )
        times.append(str(time))
        files.append(profile.name)

    if rain == "tower":
        precip = "erf.moisture_model = Kessler_NoRain\n"
        precip += "erf.suews.rain_mm = " + " ".join(row["rain_mm"] for row in rows)
    else:
        precip = "erf.moisture_model = Kessler\nerf.kessler_closed_rain_top = true"

    (dest / "inputs").write_text(f"""# Horizontally homogeneous, prescribed downwelling radiation.
erf.prob_name = SUEWS
erf.init_type = input_sounding
erf.sounding_type = Ideal
erf.input_sounding_file = {' '.join(files)}
erf.input_sounding_time = {' '.join(times)}
erf.nudging_from_input_sounding = true
erf.tau_nudging = 900
start_datetime = "2012-08-15 00:00:00"
max_step = 69120
stop_time = 691200
geometry.prob_extent = 8000 8000 {top}
amr.n_cell = {NX} {NY} {nz}
amr.max_level = 0
geometry.is_periodic = 1 1 0
zlo.type = SlipWall
zhi.type = SlipWall
erf.fixed_dt = {DT}
erf.fixed_mri_dt_ratio = 10
erf.v = 0
amr.v = 0
erf.check_int = -1
erf.plot_int_1 = -1
erf.use_gravity = true
erf.use_coriolis = false
{precip}
erf.buoyancy_type = 1
erf.molec_diff_type = ConstantAlpha
erf.dynamic_viscosity = 5
erf.alpha_T = 5
erf.alpha_C = 5
erf.les_type = None
erf.pbl_type = None
erf.land_surface_model = SUEWS
erf.suews.yaml = column.yml
erf.suews.height = {z}
erf.suews.grid_id = 1
erf.suews.feedback = true
{plot_options(fmt)}
""" + radiation)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--rain", choices=["tower", "erf"], required=True)
    parser.add_argument("--format", choices=["log", "netcdf"], default="log")
    args = parser.parse_args()
    generate(args.case, args.dest, args.rain, args.format)
