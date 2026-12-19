"""Prepare an ERF run directory without invoking the model or altering its sources."""
import argparse
import os
from datetime import timedelta
from pathlib import Path

from london import START, VARIANTS


def prepare(work, run, variant, feedback, minutes, checkpoint, plot_minutes, radiation):
    if minutes < 5 or minutes > 8 * 1440 or minutes % 5:
        raise ValueError("Use 5 to 11520 minutes on five-minute boundaries")
    if plot_minutes <= 0 or plot_minutes % 5 or minutes % plot_minutes:
        raise ValueError("Choose a whole number of 5 min intervals dividing the run")
    work = work.resolve()
    if checkpoint != -1 and not 0 < checkpoint <= minutes * 6:
        raise ValueError("Checkpoint is a positive step number or -1")
    site = work / "setups" / variant
    if not (site / "sites.nc").is_file():
        raise FileNotFoundError(site / "sites.nc")

    def relative(path):
        name = os.path.relpath(path, run.resolve())
        if any(ch in name for ch in '\"\n#'):
            raise ValueError(f"Unsupported path in ERF input {name!r}")
        return name

    # Retain a bracketing record even when stopping exactly on a boundary.
    paths = []
    for hours in range(0, minutes // 360 * 6 + 7, 6):
        when = START + timedelta(hours=hours)
        path = work / "met" / f"met_em.d01.{when:%Y-%m-%d_%H_%M_%S}.nc"
        if not path.is_file():
            raise FileNotFoundError(path)
        paths.append(f'"{relative(path)}"')
    if radiation == "tower":
        incoming = (work / "tower/cases/UK-KCL/radiation.inputs").read_text()
    else:
        coeff = work / "coeff"
        if not coeff.is_dir():
            raise FileNotFoundError(coeff)
        incoming = f"""erf.radiation_model = RRTMGP
erf.rad_freq_in_steps = 30
erf.rad_nvar = 64
erf.rad_do_subcol_sampling = false
erf.o3vmr = 3e-8
erf.rad_t_sfc = 289.42
erf.suews.initial_albedo = 0.15
erf.rrtmgp_file_path = "{relative(coeff)}"
"""
    text = Path(__file__).with_name("inputs.london").read_text()
    for key, value in {"INPUTS": " ".join(paths), "SITE": relative(site), "FEEDBACK": feedback,
                           "STEPS": minutes * 6, "SECONDS": minutes * 60, "CHECK": checkpoint,
                           "PLOT": plot_minutes * 6}.items():
        text = text.replace(f"@{key}@", str(value))
    run.mkdir(parents=True)
    (run / "inputs").write_text(text + "\n" + incoming)
    print(f"Prepared {run}/inputs for {minutes} minutes, {variant}, feedback {feedback}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("run", type=Path)
    parser.add_argument("--variant", choices=VARIANTS, default="mapped")
    parser.add_argument("--feedback", choices=("true", "false"), default="true")
    parser.add_argument("--radiation", choices=("tower", "rrtmgp"), default="tower")
    parser.add_argument("--minutes", type=int, default=30)
    parser.add_argument("--checkpoint", type=int, default=-1, help="checkpoint interval in steps")
    parser.add_argument("--plot-minutes", type=int, default=30)
    prepare(**vars(parser.parse_args()))
