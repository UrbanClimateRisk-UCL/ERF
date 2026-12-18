"""Restart the 64-column test on one rank after a two-rank checkpoint."""
import argparse
import os
from pathlib import Path
import shlex
import subprocess

from check import check, digest, HERE


def check_ranks(exe, site, root):
    root.mkdir(parents=True, exist_ok=False)
    launcher = shlex.split(os.environ.get("MPIEXEC", "mpiexec"))
    args = [str(exe.resolve()), str(HERE / "inputs"), "amr.n_cell=16 4 8",
            "geometry.prob_extent=16000 4000 640", "amr.max_grid_size=8", "amr.blocking_factor=4"]
    for name in ("two", "one", "resumed"):
        dest = root / name
        dest.mkdir()
        (dest / "sounding").symlink_to(HERE / "sounding")
        (dest / "kcl.yml").symlink_to(site.resolve())
        command = [*launcher, "-n", "2", *args] if name == "two" else list(args)
        if name == "resumed":
            command += ["erf.restart=../two/chk00225"]
        with (dest / "run.log").open("w") as stream:
            subprocess.run(command, cwd=dest, stdout=stream, stderr=subprocess.STDOUT,
                           check=True, timeout=300)
        for i in range(16):
            for j in range(4):
                path = Path(f"chk00450/suews_restart/{i}_{j}.json")
                check(digest(dest / path) == digest(root / "two" / path), f"{name} {path}")
    # Compare single-rank logs only. MPI stdout can interleave.
    def rows(name):
        lines = (root / name / "run.log").read_text().splitlines()
        return sorted(s for s in lines if s.startswith(("SUEWS_EXCHANGE 2 ", "SUEWS_EXCHANGE 3 ")))
    expected = rows("one")
    check(len(expected) == 128 and rows("resumed") == expected, "different resumed exchanges")
    print("64 final states and 128 resumed exchanges match across the rank change")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ["exe", "site", "root"]:
        parser.add_argument(arg, type=Path)
    ns = parser.parse_args()
    check_ranks(ns.exe, ns.site, ns.root)
