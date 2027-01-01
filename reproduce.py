"""Reproduce the CPU studies and compare the archived baselines."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"


def python(path, *args, cwd=ROOT, capture=False):
    return subprocess.run([sys.executable, ROOT / path, *args], cwd=cwd,
                          stdout=subprocess.PIPE if capture else None, check=True).stdout


def rust_controls(tmp):
    for subdir, name, reference in [("bursts", "analysis", "results.txt"),
                                     ("candidates", "gw150914_control", "result.txt")]:
        source = ROOT / subdir
        exe = tmp / name
        subprocess.run(["rustc", source / (name+".rs"), "-o", exe], check=True)
        result = subprocess.check_output([exe])
        if result != (source / reference).read_bytes():
            raise ValueError(f"{name} did not match {reference}")
        (OUT / (name+".txt")).write_bytes(result)


def strain_reference(tmp):
    paths = []
    for d in ("H", "L"):
        path = tmp / f"{d}.bin"
        with h5py.File(ROOT / ".inputs" / f"{d}-{d}1_LOSC_4_V2-1126259446-32.hdf5") as h:
            h["strain/Strain"][:].astype("<f8").tofile(path)
        paths.append(path)
    output = python("strain/pilot.py", *paths, cwd=tmp, capture=True)
    if output != (ROOT / "strain/output.txt").read_bytes():
        raise ValueError(f"Pilot log changed\n{output.decode()}")
    for name in ("score_trace.csv", "window_scores.csv"):
        def values(folder):
            return np.loadtxt(folder / name, delimiter=",", skiprows=1)
        np.testing.assert_allclose(values(tmp), values(ROOT / "strain"), rtol=0, atol=1.1e-6)
    (OUT / "strain_reference.txt").write_bytes(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="retrieve missing LOSC files")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    os.environ.setdefault("JAX_PLATFORMS", "cpu")
    with tempfile.TemporaryDirectory() as work:
        tmp = Path(work)
        os.environ.setdefault("XDG_CACHE_HOME", str(tmp / "cache"))
        os.environ.setdefault("MPLCONFIGDIR", str(tmp / "matplotlib"))
        print("Checking original Rust summaries", flush=True)
        rust_controls(tmp)
        print("Fitting binary controls and checking input hashes", flush=True)
        python("strain/comparator.py", *(["--download"] if args.download else []))
        strain_reference(tmp)
        print("Reproducing the original grids", flush=True)
        output = python("vacuum/experiment.py", cwd=ROOT / "vacuum", capture=True)
        (OUT / "reproduction.txt").write_bytes(output)
        for script in ("vacuum/pulse.py", "vacuum/roots.py", "vacuum/curvature.py",
                       "strain/injections.py", "strain/placements.py", "check.py", "figure.py"):
            print(f"Running {script}", flush=True)
            python(script)


if __name__ == "__main__":
    main()
