"""Run the August 1984 model matrix. Each launch has a fresh output directory."""
from pathlib import Path
import argparse
import json
import os
import re
import shutil
import statistics
import subprocess
import time
import sys

import xarray as xr

CASES = {"C": ("zarr", 1, 1), "F": ("zarr", 4, 1), "E": ("zarr", 2, 1),
         "D": ("zarr", 1, 4), "G": ("zarr", 2, 4), "H": ("zarr", 4, 2),
         "A": ("nc", 1, 1), "B": ("nc", 1, 4)}


def stage(root, directory, backend, frequency):
    directory.mkdir()
    (directory / "input").symlink_to(root / "input", target_is_directory=True)
    (directory / "output").mkdir()
    for name in ("parameters.nml", "mhm.nml", "outputs.nml"):
        source = (root / backend / name).read_text()
        if name == "outputs.nml":
            source = re.sub(r"(output_frequency\s*=)\s*-?\d+", rf"\g<1> {frequency}", source)
        (directory / name).write_text(source)


def field_bytes(path):
    if path.suffix == ".nc":
        ds = xr.open_dataset(path, decode_cf=False)
    else:
        ds = xr.open_zarr(path, chunks=None, consolidated=False, decode_cf=False)
    with ds:
        return sum(a.nbytes for a in ds.data_vars.values() if {"time", "x", "y"} <= set(a.dims))


def measure(exe, root, path, config, frequency, launcher):
    backend, ranks, threads = config
    stage(root, path, backend, frequency)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), MHM_IO_TIMING="1")
    timer = ["/usr/bin/time", "-l"] if sys.platform == "darwin" else []
    cmd = [launcher, "-n", str(ranks), *timer, str(exe), str(path)]
    start = time.perf_counter()
    log = path / "model.log"
    with log.open("w") as stream:
        result = subprocess.run(cmd, env=env, stdout=stream, stderr=subprocess.STDOUT)
    wall = time.perf_counter() - start
    if result.returncode:
        raise RuntimeError(f"Model failed, see {log}")
    times = {}
    for line in log.read_text().splitlines():
        if line.startswith("MHM_TIMING "):
            _, rank, *values = line.split()
            times[int(rank)] = list(map(float, values))
    if sorted(times) != list(range(ranks)):
        raise ValueError(f"Missing timing records in {log}")
    read, write, init, total = [max(col) for col in zip(*times.values())]
    inputs = root / "input/meteo"
    logical_read = sum(field_bytes(inputs / f"{name}.nc") for name in ["pre", "temperature"])
    logical_write = field_bytes(path / f"output/mhm_output.{backend}")
    peaks = re.findall(r"(\d+)\s+maximum resident set size", log.read_text())
    memory = {"max_rank_MiB": max(map(int, peaks))/2**20} if len(peaks) == ranks else {}
    return dict(**memory, read_s=read, write_s=write, init_s=init, model_s=total, wall_s=wall,
                logical_read=logical_read, logical_write=logical_write,
                MiB_s=(logical_read + logical_write) / 2**20 / (read + write))


def run(args):
    args.destination.mkdir(parents=True, exist_ok=False)
    report = {}
    for key in args.cases:
        samples = []
        for i in range(args.repeats + 1):
            path = args.destination / f"{key}-{i}"
            metrics = measure(args.exe.resolve(), args.root.resolve(), path.resolve(),
                              CASES[key], args.frequency, args.launcher)
            print(key, i, metrics, flush=True)
            if i:
                samples.append(metrics)
            if i != args.repeats:
                # Only discard outputs from temporary repetitions we created.
                shutil.rmtree(path / "output")
        median = {k: statistics.median(m[k] for m in samples) for k in samples[0]}
        report[key] = dict(config=CASES[key], median=median, measured=samples)
        (args.destination / "results.json").write_text(json.dumps(report, indent=2) + "\n")
    if {"C", "F"} <= report.keys():
        one, four = [report[k]["median"] for k in ("C", "F")]
        assert one["logical_read"] == four["logical_read"] and one["logical_write"] == four["logical_write"]
        print("D4/D1", four["MiB_s"]/one["MiB_s"], "S4", one["model_s"]/four["model_s"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--cases", default="CFEDGHAB")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--frequency", type=int, default=0, help="0 for a full-period aggregate, 1 for hourly output")
    parser.add_argument("--launcher", default="mpiexec")
    args = parser.parse_args()
    if args.repeats < 1 or any(k not in CASES for k in args.cases):
        parser.error("Choose at least one repetition and cases from A through H")
    run(args)
