#!/usr/bin/env python3
"""Compare all shared data variables of two mHM/mRM/MPR NetCDF files.

Usage::

    python compare_runs.py <reference.nc> <candidate.nc> [...more pairs]

Prints the maximum absolute difference per variable and exits non-zero if any differs.
"""
import sys

import netCDF4 as nc
import numpy as np


def compare(ref_path, new_path):
    differs = False
    with nc.Dataset(ref_path) as ref, nc.Dataset(new_path) as new:
        for name, var in ref.variables.items():
            if name not in new.variables or var.dtype.kind not in "fiu":
                continue
            a = np.ma.filled(var[:].astype("f8"), np.nan)
            b = np.ma.filled(new[name][:].astype("f8"), np.nan)
            if a.shape != b.shape:
                print(f"{name}: shape {a.shape} != {b.shape}")
                differs = True
                continue
            same_nan = np.array_equal(np.isnan(a), np.isnan(b))
            diff = np.nanmax(np.abs(a - b)) if np.isfinite(a).any() else 0.0
            if diff > 0.0 or not same_nan:
                differs = True
            print(f"{name}: max|diff|={diff:.3e} nan-pattern-equal={same_nan}")
        extra = sorted(set(new.variables) - set(ref.variables))
        if extra:
            print(f"only in candidate: {extra}")
    return differs


if __name__ == "__main__":
    if len(sys.argv) < 3 or len(sys.argv) % 2 == 0:
        raise SystemExit(__doc__)
    bad = False
    for i in range(1, len(sys.argv), 2):
        print(f"== {sys.argv[i]} vs {sys.argv[i + 1]}")
        bad |= compare(sys.argv[i], sys.argv[i + 1])
    sys.exit(1 if bad else 0)
