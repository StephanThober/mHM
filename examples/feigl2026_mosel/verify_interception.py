#!/usr/bin/env python3
"""Independently recompute the Feigl et al. (2026) maximum canopy interception on level 1.

L1_Max_Canopy_Intercept = -lai / (tan(ln(lai + 19.66)) - 1)  (Feigl et al., 2026, eq. 2),
evaluated per L0 cell from the LAI LUT (bounded to [1e-10, 30] as in MPR) and upscaled with the
arithmetic mean over the L0 land cells of each L1 cell.

Usage::

    python verify_interception.py <domain_01 input directory> <Feigl mpr_restart.nc>
"""
import sys
from pathlib import Path

import netCDF4 as nc
import numpy as np


def read_lut(path):
    lines = Path(path).read_text().splitlines()
    lut = {}
    for line in lines[2:]:
        parts = line.split()
        if len(parts) >= 14:
            lut[int(parts[0])] = np.array([float(v) for v in parts[2:14]])
    return lut


def main(input_dir, restart):
    input_dir = Path(input_dir)
    lut = read_lut(input_dir / "morph" / "LAI_classdefinition.txt")
    with nc.Dataset(input_dir / "morph" / "input.nc") as ds:
        x0, y0 = ds["x"][:], ds["y"][:]
        cls = ds["LAI_class"][:]
    with nc.Dataset(restart) as ds:
        xb, yb = ds["x_bnds"][:], ds["y_bnds"][:]
        model = ds["L1_maxInter"][:]
    land = ~np.ma.getmaskarray(cls)
    ix = np.searchsorted(np.sort(xb[:, 0]), x0, side="right") - 1
    if xb[0, 0] > xb[-1, 0]:
        ix = xb.shape[0] - 1 - ix
    iy = np.array([np.nonzero((y > yb.min(axis=1)) & (y < yb.max(axis=1)))[0][0] for y in y0])
    worst = 0.0
    for month in range(model.shape[0]):
        lai = np.zeros(cls.shape)
        for cid, values in lut.items():
            lai[np.ma.filled(cls, -1) == cid] = values[month]
        lai = np.clip(lai, 1.0e-10, 30.0)
        mi = -lai / (np.tan(np.log(lai + 19.66)) - 1.0)
        total = np.zeros(model.shape[1:])
        count = np.zeros(model.shape[1:])
        yy, xx = np.meshgrid(iy, ix, indexing="ij")
        np.add.at(total, (yy[land], xx[land]), mi[land])
        np.add.at(count, (yy[land], xx[land]), 1.0)
        ref = np.where(count > 0, total / np.maximum(count, 1.0), np.nan)
        got = np.ma.filled(model[month].astype("f8"), np.nan)
        valid = np.isfinite(ref) & np.isfinite(got)
        if not np.array_equal(np.isfinite(ref), np.isfinite(got)):
            raise SystemExit(f"month {month + 1}: cell coverage differs")
        rel = np.max(np.abs(got[valid] - ref[valid]) / np.maximum(np.abs(ref[valid]), 1.0e-12))
        worst = max(worst, rel)
    print(f"L1_maxInter: {valid.sum()} L1 cells x {model.shape[0]} months, max. relative difference {worst:.2e}")
    if worst > 1.0e-10:
        raise SystemExit(1)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
