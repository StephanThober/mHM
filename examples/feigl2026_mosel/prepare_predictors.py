#!/usr/bin/env python3
"""Derive the Feigl et al. (2026) climate predictors mat and mat_range on the mHM L0 grid.

Definitions follow ``process_mat_map.py`` of GenAI_for_HLSMs (Feigl et al., 2026):

* mat:       multi-year mean of the annual mean of monthly mean air temperature [degC]
* mat_range: multi-year mean of the annual range (max - min) of monthly mean air temperature [degC]

Only complete calendar years of the forcing are used. Each L0 cell receives the value of the
L2 forcing cell containing its centre (the example grids are exactly nested).

Usage::

    python prepare_predictors.py <tavg.nc> <L0 input.nc> <output mat.nc>
"""
import sys

import netCDF4 as nc
import numpy as np

FILL = -9999.0


def monthly_predictors(tavg_path):
    with nc.Dataset(tavg_path) as ds:
        time = ds["time"]
        dates = nc.num2date(time[:], time.units, getattr(time, "calendar", "standard"))
        data = np.ma.filled(ds["tavg"][:].astype("f8"), np.nan)
        xc = ds["xc"][:].astype("f8")
        yc = ds["yc"][:].astype("f8")
    years = np.array([d.year for d in dates])
    months = np.array([d.month for d in dates])
    complete = [y for y in np.unique(years) if np.unique(months[years == y]).size == 12
                and np.sum(years == y) >= 365]
    if not complete:
        raise SystemExit("no complete forcing year available")
    annual_mean, annual_range = [], []
    for year in complete:
        monthly = np.stack([np.mean(data[(years == year) & (months == m)], axis=0) for m in range(1, 13)])
        if np.isnan(monthly).any():
            raise SystemExit(f"missing forcing values in year {year}")
        annual_mean.append(monthly.mean(axis=0))
        annual_range.append(monthly.max(axis=0) - monthly.min(axis=0))
    return np.mean(annual_mean, axis=0), np.mean(annual_range, axis=0), xc, yc, complete


def nested_index(centres, coarse):
    step = coarse[1] - coarse[0]
    idx = np.rint((centres - coarse[0]) / step).astype(int)
    if idx.min() < 0 or idx.max() >= coarse.size:
        raise SystemExit("L0 grid not covered by the forcing grid")
    if np.max(np.abs(centres - coarse[idx])) > 0.5 * abs(step) + 1.0e-6:
        raise SystemExit("L0 cell centre outside its forcing cell")
    return idx


def main(tavg_path, l0_path, out_path):
    mat2, rng2, xc, yc, years = monthly_predictors(tavg_path)
    with nc.Dataset(l0_path) as src, nc.Dataset(out_path, "w", format="NETCDF4") as dst:
        x = src["x"][:]
        y = src["y"][:]
        mask = np.ma.getmaskarray(src["dem"][:])
        ix = nested_index(x, xc)
        iy = nested_index(y, yc)
        dst.setncattr("Conventions", "CF-1.8")
        dst.setncattr("title", "Feigl et al. (2026) climate predictors for mHM transfer_function_set=1")
        dst.setncattr("history", f"prepare_predictors.py from {tavg_path}, complete years {years[0]}-{years[-1]}")
        for name, dim in src.dimensions.items():
            dst.createDimension(name, dim.size)
        for name in ("x", "y", "x_bnds", "y_bnds", "lon", "lat"):
            var = src[name]
            out = dst.createVariable(name, var.dtype, var.dimensions)
            out.setncatts({a: var.getncattr(a) for a in var.ncattrs() if a != "_FillValue"})
            out[:] = var[:]
        for name, field, long_name in (
            ("mat", mat2, "mean annual air temperature"),
            ("mat_range", rng2, "mean annual range of monthly mean air temperature"),
        ):
            values = field[np.ix_(iy, ix)]
            values = np.where(mask, FILL, values)
            out = dst.createVariable(name, "f8", ("y", "x"), fill_value=FILL)
            out.units = "degC"
            out.long_name = long_name
            out[:] = values
            land = values[~mask]
            print(f"{name}: min={land.min():.4f} mean={land.mean():.4f} max={land.max():.4f} degC "
                  f"({land.size} land cells, years {years[0]}-{years[-1]})")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
