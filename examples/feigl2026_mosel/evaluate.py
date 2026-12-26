#!/usr/bin/env python3
"""Evaluate the default and Feigl et al. (2026) runs of the Mosel example at gauge Perl (00398).

Usage::

    python evaluate.py <run root> <domain_01 input directory> [warmup end, default 1991-01-01]

Prints a Markdown report with daily KGE (Gupta et al., 2009), NSE, relative bias, runtimes,
the MPR restart check and level-1 parameter statistics from the MPR restart files.
"""
import datetime as dt
import sys
import warnings
from pathlib import Path

import netCDF4 as nc
import numpy as np

GAUGE_ID = 398
# Cells outside the basin are all-missing; their empty means are excluded by the area weights.
warnings.filterwarnings("ignore", message="Mean of empty slice")
VARIANTS = ("default", "feigl", "feigl_restart")
PARAMS = (
    ("L1_maxInter", "max. Interzeption [mm]"),
    ("L1_soilMoistSat", "Saettigung SMs [mm]"),
    ("L1_soilMoistFC", "Feldkapazitaet FC [mm]"),
    ("L1_wiltingPoint", "Welkepunkt PW [mm]"),
    ("L1_fRoots", "Wurzelanteil fRoots [-]"),
    ("L1_soilMoistExp", "Infiltrationsexponent beta [-]"),
    ("L1_kPerco", "kPerco [d]"),
    ("L1_kSlowFlow", "kSlowFlow [d]"),
    ("L1_kfastFlow", "kFastFlow [d]"),
    ("L1_alpha", "alpha [-]"),
    ("L1_unsatThresh", "unsatThresh [mm]"),
    ("L1_kBaseFlow", "kBaseFlow [d]"),
)


def read_gauge(path):
    lines = Path(path).read_text().splitlines()
    nodata = float(lines[1].split()[1])
    dates, values = [], []
    for line in lines[5:]:
        parts = line.split()
        if len(parts) < 6:
            continue
        dates.append(dt.date(int(parts[0]), int(parts[1]), int(parts[2])))
        values.append(float(parts[5]))
    values = np.array(values)
    values[np.isclose(values, nodata)] = np.nan
    return np.array(dates), values


def gauge_xy(path):
    with open(path) as f:
        header = {}
        for _ in range(6):
            key, value = f.readline().split()
            header[key.lower()] = float(value)
        grid = np.loadtxt(f)
    rows, cols = np.nonzero(grid == GAUGE_ID)
    if rows.size != 1:
        raise SystemExit(f"gauge {GAUGE_ID} found {rows.size} times in {path}")
    size = header["cellsize"]
    x = header["xllcorner"] + (cols[0] + 0.5) * size
    y = header["yllcorner"] + (header["nrows"] - rows[0] - 0.5) * size
    return x, y


def simulated(path, x, y):
    with nc.Dataset(path) as ds:
        xb, yb = ds["x_bnds"][:], ds["y_bnds"][:]
        ix = np.nonzero((x > xb.min(axis=1)) & (x < xb.max(axis=1)))[0]
        iy = np.nonzero((y > yb.min(axis=1)) & (y < yb.max(axis=1)))[0]
        if ix.size != 1 or iy.size != 1:
            raise SystemExit("gauge not inside a unique routing cell")
        time = ds["time"]
        dates = nc.num2date(time[:], time.units, getattr(time, "calendar", "standard"))
        # Daily records are stamped at the interval end (output_time_reference = 2).
        days = np.array([dt.date(d.year, d.month, d.day) - dt.timedelta(days=1) for d in dates])
        q = np.ma.filled(ds["discharge"][:, iy[0], ix[0]].astype("f8"), np.nan)
    return days, q, (int(ix[0]), int(iy[0]))


def metrics(sim, obs):
    ok = np.isfinite(sim) & np.isfinite(obs)
    s, o = sim[ok], obs[ok]
    r = np.corrcoef(s, o)[0, 1]
    alpha = s.std() / o.std()
    beta = s.mean() / o.mean()
    return {
        "n": int(ok.sum()),
        "KGE": 1.0 - np.sqrt((r - 1.0) ** 2 + (alpha - 1.0) ** 2 + (beta - 1.0) ** 2),
        "NSE": 1.0 - np.sum((s - o) ** 2) / np.sum((o - o.mean()) ** 2),
        "logNSE": 1.0 - np.sum((np.log(s) - np.log(o)) ** 2) / np.sum((np.log(o) - np.log(o).mean()) ** 2)
        if np.all(s > 0) and np.all(o > 0) else np.nan,
        "PBIAS": 100.0 * (s.sum() - o.sum()) / o.sum(),
        "r": r,
        "alpha": alpha,
        "beta": beta,
        "mean_sim": s.mean(),
        "mean_obs": o.mean(),
    }


def runtime(path):
    values = [float(v) for v in Path(path).read_text().split()]
    return np.median(values), len(values), values


def restart_stats(path):
    """Return (label suffix, min, mean, max) per variable and, for soil fields, per horizon."""
    out = {}
    with nc.Dataset(path) as ds:
        for name, _ in PARAMS:
            if name not in ds.variables:
                continue
            var = ds[name]
            data = var[:]
            if "L1_SoilHorizons" in var.dimensions:
                axis = var.dimensions.index("L1_SoilHorizons")
                for h in range(data.shape[axis]):
                    part = np.ma.compressed(np.take(data, h, axis=axis))
                    out[(name, h + 1)] = (part.min(), part.mean(), part.max())
            else:
                part = np.ma.compressed(data)
                out[(name, 0)] = (part.min(), part.mean(), part.max())
    return out


def water_balance(path, area, start):
    """Area-weighted basin means: annual sums of fluxes [mm/a] and mean storages [mm]."""
    with nc.Dataset(path) as ds:
        time = ds["time"]
        dates = nc.num2date(time[:], time.units, getattr(time, "calendar", "standard"))
        days = np.array([dt.date(d.year, d.month, d.day) - dt.timedelta(days=1) for d in dates])
        sel = days >= start
        years = sel.sum() / 365.25
        out = {}
        for name in ("PET", "aET", "Q", "QD", "QIf", "QIs", "QB", "recharge"):
            data = np.ma.filled(ds[name][sel].astype("f8"), np.nan)
            out[name] = np.nansum(np.nansum(data, axis=0) * area) / np.nansum(area * np.isfinite(data[0])) / years
        for name in ("interception",):
            data = np.ma.filled(ds[name][sel].astype("f8"), np.nan)
            out[name] = np.nansum(np.nanmean(data, axis=0) * area) / np.nansum(area * np.isfinite(data[0]))
        swc = np.ma.filled(ds["SWC"][sel].astype("f8"), np.nan)
        for h in range(swc.shape[1]):
            layer = swc[:, h]
            out[f"SWC{h + 1}"] = np.nansum(np.nanmean(layer, axis=0) * area) / np.nansum(area * np.isfinite(layer[0]))
    return out


def main(root, input_dir, warmup_end="1991-01-01"):
    root = Path(root)
    start = dt.date.fromisoformat(warmup_end)
    obs_dates, obs = read_gauge(Path(input_dir) / "gauge" / "00398.txt")
    x, y = gauge_xy(Path(input_dir) / "morph" / "idgauges.asc")
    print(f"# Auswertung Mosel/Perl (Pegel 00398), Evaluierung ab {start} (Warmup davor)\n")
    print("| Variante | n | KGE | NSE | logNSE | PBIAS [%] | r | alpha | beta | Q_sim [m3/s] | Q_obs [m3/s] | "
          "Laufzeit Median [s] (n) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    series = {}
    for name in VARIANTS:
        days, q, cell = simulated(root / name / "output" / "mrm_output.nc", x, y)
        series[name] = q
        obs_on_days = np.full(days.size, np.nan)
        lookup = {d: v for d, v in zip(obs_dates, obs)}
        for i, d in enumerate(days):
            obs_on_days[i] = lookup.get(d, np.nan)
        sel = days >= start
        m = metrics(q[sel], obs_on_days[sel])
        rt, nrep, _ = runtime(root / name / "runtime_seconds.txt")
        print(f"| {name} | {m['n']} | {m['KGE']:.3f} | {m['NSE']:.3f} | {m['logNSE']:.3f} | {m['PBIAS']:.1f} | "
              f"{m['r']:.3f} | {m['alpha']:.3f} | {m['beta']:.3f} | {m['mean_sim']:.1f} | {m['mean_obs']:.1f} | "
              f"{rt:.2f} ({nrep}) |")
    print(f"\nRouting-Zelle des Pegels (x, y Index, 0-basiert): {cell}")
    diff = np.nanmax(np.abs(series["feigl"] - series["feigl_restart"]))
    print(f"\nRestart-Check: max |Q_feigl - Q_feigl_restart| = {diff:.3e} m3/s")
    with nc.Dataset(root / "default" / "restart" / "mpr_restart.nc") as ds:
        area = np.ma.filled(ds["area"][:].astype("f8"), np.nan)
    print("\n## Gebietsmittlere Wasserbilanz im Evaluierungszeitraum (flaechengewichtet)\n")
    keys = ("PET", "aET", "Q", "QD", "QIf", "QIs", "QB", "recharge", "interception", "SWC1", "SWC2")
    print("| Variante | " + " | ".join(f"{k} [mm/a]" if k not in ("interception", "SWC1", "SWC2")
                                       else f"{k} [mm, Mittel]" for k in keys) + " |")
    print("|---" * (len(keys) + 1) + "|")
    for name in ("default", "feigl"):
        wb = water_balance(root / name / "output" / "mhm_output.nc", area, start)
        print(f"| {name} | " + " | ".join(f"{wb[k]:.1f}" for k in keys) + " |")
    print("\n## L1-Parameter aus den MPR-Restarts (min / mittel / max, alle Zellen, Horizonte, Perioden)\n")
    print("| Parameter | Standard | Feigl et al. (2026) |")
    print("|---|---|---|")
    stats = {name: restart_stats(root / name / "restart" / "mpr_restart.nc") for name in ("default", "feigl")}
    labels = dict(PARAMS)
    for key in stats["default"]:
        name, horizon = key
        label = labels[name] + (f", Horizont {horizon}" if horizon else "")
        cells = []
        for variant in ("default", "feigl"):
            value = stats[variant].get(key)
            cells.append("n/a" if value is None else f"{value[0]:.4g} / {value[1]:.4g} / {value[2]:.4g}")
        print(f"| {label} (`{name}`) | {cells[0]} | {cells[1]} |")


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
