"""Build equivalent mHM cases on the 500 m Moselle grid, outside the source tree."""
from pathlib import Path
import argparse
import re
import shutil

import numpy as np
from pyproj import Transformer
from scipy.interpolate import RegularGridInterpolator
from scipy.sparse import csr_matrix
import shapely
import xarray as xr

from fetch_august import HOURS

EXAMPLE = Path(__file__).resolve().parents[1] / "domain_01"
TIME_UNITS = "hours since 1984-08-01 00:00:00"


def precipitation_weights(src, grid):
    """Intersection areas on the equal-area grid, normalized per target pixel."""
    lon, lat = np.meshgrid(src.longitude, src.latitude)
    source = shapely.box(lon.ravel() - .05, lat.ravel() - .05,
                         lon.ravel() + .05, lat.ravel() + .05)
    project = Transformer.from_crs(4326, 3035, always_xy=True)
    source = shapely.transform(shapely.segmentize(source, .005), project.transform, interleaved=False)
    x, y = np.meshgrid(grid.x, grid.y)
    target = shapely.box(x.ravel() - 250, y.ravel() - 250, x.ravel() + 250, y.ravel() + 250)
    rows, cols = shapely.STRtree(source).query(target, predicate="intersects")
    area = shapely.area(shapely.intersection(target[rows], source[cols]))
    weights = csr_matrix((area / 250000., (rows, cols)), shape=(len(target), len(source)))
    np.testing.assert_allclose(weights.sum(axis=1), 1., atol=1e-8, rtol=0.)
    return weights


def temperature(src, grid):
    """Interpolate each hour before computing nonlinear daily statistics."""
    interp = RegularGridInterpolator((src.latitude.values, src.longitude.values),
                                     src.t2m.values.transpose(1, 2, 0))
    points = np.column_stack((grid.lat.values.ravel(), grid.lon.values.ravel()))
    stats = {k: [] for k in ("tavg", "tmin", "tmax")}
    for part in np.array_split(points, 32):
        values = interp(part).reshape(len(part), 31, 24) - 273.15
        for key, op in (("tavg", np.mean), ("tmin", np.min), ("tmax", np.max)):
            stats[key].append(op(values, axis=2))
    return {k: np.concatenate(v).T.reshape(31, *grid.dem.shape).astype("float32")
            for k, v in stats.items()}


def dataset(grid, data, step):
    n = len(next(iter(data.values())))
    end = np.arange(1, n + 1, dtype="int32") * step
    result = xr.Dataset(coords={"x": grid.x.values, "y": grid.y.values, "time": end})
    for key in ("x", "y"):
        result[key].attrs.update(axis=key.upper(), units="m", standard_name=f"projection_{key}_coordinate")
    result.time.attrs.update(units=TIME_UNITS, bounds="time_bnds", axis="T", standard_name="time")
    result["time_bnds"] = (("time", "bnds"), np.column_stack([end-step, end]))
    mask = np.isfinite(grid.dem.values)
    result["mask"] = (("y", "x"), mask.astype("int32"))
    for name, field in data.items():
        field[:, ~mask] = -9999.
        result[name] = (("time", "y", "x"), field, {"units": "mm" if name == "pre" else "degC"})
    return result


def write_pair(ds, name, directory, tile, block):
    """The xarray Zarr order is (time,y,x), reversed at the Fortran boundary."""
    mask = ds["mask"].values
    counts = np.add.reduceat(mask, np.arange(0, len(mask), tile), axis=0)
    counts = np.add.reduceat(counts, np.arange(0, mask.shape[1], tile), axis=1)
    ds["tile_cells"] = (("tile_y", "tile_x"), counts.astype("int32"))
    nc, store = directory / (name + ".nc"), directory / (name + ".zarr")
    enc, nc_enc = {}, {}
    for key, var in ds.variables.items():
        opts = {"_FillValue": -9999. if var.ndim == 3 else None}
        nc_enc[key] = opts.copy()
        if var.ndim == 3:
            opts["chunks"] = (block, tile, tile)
        if key == "mask":
            opts["chunks"] = (tile, tile)
        enc[key] = dict(opts, compressors=None)
    ds.to_netcdf(nc, encoding=nc_enc)
    ds.to_zarr(store, mode="w-", zarr_format=3, encoding=enc, consolidated=False)
    with xr.open_dataset(nc, decode_cf=False) as reference, xr.open_zarr(
            store, consolidated=False, chunks=None, decode_cf=False) as actual:
        for key in reference.variables:
            for i in range(0, reference[key].sizes.get("time", 1), block):
                index = {"time": slice(i, i + block)} if "time" in reference[key].dims else {}
                np.testing.assert_array_equal(reference[key].isel(index).values, actual[key].isel(index).values)


def configure(directory, backend, hydro=500):
    case = directory / backend
    (case / "output").mkdir(parents=True)
    (case / "input").symlink_to("../input", target_is_directory=True)
    nml = (EXAMPLE / "mhm.nml").read_text()
    replacements = {"pet": "1", "routing": "0", "hydro": f"{hydro}.0",
                    "sim_start": '"1984-08-01 00:00"', "eval_start": '"1984-08-01 00:00"',
                    "sim_end": '"1984-08-31 23:00"', "pre_path": f'"input/meteo/pre.{backend}"',
                    "temp_path": f'"input/meteo/temperature.{backend}"',
                    "pet_path": None, "fdir_path": None, "meteo_mask_path": None}
    for key, value in replacements.items():
        nml, n = re.subn(rf"(?m)^  {key}\s*=.*$", f"  {key} = {value}" if value else "", nml)
        assert n == 1, key
    nml = nml.replace("&config_input", f'''&config_input
  chunking = -1
  tmin_path = "input/meteo/temperature.{backend}"
  tmax_path = "input/meteo/temperature.{backend}"''')
    nml = nml.replace("output/mhm_output.nc", f"output/mhm_output.{backend}")
    (case / "mhm.nml").write_text(nml)
    parameters = (EXAMPLE / "parameters.nml").read_text()
    parameters = re.sub(r"(?ms)^&pet_m1.*?^/", """&pet_1
  correction_factor_min = 0.93, .true.
  correction_factor_delta = 0.19, .true.
  aspect_threshold = 171.0, .true.
  hargreaves_samani_coefficient = 0.0023, .true.
/""", parameters)
    (case / "parameters.nml").write_text(parameters)
    outputs = (EXAMPLE / "outputs.nml").read_text().replace("&output_mhm", """&output_mhm
  out_swc = .true.
  out_sm = .true.
  out_pet = .true.
  out_aet_all = .true.
  out_interception = .true.
  out_snowpack = .true.""")
    outputs = outputs.replace("= -1", "= 0").replace("output_deflate_level    = 6", "output_deflate_level    = 0")
    (case / "outputs.nml").write_text(outputs)


def prepare(source, directory, tile, hydro=500):
    if tile % (hydro // 500):
        raise ValueError("The tile must contain whole hydrological cells")
    directory.mkdir(parents=True, exist_ok=False)
    meteo = directory / "input/meteo"
    meteo.mkdir(parents=True)
    shutil.copytree(EXAMPLE / "input/morph", directory / "input/morph")
    with xr.open_dataset(source) as src, xr.open_dataset(EXAMPLE / "input/morph/input.nc") as grid:
        np.testing.assert_array_equal(src.time.values, HOURS)
        if src.tp.units != "m" or src.t2m.units != "K" or grid.dem.count() != 46545:
            raise ValueError("Unexpected forcing units or domain")
        if not np.isfinite(src.tp).all() or not np.isfinite(src.t2m).all() or src.tp.min() < -1e-7:
            raise ValueError("Missing or invalid source data")
        # ARCO precipitation is already deaccumulated and end-stamped. Exclude
        # 00 UTC on day one. Clip only sub-precision negative packing noise.
        weights = precipitation_weights(src, grid)
        raw = np.maximum(0., src.tp.values[1:]) * 1000.
        pre = (weights @ raw.reshape(743, -1).T).T.astype("float32").reshape(743, *grid.dem.shape)
        write_pair(dataset(grid, {"pre": pre}, 1), "pre", meteo, tile, 24)
        write_pair(dataset(grid, temperature(src, grid), 24), "temperature", meteo, tile, 1)
    for backend in ("nc", "zarr"):
        configure(directory, backend, hydro)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--tile", type=int, choices=[32, 48, 64, 128])
    parser.add_argument("--hydro", type=int, default=500, choices=[500, 24000], help="L1 cell width in metres")
    args = parser.parse_args()
    tile = args.tile or (48 if args.hydro == 24000 else 32)
    prepare(args.source, args.directory, tile, args.hydro)
