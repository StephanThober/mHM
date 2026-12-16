"""Select the Moselle forcing subset from ECMWF ARCO, entirely in August 1984."""
from pathlib import Path
import argparse
import os

import numpy as np
import requests
import xarray as xr
import zarr

CATALOG = "https://arco-stac.datastores.ecmwf.int/reanalysis_era5_land/product.stac.json"
BASE = "https://arco.datastores.ecmwf.int/cadl-arco-geo-{}/arco/reanalysis_era5_land/{}/geoChunked.zarr"
STORES = {"t2m": BASE.format("007", "sfc-2m-temperature"),
          "tp": BASE.format("009", "sfc-pressure-precipitation")}
HOURS = np.arange("1984-08-01T00", "1984-09-01T00", dtype="datetime64[h]")


def credentials():
    """Never include the CDS token in URLs, logs or output data."""
    if os.getenv("CDSAPI_KEY"):
        return os.environ["CDSAPI_KEY"]
    for line in (Path.home() / ".cdsapirc").read_text().splitlines():
        if line.startswith("key:"):
            return line.partition(":")[2].strip()
    raise ValueError("Missing CDS key")


def fetch(destination):
    catalog = requests.get(CATALOG, timeout=30)
    if catalog.ok and "json" in catalog.headers.get("Content-Type", ""):
        print("ARCO collection", catalog.json().get("id"))
    else:
        print("STAC unavailable, checking the two ECMWF stores directly", catalog.status_code)
    headers = {"Authorization": "Bearer " + credentials()}
    fields = []
    # Remote v2 objects span multiple years. Slice lazily before loading or
    # persisting data. Only the 744 requested timestamps leave this function.
    with zarr.config.set({"async.concurrency": 4}):
        for name, url in STORES.items():
            ds = xr.open_zarr(url, storage_options={"headers": headers}, consolidated=True,
                              zarr_format=2, chunks=None)
            try:
                def window(axis, low, high):
                    return slice(low, high) if axis[0] < axis[-1] else slice(high, low)
                field = ds[name].sel(time=slice(HOURS[0], HOURS[-1]),
                                     latitude=window(ds.latitude, 47.4, 49.9),
                                     longitude=window(ds.longitude, 4.9, 7.6))
                np.testing.assert_array_equal(field.time.values, HOURS)
                if min(field.sizes.values()) < 2:
                    raise ValueError("Empty spatial selection")
                print(name, field.shape, field.attrs.get("units"), flush=True)
                fields.append(field.load())
            finally:
                ds.close()
    xr.merge(fields, join="exact").to_netcdf(destination, mode="w")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    if args.destination.exists():
        parser.error("Choose a new output file")
    fetch(args.destination)
