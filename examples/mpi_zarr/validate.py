"""Compare every output field, fill mask, coordinate and CF attribute in bounded memory."""
from pathlib import Path
import argparse
import json

import numpy as np
import xarray as xr


def compare(reference, result):
    report = {}
    with xr.open_dataset(reference, decode_times=False) as ref, xr.open_zarr(
            result, consolidated=False, decode_times=False, chunks=None) as out:
        if set(ref.variables) != set(out.variables) or ref.sizes != out.sizes:
            raise ValueError(f"Different axes or fields: {set(ref.variables) ^ set(out.variables)}")
        for key in ref.variables:
            a, b = ref[key], out[key]
            if a.dims != b.dims or a.dtype != b.dtype:
                raise ValueError(f"{key}: shape or dtype differs {a.dims} {a.dtype} vs {b.dims} {b.dtype}")
            for name in a.attrs:
                if a.attrs[name] != b.attrs.get(name):
                    raise ValueError(f"{key}: {name} differs: {a.attrs[name]} vs {b.attrs.get(name)}")
            tol = {np.dtype("float32"): 1.e-6, np.dtype("float64"): 1.e-10}.get(a.dtype, 0)
            maximum, identical = 0., True
            for i in range(0, a.sizes.get("time", 1), 24):
                index = {"time": slice(i, i + 24)} if "time" in a.dims else {}
                x, y = a.isel(index).values, b.isel(index).values
                np.testing.assert_array_equal(np.isnan(x), np.isnan(y), err_msg=key)
                valid = ~np.isnan(x)
                if not valid.any() or not np.isfinite(y[valid]).all():
                    raise ValueError(f"{key}: missing or nonfinite output")
                np.testing.assert_allclose(x, y, rtol=tol, atol=tol, equal_nan=True, err_msg=key)
                maximum = max(maximum, float(np.max(np.abs(x[valid] - y[valid]))))
                identical &= x[valid].tobytes() == y[valid].tobytes()
            report[key] = {"max_abs": maximum, "same_valid_bits": identical}
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("result", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.reference, args.result), indent=2))
