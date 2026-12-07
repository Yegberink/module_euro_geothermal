"""Shared spatial I/O for heat and power resource calculations."""

import numpy as np
import rioxarray as rxr
import xarray as xr
from affine import Affine


def read_raster(path):
    """Load one raster band without collapsing singleton spatial dimensions."""
    with rxr.open_rasterio(path, masked=True) as source:
        data = source.isel(band=0, drop=True).load().astype("float64")
        transform = source.rio.transform()
    data = data.sortby("x").sortby("y", ascending=False)
    dx, dy = abs(transform.a), -abs(transform.e)
    return data.rio.write_transform(
        Affine(dx, 0, float(data.x[0]) - dx / 2, 0, dy, float(data.y[0]) - dy / 2)
    )


def write_raster(data, path, units):
    """Write a north-up compressed raster with explicit units and NaN nodata."""
    data = data.sortby("y", ascending=False).transpose("y", "x")
    data.attrs["units"] = units
    data.rio.write_nodata(np.nan).rio.to_raster(path, compress="deflate")


def load_fraction(paths, x, y):
    """Load an exact source-grid subset; never interpolate or silently fill gaps."""
    if not paths:
        return xr.DataArray(
            np.ones((len(y), len(x))), dims=("y", "x"), coords={"x": x, "y": y}
        )
    with rxr.open_rasterio(paths[0], masked=True) as raster:
        selected = raster.squeeze("band", drop=True).sel(x=x, y=y).load()
    return selected.drop_vars("spatial_ref", errors="ignore")
