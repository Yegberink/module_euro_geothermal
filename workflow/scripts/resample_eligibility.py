"""Convert supplied available areas to fractions and resample once."""

import json
import logging
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import rasterio
import xarray as xr
from _schemas import validate_area_potential, validate_fractions, validate_source_grid
from affine import Affine
from rasterio.transform import array_bounds
from rasterio.warp import Resampling, reproject, transform_bounds
from rasterio.windows import Window, from_bounds


def source_grid(nc, power=(), heat=()):
    """Return the union of complete model cells, retaining exact source centres."""
    with xr.open_dataset(nc) as source:
        validate_source_grid(source)
        x, y = source.x.values, source.y.values
        crs = source.attrs["crs"]
    dx, dy = float(x[1] - x[0]), float(y[1] - y[0])
    windows = []
    if power:
        with xr.open_dataset(power[0]) as cropped:
            ix = np.flatnonzero(np.isin(x, cropped.x.values))
            iy = np.flatnonzero(np.isin(y, cropped.y.values))
            windows.append((ix.min(), ix.max() + 1, iy.min(), iy.max() + 1))
    if heat:
        window = json.loads(Path(heat[0]).read_text())
        windows.append((*window["x"], *window["y"]))
    if not windows:
        raise ValueError("No model extent was supplied for eligibility.")
    xmin, xmax = min(w[0] for w in windows), max(w[1] for w in windows)
    ymin, ymax = min(w[2] for w in windows), max(w[3] for w in windows)
    # GeoTIFFs are north-up; consumers select coordinates in their original order.
    x, y = np.sort(x[xmin:xmax]), np.sort(y[ymin:ymax])[::-1]
    transform = Affine(abs(dx), 0, x[0] - abs(dx) / 2, 0, -abs(dy), y[0] + abs(dy) / 2)
    return {"x": x, "y": y, "crs": crs, "transform": transform}


def pixel_areas(transform, rows):
    """WGS84 pixel areas in m², matching the area-potential module's ellipsoid."""
    a, b = 6378137, 6356752.3142
    eccentricity = np.sqrt(1 - (b / a) ** 2)

    def zone(latitude):
        sine = np.sin(np.radians(latitude))
        minus, plus = 1 - eccentricity * sine, 1 + eccentricity * sine
        return (
            np.pi
            * b**2
            * (np.log(plus / minus) / (2 * eccentricity) + sine / (plus * minus))
        )

    north = transform.f + np.asarray(rows) * transform.e
    south = north + transform.e
    return transform.a / 360 * (zone(north) - zone(south))


def resample(area_path, grid, output_path):
    """Normalize in bounded strips, then average directly onto model cells."""
    with rasterio.open(area_path) as source, TemporaryDirectory() as temporary:
        validate_area_potential(source)
        transform = source.transform
        bounds = transform_bounds(
            grid["crs"],
            source.crs,
            *array_bounds(len(grid["y"]), len(grid["x"]), grid["transform"]),
            densify_pts=101,
        )
        extent = from_bounds(*bounds, transform=transform)
        col, row = np.floor([extent.col_off, extent.row_off]).astype(int) - 1
        end_col = int(np.ceil(extent.col_off + extent.width)) + 1
        end_row = int(np.ceil(extent.row_off + extent.height)) + 1
        width, total_rows = end_col - col, end_row - row
        normalized_path = Path(temporary) / "fractions.tif"
        profile = dict(
            driver="GTiff",
            width=width,
            height=total_rows,
            count=1,
            dtype="float32",
            crs=source.crs,
            transform=source.window_transform(Window(col, row, width, total_rows)),
            tiled=True,
            compress="deflate",
            BIGTIFF="IF_SAFER",
        )
        with rasterio.open(normalized_path, "w", **profile) as normalized:
            for start in range(0, total_rows, 256):
                height = min(256, total_rows - start)
                window = Window(col, row + start, width, height)
                areas = source.read(
                    1, window=window, masked=True, boundless=True
                ).filled(0)
                fractions = (
                    areas
                    / pixel_areas(
                        transform, np.arange(row + start, row + start + height)
                    )[:, None]
                )
                # Permit float32 roundoff in upstream pixel-area calculations.
                validate_fractions(fractions)
                normalized.write(
                    np.clip(fractions, 0, 1).astype("float32"),
                    1,
                    window=Window(0, start, width, height),
                )

        fraction = np.zeros((len(grid["y"]), len(grid["x"])), dtype="float32")
        with rasterio.open(normalized_path) as normalized:
            reproject(
                source=rasterio.band(normalized, 1),
                destination=fraction,
                dst_transform=grid["transform"],
                dst_crs=grid["crs"],
                dst_nodata=0,
                resampling=Resampling.average,
            )

    with rasterio.open(
        output_path,
        "w",
        driver="GTiff",
        width=len(grid["x"]),
        height=len(grid["y"]),
        count=1,
        dtype="float32",
        crs=grid["crs"],
        transform=grid["transform"],
        nodata=np.nan,
        compress="deflate",
    ) as output:
        output.write(fraction, 1)
        output.update_tags(
            units="1",
            description="Available area fraction [0,1]",
            source=str(area_path),
            resampling="average",
            missing_source_area="unavailable",
        )
    logging.info("Resampled %s onto %s model cells", area_path, fraction.size)
    return fraction


if __name__ == "__main__":
    logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, force=True)
    grid = source_grid(snakemake.input.nc, snakemake.input.power, snakemake.input.heat)
    resample(snakemake.input.area_potential, grid, snakemake.output.fraction)
