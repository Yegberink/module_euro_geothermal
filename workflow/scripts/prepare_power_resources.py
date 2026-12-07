"""Select least-cost power depths and produce raster and regional resources."""

import sys

import _plots
import numpy as np
import rioxarray  # noqa: F401  Register the xarray ``rio`` accessor.
import xarray as xr
from _aggregation import aggregate_power
from _spatial import write_raster


def _ensure_raster_metadata(
    da: xr.DataArray, *, x_name: str = "x", y_name: str = "y", crs: str | None = None
) -> xr.DataArray:
    if da.sizes.get("y", 1) == 0 or da.sizes.get("x", 1) == 0:
        da = xr.DataArray(
            np.full((1, 1), np.nan, dtype=np.float32),
            coords={"y": [0.0], "x": [0.0]},
            dims=("y", "x"),
            attrs=dict(da.attrs),
        )
    if da.dims != (y_name, x_name):
        da = da.transpose(y_name, x_name)
    da = da.rio.set_spatial_dims(x_dim=x_name, y_dim=y_name, inplace=False)
    crs_guess = (
        crs
        or da.attrs.get("crs")
        or da.attrs.get("spatial_ref")
        or da.attrs.get("epsg")
    )
    if crs_guess is not None:
        if isinstance(crs_guess, (int, np.integer)):
            crs_guess = f"EPSG:{int(crs_guess)}"
        da = da.rio.write_crs(crs_guess, inplace=False)
    return da


def aggregate_3d_to_2d_lcoe_min(ds: xr.Dataset, depth_dim: str) -> xr.Dataset:
    """Select the minimum-LCOE depth independently in every grid cell."""
    lcoe = ds["lcoe"]
    potential = ds["potential"]
    argmin = lcoe.where(np.isfinite(lcoe), np.inf).argmin(dim=depth_dim)
    valid = np.isfinite(lcoe.min(dim=depth_dim, skipna=True))

    out = xr.Dataset(
        data_vars={
            "specific_capex_2d": ds["specific_capex"]
            .isel({depth_dim: argmin})
            .where(valid)
            .astype(np.float32),
            "lcoe_2d": lcoe.isel({depth_dim: argmin}).where(valid).astype(np.float32),
            "potential_2d": potential.isel({depth_dim: argmin})
            .where(valid)
            .astype(np.float32),
        },
        coords={"x": ds["x"], "y": ds["y"]},
        attrs=dict(ds.attrs),
    )
    out["specific_capex_2d"].attrs.update(ds["specific_capex"].attrs)
    out["lcoe_2d"].attrs.update(lcoe.attrs)
    out["potential_2d"].attrs.update(potential.attrs)
    return out


def main():
    """Select power resources, render maps, and aggregate regional capacity."""
    cycles = snakemake.params.cycles
    max_depth_m = float(snakemake.params.scenario["resource"]["max_depth_m"])

    lcoe_maps = {}
    potential_maps = {}

    for cycle, cube_path, lcoe_path, potential_path, capex_path in zip(
        cycles,
        snakemake.input.cubes,
        snakemake.output.lcoe_tifs,
        snakemake.output.pot_tifs,
        snakemake.output.capex_tifs,
        strict=True,
    ):
        with xr.open_dataset(cube_path) as cube:
            crs = cube.attrs["crs"]
            reduced = aggregate_3d_to_2d_lcoe_min(cube, "depth_m").load()
            lcoe_maps[cycle] = _ensure_raster_metadata(reduced["lcoe_2d"], crs=crs)
            potential_maps[cycle] = _ensure_raster_metadata(
                reduced["potential_2d"], crs=crs
            )
            for raster, path in (
                (lcoe_maps[cycle], lcoe_path),
                (potential_maps[cycle], potential_path),
                (
                    _ensure_raster_metadata(reduced["specific_capex_2d"], crs=crs),
                    capex_path,
                ),
            ):
                write_raster(raster, path, raster.attrs["units"])

    _plots.make_resource_overview(
        maps=lcoe_maps,
        cycles=cycles,
        out_path=snakemake.output.overview_fig,
        shapes_path=snakemake.input.shapes,
        max_depth_m=max_depth_m,
    )
    _plots.make_resource_overview(
        maps=potential_maps,
        cycles=cycles,
        out_path=snakemake.output.potential_overview_fig,
        shapes_path=snakemake.input.shapes,
        max_depth_m=max_depth_m,
        potential=True,
        selection_costs=lcoe_maps,
    )

    aggregate_power(
        shapes=snakemake.input.shapes,
        lcoe_tifs=snakemake.output.lcoe_tifs,
        pot_tifs=snakemake.output.pot_tifs,
        capex_tifs=snakemake.output.capex_tifs,
        cycles=cycles,
        settings=snakemake.params.aggregation,
        max_depth_m=max_depth_m,
        geoparquet=snakemake.output.geoparquet,
        regional_fig=snakemake.output.regional_fig,
        power_paths=snakemake.output.power,
    )


if __name__ == "__main__":
    sys.stdout = sys.stderr = open(snakemake.log[0], "w", buffering=1)
    main()
