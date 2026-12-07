"""Shared numerical helpers for independent heat and power regional aggregation."""

import _plots
import _schemas
import geopandas as gpd
import gregor
import numpy as np
import pandas as pd
import xarray as xr
from _spatial import read_raster, write_raster


def inherit_rio_meta(dst: xr.DataArray, src: xr.DataArray) -> xr.DataArray:
    """Copy CRS, transform, and nodata from *src* to *dst*."""
    dst = dst.rio.write_crs(src.rio.crs, inplace=False)
    dst = dst.rio.write_transform(src.rio.transform(), inplace=False)
    nodata = src.rio.nodata
    if nodata is not None:
        dst = dst.rio.write_nodata(nodata, inplace=False)
    return dst


# ---------------------------------------------------------------------------
# Bin computation
# ---------------------------------------------------------------------------


def compute_quantile_bins(lcoe_da: xr.DataArray, n_quantiles: int):
    """Compute *n_quantiles* global quantile bins from finite LCOE values.

    Returns a list of (left, right) float tuples.
    """
    vals = lcoe_da.values
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return []

    edges = np.nanquantile(vals, np.linspace(0, 1, n_quantiles + 1))
    edges = np.maximum.accumulate(edges)  # ensure monotone

    if np.allclose(edges[0], edges[-1]):
        edges = np.array([edges[0], edges[0] + 1e-6])

    return [(float(edges[i]), float(edges[i + 1])) for i in range(len(edges) - 1)]


# ---------------------------------------------------------------------------
# Electricity aggregation
# ---------------------------------------------------------------------------


def aggregate_one_tech(
    tech: str,
    lcoe: xr.DataArray,
    pot: xr.DataArray,
    specific_capex: xr.DataArray,
    regions_gdf: gpd.GeoDataFrame,
    method: str,
    n_quantiles: int,
    fixed_bins: list,
    lcoe_cutoff_eur_per_mwh: float | None,
    category="power",
    power_path=None,
) -> tuple[pd.DataFrame, object]:
    """Write eligible power alternatives and aggregate each price bin."""
    regions = regions_gdf.to_crs(lcoe.rio.crs)
    if method == "quantiles":
        bins = compute_quantile_bins(lcoe, n_quantiles)
    elif method == "fixed_bins":
        bins = fixed_bins
    elif method == "cutoff":
        bins = [(np.nan, float(lcoe_cutoff_eur_per_mwh))]
    else:
        bins = []

    eligible = power_eligibility(lcoe, pot, bins, method)
    feasible = np.isfinite(lcoe) & np.isfinite(pot) & (pot > 0)
    # Price exclusions are zero potential; physically infeasible cells are nodata.
    retained = pot.where(eligible, 0).where(feasible)
    if power_path is not None:
        write_raster(retained, power_path, "MW_e")

    rows = []
    if regions.empty:
        return pd.DataFrame(), eligible
    for bi, (bin_left, bin_right) in enumerate(bins):
        # Build the per-bin validity mask
        if method == "cutoff":
            in_bin = lcoe <= bin_right
            bin_label = f"<= {bin_right:g}"
            bin_left_v = np.nan
            bin_right_v = float(bin_right)
        else:
            # Last bin is inclusive on the right edge
            if bi < len(bins) - 1:
                in_bin = (lcoe >= bin_left) & (lcoe < bin_right)
            else:
                in_bin = (lcoe >= bin_left) & (lcoe <= bin_right)
            bin_label = f"{bin_left:g}-{bin_right:g}"
            bin_left_v = float(bin_left)
            bin_right_v = float(bin_right)

        valid = in_bin & xr.ufuncs.isfinite(lcoe) & xr.ufuncs.isfinite(pot) & (pot > 0)

        category_pot = pot
        valid = valid & (category_pot > 0)
        # Fast skip when no valid cells exist
        n_valid = int(valid.sum().values)
        if n_valid == 0:
            continue

        # Weight specific CAPEX by the capacity assigned to each category.
        pot_bin = inherit_rio_meta(category_pot.where(valid, other=0.0), pot)
        capex_bin = inherit_rio_meta(
            (specific_capex * category_pot).where(valid, other=0.0), pot
        )
        cnt_bin = inherit_rio_meta(xr.where(valid, 1.0, 0.0), pot)

        agg_p = gregor.aggregate.aggregate_raster_to_polygon(
            pot_bin, regions, stats="sum"
        )
        agg_capex = gregor.aggregate.aggregate_raster_to_polygon(
            capex_bin, regions, stats="sum"
        )
        agg_n = gregor.aggregate.aggregate_raster_to_polygon(
            cnt_bin, regions, stats="sum"
        )

        if agg_p is None or len(agg_p) == 0 or "sum" not in agg_p.columns:
            continue

        total_pot = agg_p["sum"].astype(float)
        if (total_pot.fillna(0.0) <= 0.0).all():
            continue

        mean_specific_capex_power = agg_capex["sum"].astype(float) / total_pot.replace(
            0.0, np.nan
        )

        df = pd.DataFrame(
            {
                "category": category,
                "carrier": "power",
                "potential_unit": "MW_e",
                "mean_specific_capex_heat": np.nan,
                "mean_network_distance_m": np.nan,
                "technology": tech,
                "shape_id": agg_p.index.astype(str),
                "price_bin": bin_label,
                "bin_left": bin_left_v,
                "bin_right": bin_right_v,
                "potential": total_pot.values,
                "mean_specific_capex_power": mean_specific_capex_power.values,
                "n_cells": agg_n["sum"].fillna(0).round().astype(np.int64).values,
            }
        )
        df = df[np.isfinite(df["potential"]) & (df["potential"] > 0)]
        if not df.empty:
            rows.append(df)

    return (pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()), eligible


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def power_eligibility(costs, capacities, bins, method):
    """Identify retained power before reservation, using the original bin edges."""
    eligible = xr.zeros_like(costs, dtype=bool)
    for index, (left, right) in enumerate(bins):
        if method == "cutoff":
            inside = costs <= right
        elif index == len(bins) - 1:
            inside = (costs >= left) & (costs <= right)
        else:
            inside = (costs >= left) & (costs < right)
        eligible |= inside
    return eligible & np.isfinite(costs) & np.isfinite(capacities) & (capacities > 0)


def aggregate_heat(ledger, shape_ids, specific_capex):
    """Attribute allocated heat to consumers, without duplicating power options."""
    ledger = ledger.copy()
    if "category" not in ledger:
        ledger["category"] = "heat"
    # A common heat capacity factor makes supplied-energy weighting equivalent
    # to weighting by the thermal capacity developed for each consumer.
    ledger["weighted_capex"] = (
        ledger.heat_mwh_per_year
        * specific_capex.values[ledger.row.to_numpy(), ledger.col.to_numpy()]
    )
    ledger["heat_distance"] = ledger.heat_mwh_per_year * ledger.network_distance_m
    grouped = ledger.groupby(["shape_id", "category"]).agg(
        potential=("heat_mwh_per_year", "sum"),
        weighted_capex=("weighted_capex", "sum"),
        heat_distance=("heat_distance", "sum"),
        n_cells=("cell_id", "nunique"),
    )
    categories = ["heat", "contested"]
    index = pd.MultiIndex.from_product(
        [shape_ids.astype(str), categories], names=["shape_id", "category"]
    )
    grouped = grouped.reindex(index, fill_value=0).reset_index()
    grouped["mean_specific_capex_heat"] = (
        grouped.weighted_capex / grouped.potential.replace(0, np.nan)
    )
    grouped["mean_network_distance_m"] = (
        grouped.heat_distance / grouped.potential.replace(0, np.nan)
    )
    grouped = grouped.drop(columns=["weighted_capex", "heat_distance"])
    grouped["carrier"] = "heat"
    grouped["potential_unit"] = "MWh_th/year"
    grouped["technology"] = "geothermal_heat"
    grouped["price_bin"] = "all"
    grouped["bin_left"] = np.nan
    grouped["bin_right"] = np.nan
    grouped["mean_specific_capex_power"] = np.nan
    return grouped[(grouped.category != "contested") | (grouped.potential > 0)]


def read_regions(path):
    """Load validated land regions with consistent region IDs."""
    regions = _schemas.validate_land_shapes(gpd.read_parquet(path))
    regions = regions[["shape_id", "geometry"]].set_index("shape_id")
    regions.index = regions.index.astype(str)
    return regions


def write_regions(frames, regions, path):
    """Write a validated regional table, including an empty result."""
    frames = [frame for frame in frames if not frame.empty]
    if frames:
        data = pd.concat(frames, ignore_index=True)
        result = gpd.GeoDataFrame(
            data.join(regions[["geometry"]], on="shape_id"),
            geometry="geometry",
            crs=regions.crs,
        )
        result = result[list(_schemas.GeothermalRegionsSchema.to_schema().columns)]
    else:
        result = _schemas.empty_geothermal_regions(regions.crs)
    result = _schemas.GeothermalRegionsSchema.validate(result)
    if path is not None:
        result.to_parquet(path, index=False)
    return result


def aggregation_bins(costs, settings):
    """Derive power bins before any resource partitioning."""
    method = settings["method"]
    if method == "quantiles":
        return compute_quantile_bins(costs, settings["n_quantiles"])
    if method == "fixed_bins":
        return [
            tuple(map(float, value.split("-", 1)))
            for value in settings["lcoe_bins_eur_per_mwh"]
        ]
    return [(np.nan, float(settings["lcoe_cutoff_eur_per_mwh"]))]


def aggregate_power(
    *,
    shapes,
    lcoe_tifs,
    pot_tifs,
    capex_tifs,
    cycles,
    settings,
    max_depth_m,
    regional_fig,
    geoparquet=None,
    category="power",
    power_paths=None,
):
    """Aggregate costs and capacities, then plot the regional power portfolio."""
    regions = read_regions(shapes)
    bins = [
        tuple(map(float, value.split("-", 1)))
        for value in settings.get("lcoe_bins_eur_per_mwh", [])
    ]
    frames = []
    cheapest_cost = cheapest_potential = None
    for tech, lcoe_path, pot_path, capex_path, power_path in zip(
        cycles,
        lcoe_tifs,
        pot_tifs,
        capex_tifs,
        power_paths if power_paths is not None else [None] * len(cycles),
        strict=True,
    ):
        costs, capacities = read_raster(lcoe_path), read_raster(pot_path)
        frame, eligible = aggregate_one_tech(
            tech,
            costs,
            capacities,
            read_raster(capex_path),
            regions,
            settings["method"],
            settings.get("n_quantiles"),
            bins,
            settings.get("lcoe_cutoff_eur_per_mwh"),
            category=category,
            power_path=power_path,
        )
        frames.append(frame)
        candidate_cost = costs.where(eligible & (capacities > 0), np.inf)
        if cheapest_cost is None:
            cheapest_cost = xr.full_like(costs, np.inf)
            cheapest_potential = xr.zeros_like(capacities)
        better = candidate_cost < cheapest_cost
        cheapest_potential = xr.where(better, capacities, cheapest_potential)
        cheapest_cost = xr.where(better, candidate_cost, cheapest_cost)
    result = write_regions(frames, regions, geoparquet)
    maps = {
        tech: result.loc[result.technology == tech]
        .groupby("shape_id")
        .potential.sum()
        .reindex(regions.index, fill_value=0)
        .to_numpy()
        for tech in cycles
    }
    selected = gregor.aggregate.aggregate_raster_to_polygon(
        inherit_rio_meta(cheapest_potential, costs),
        regions.to_crs(costs.rio.crs),
        stats="sum",
    )
    _plots.make_resource_overview(
        maps,
        list(cycles),
        regional_fig,
        shapes,
        max_depth_m,
        potential=True,
        regions=regions,
        reference_grid=costs,
        winner_values=selected["sum"].reindex(regions.index).fillna(0).to_numpy(),
    )

    return result


def aggregate_heat_output(
    *,
    shapes,
    allocations,
    capex_path,
    allocated_path,
    lcoh_path,
    max_depth_m,
    lcoh_fig,
    potential_fig,
    regional_fig,
    geoparquet=None,
):
    """Summarise an allocation ledger and render heat-only figures."""
    regions = read_regions(shapes)
    ledger = pd.read_parquet(allocations)
    capex = read_raster(capex_path)
    frame = aggregate_heat(ledger, regions.index, capex)
    result = write_regions([frame], regions, geoparquet)
    allocated = read_raster(allocated_path)
    lcoh = read_raster(lcoh_path)
    depth = max_depth_m
    for data, output, potential in (
        (lcoh, lcoh_fig, False),
        (allocated.where(allocated > 0), potential_fig, True),
    ):
        _plots.make_resource_overview(
            {"heat": data},
            ["heat"],
            output,
            shapes,
            depth,
            heat=True,
            potential=potential,
        )
    heat = result.groupby("shape_id").potential.sum()
    _plots.make_resource_overview(
        {"heat": heat.reindex(regions.index, fill_value=0).to_numpy()},
        ["heat"],
        regional_fig,
        shapes,
        depth,
        potential=True,
        heat=True,
        regions=regions,
        reference_grid=allocated,
    )

    return result
