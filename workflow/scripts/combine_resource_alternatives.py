"""Classify competing heat and power resources and aggregate their alternatives."""

import sys

import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr
from _aggregation import (
    aggregate_heat_output,
    aggregate_power,
    aggregation_bins,
    power_eligibility,
)
from _schemas import GeothermalRegionsSchema
from _spatial import read_raster, write_raster


def main():
    """Classify cell-level overlap and aggregate both carriers' alternatives."""
    fraction = read_raster(snakemake.input.heat_fraction)
    heat_eligible = xr.zeros_like(fraction, dtype=bool)
    settings = snakemake.params.aggregation
    for costs_path, capacity_path, remaining_path, contested_path in zip(
        snakemake.input.lcoe_tifs,
        snakemake.input.pot_tifs,
        snakemake.output.remaining_power,
        snakemake.output.contested_power,
        strict=True,
    ):
        costs, capacities = read_raster(costs_path), read_raster(capacity_path)
        eligible = power_eligibility(
            costs, capacities, aggregation_bins(costs, settings), settings["method"]
        )
        feasible = np.isfinite(costs) & np.isfinite(capacities) & (capacities > 0)
        retained = capacities.where(eligible, 0).where(feasible)
        used = (
            fraction.reindex(x=capacities.x, y=capacities.y, fill_value=0.0)
            .fillna(0.0)
            .clip(0, 1)
        )
        write_raster(retained * (1 - used), remaining_path, "MW_e")
        write_raster(retained * used, contested_path, "MW_e")
        heat_eligible |= eligible.reindex(
            x=fraction.x, y=fraction.y, fill_value=False
        ).fillna(False)
    allocated = read_raster(snakemake.input.allocated)
    write_raster(
        allocated.where(~heat_eligible, 0).where(allocated.notnull()),
        snakemake.output.heat,
        "MWh_th/year",
    )
    write_raster(
        allocated.where(heat_eligible, 0).where(allocated.notnull()),
        snakemake.output.contested_heat,
        "MWh_th/year",
    )
    ledger = pd.read_parquet(snakemake.input.allocations)
    ledger["category"] = "heat"
    if len(ledger):
        contested = heat_eligible.values[ledger.row.to_numpy(), ledger.col.to_numpy()]
        ledger.loc[contested, "category"] = "contested"
    ledger.to_parquet(snakemake.output.allocations, index=False)

    frames = []
    for category, capacities, figure in (
        (
            "power",
            snakemake.output.remaining_power,
            snakemake.output.remaining_power_fig,
        ),
        (
            "contested",
            snakemake.output.contested_power,
            snakemake.output.contested_power_fig,
        ),
    ):
        frames.append(
            aggregate_power(
                shapes=snakemake.input.shapes,
                lcoe_tifs=snakemake.input.lcoe_tifs,
                pot_tifs=capacities,
                capex_tifs=snakemake.input.capex_tifs,
                cycles=snakemake.params.cycles,
                settings=settings,
                max_depth_m=snakemake.params.scenario["resource"]["max_depth_m"],
                category=category,
                regional_fig=figure,
            )
        )
    frames.append(
        aggregate_heat_output(
            shapes=snakemake.input.shapes,
            allocations=snakemake.output.allocations,
            capex_path=snakemake.input.heat_capex,
            allocated_path=snakemake.input.allocated,
            lcoh_path=snakemake.input.heat_lcoh,
            max_depth_m=snakemake.params.scenario["resource"]["max_depth_m"],
            lcoh_fig=snakemake.output.heat_lcoh_fig,
            potential_fig=snakemake.output.heat_potential_fig,
            regional_fig=snakemake.output.regional_heat_fig,
        )
    )
    result = gpd.GeoDataFrame(
        pd.concat(frames, ignore_index=True), geometry="geometry", crs=frames[0].crs
    )
    result = GeothermalRegionsSchema.validate(result)
    result.to_parquet(snakemake.output.geoparquet, index=False)


if __name__ == "__main__":
    sys.stdout = sys.stderr = open(snakemake.log[0], "w", buffering=1)
    main()
