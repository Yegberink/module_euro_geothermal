"""Heat branch: thermal economics, district-heating allocation, and regional outputs."""


rule prepare_heat_extent:
    input:
        nc="<resources>/automatic/temperature_voxel.nc",
        shapes="<shapes>",
        networks="<district_heating>",
    output:
        extent="<resources>/automatic/{shapes}/{scenario}/heat_extent.json",
    log:
        "<logs>/{shapes}/{scenario}/prepare_heat_extent.log",
    conda:
        "../envs/module.yaml"
    params:
        projected_crs=config["crs"]["projected"],
        buffer_km=lambda wc: heat_scenario(wc)["district_heating"]["network_buffer_km"],
    script:
        "../scripts/prepare_heat_extent.py"


rule calculate_lcoh:
    input:
        eligibility=eligibility_input("heat"),
        nc="<resources>/automatic/temperature_voxel.nc",
        extent=rules.prepare_heat_extent.output.extent,
        sed=rules.resample_gst1_sediment.output.sediment,
        drilling_csv=scenario_drilling_csv,
    output:
        specific_capex="<resources>/automatic/{shapes}/{scenario}/documents/heat_specific_capex.tif",
        lcoh="<resources>/automatic/{shapes}/{scenario}/documents/heat_lcoh.tif",
        potential="<resources>/automatic/{shapes}/{scenario}/documents/heat_potential.tif",
        depth="<resources>/automatic/{shapes}/{scenario}/documents/heat_depth.tif",
    log:
        "<logs>/{shapes}/{scenario}/calculate_lcoh.log",
    conda:
        "../envs/module.yaml"
    params:
        scenario=heat_scenario,
    message:
        "Calculate geothermal LCOH per cell for {wildcards.shapes} ({wildcards.scenario})."
    script:
        "../scripts/calculate_lcoh.py"


rule allocate_heat_resources:
    input:
        aggregation=workflow.source_path("../scripts/_aggregation.py"),
        capex=rules.calculate_lcoh.output.specific_capex,
        lcoh=rules.calculate_lcoh.output.lcoh,
        potential=rules.calculate_lcoh.output.potential,
        networks="<district_heating>",
        shapes="<shapes>",
    output:
        allocations=[
            "<resources>/automatic/{shapes}/{scenario}/documents/heat_allocations.parquet"
        ],
        allocated="<resources>/automatic/{shapes}/{scenario}/documents/heat_allocated.tif",
        fraction="<resources>/automatic/{shapes}/{scenario}/documents/heat_used_fraction.tif",
        geoparquet="<heat_regions>",
        lcoh_fig=report_output(
            "<resources>/automatic/{shapes}/{scenario}/plots/heat/lcoh_overview.pdf",
            category="heat",
            subcategory="{shapes}/{scenario}",
        ),
        potential_fig=report_output(
            "<resources>/automatic/{shapes}/{scenario}/plots/heat/potential_overview.pdf",
            category="heat",
            subcategory="{shapes}/{scenario}",
        ),
        regional_fig=report_output(
            "<resources>/automatic/{shapes}/{scenario}/plots/heat/regional_potential.pdf",
            category="heat",
            subcategory="{shapes}/{scenario}",
        ),
    log:
        "<logs>/{shapes}/{scenario}/allocate_heat_resources.log",
    conda:
        "../envs/module.yaml"
    params:
        projected_crs=config["crs"]["projected"],
        scenario=heat_scenario,
        buffer_km=lambda wc: heat_scenario(wc)["district_heating"]["network_buffer_km"],
        allow_cross_region_supply=lambda wc: config["scenario"][wc.scenario][
            "district_heating"
        ]["allow_cross_region_supply"],
    script:
        "../scripts/allocate_heat_resources.py"
