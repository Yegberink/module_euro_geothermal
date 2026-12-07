"""Finalise power resources and combine heat/power alternatives."""


rule prepare_power_resources:
    input:
        aggregation=workflow.source_path("../scripts/_aggregation.py"),
        plots=workflow.source_path("../scripts/_plots.py"),
        shapes="<shapes>",
        cubes=power_cubes,
    output:
        overview_fig=report_output(
            "<resources>/automatic/{shapes}/{scenario}/plots/lcoe_overview.pdf",
            category="power",
            subcategory="{shapes}/{scenario}",
        ),
        potential_overview_fig=report_output(
            "<resources>/automatic/{shapes}/{scenario}/plots/potential_overview.pdf",
            category="power",
            subcategory="{shapes}/{scenario}",
        ),
        lcoe_tifs=expand(
            "<resources>/automatic/{shapes}/{scenario}/documents/{cycle}_2d_lcoe.tif",
            shapes="{shapes}",
            scenario="{scenario}",
            cycle=CYCLES,
        ),
        capex_tifs=expand(
            "<resources>/automatic/{shapes}/{scenario}/documents/{cycle}_2d_specific_capex.tif",
            shapes="{shapes}",
            scenario="{scenario}",
            cycle=CYCLES,
        ),
        pot_tifs=expand(
            "<resources>/automatic/{shapes}/{scenario}/documents/{cycle}_2d_potential.tif",
            shapes="{shapes}",
            scenario="{scenario}",
            cycle=CYCLES,
        ),
        geoparquet="<power_regions>",
        power=expand(
            "<resources>/automatic/{shapes}/{scenario}/power/{cycle}_potential.tif",
            shapes="{shapes}",
            scenario="{scenario}",
            cycle=CYCLES,
        ),
        regional_fig=report_output(
            "<resources>/automatic/{shapes}/{scenario}/plots/power/regional_potential.pdf",
            category="power",
            subcategory="{shapes}/{scenario}",
        ),
    log:
        "<logs>/{shapes}/{scenario}/prepare_power_resources.log",
    conda:
        "../envs/module.yaml"
    params:
        cycles=CYCLES,
        scenario=power_scenario,
        aggregation=lambda wc: config["aggregation"],
    message:
        "Select power depths and aggregate regional resources for {wildcards.shapes} ({wildcards.scenario})."
    script:
        "../scripts/prepare_power_resources.py"


rule combine_resource_alternatives:
    input:
        aggregation=workflow.source_path("../scripts/_aggregation.py"),
        shapes="<shapes>",
        capex_tifs=lambda wc: expand(
            rules.prepare_power_resources.output.capex_tifs, **wc
        ),
        heat_capex=rules.calculate_lcoh.output.specific_capex,
        heat_lcoh=rules.calculate_lcoh.output.lcoh,
        lcoe_tifs=lambda wc: expand(
            rules.prepare_power_resources.output.lcoe_tifs, **wc
        ),
        pot_tifs=lambda wc: expand(rules.prepare_power_resources.output.pot_tifs, **wc),
        heat_fraction=rules.allocate_heat_resources.output.fraction,
        allocated=rules.allocate_heat_resources.output.allocated,
        allocations=rules.allocate_heat_resources.output.allocations[0],
    output:
        geoparquet="<geothermal_regions>",
        remaining_power=expand(
            "<resources>/automatic/{shapes}/{scenario}/alternatives/{cycle}_remaining_power.tif",
            shapes="{shapes}",
            scenario="{scenario}",
            cycle=CYCLES,
        ),
        contested_power=expand(
            "<resources>/automatic/{shapes}/{scenario}/alternatives/{cycle}_contested_power.tif",
            shapes="{shapes}",
            scenario="{scenario}",
            cycle=CYCLES,
        ),
        heat="<resources>/automatic/{shapes}/{scenario}/alternatives/heat_only.tif",
        contested_heat="<resources>/automatic/{shapes}/{scenario}/alternatives/contested_heat.tif",
        allocations="<resources>/automatic/{shapes}/{scenario}/alternatives/heat_allocations.parquet",
        remaining_power_fig=report_output(
            "<resources>/automatic/{shapes}/{scenario}/plots/alternatives/remaining_power.pdf",
            category="alternatives",
            subcategory="{shapes}/{scenario}",
        ),
        contested_power_fig=report_output(
            "<resources>/automatic/{shapes}/{scenario}/plots/alternatives/contested_power.pdf",
            category="alternatives",
            subcategory="{shapes}/{scenario}",
        ),
        heat_lcoh_fig=report_output(
            "<resources>/automatic/{shapes}/{scenario}/plots/alternatives/lcoh_overview.pdf",
            category="alternatives",
            subcategory="{shapes}/{scenario}",
        ),
        heat_potential_fig=report_output(
            "<resources>/automatic/{shapes}/{scenario}/plots/alternatives/heat_potential.pdf",
            category="alternatives",
            subcategory="{shapes}/{scenario}",
        ),
        regional_heat_fig=report_output(
            "<resources>/automatic/{shapes}/{scenario}/plots/alternatives/regional_heat.pdf",
            category="alternatives",
            subcategory="{shapes}/{scenario}",
        ),
    log:
        "<logs>/{shapes}/{scenario}/combine_resource_alternatives.log",
    conda:
        "../envs/module.yaml"
    params:
        cycles=CYCLES,
        scenario=power_scenario,
        aggregation=lambda wc: config["aggregation"],
    script:
        "../scripts/combine_resource_alternatives.py"
