"""Shared helpers and validation for requested geothermal outputs."""

from snakemake.io import report as report_output

CURL_ARGS = "--fail --silent --show-error --location --retry 5 --retry-delay 5 --retry-all-errors --continue-at -"
AUTOMATIC_DATASETS = internal["downloads"]
CYCLES = config.get("which_cycles", [])
ELIGIBILITY_ENABLED = config["eligibility"]["enabled"]


def power_scenario(wildcards):
    """Require electricity settings when a power job is requested."""
    scenario = config["scenario"][wildcards.scenario]
    if not CYCLES or "aggregation" not in config or "power" not in scenario:
        raise ValueError(
            f"Scenario {wildcards.scenario}: power outputs require which_cycles, aggregation, and power settings."
        )
    missing = set(CYCLES) - set(scenario["power"]["technologies"])
    if missing:
        raise ValueError(
            f"Scenario {wildcards.scenario}: missing technology settings for {', '.join(sorted(missing))}."
        )
    previous_stop = 0.0
    for value in config["aggregation"].get("lcoe_bins_eur_per_mwh", []):
        start, stop = map(float, value.split("-", maxsplit=1))
        if start >= stop or start < previous_stop:
            raise ValueError(
                "LCOE bins must be ordered, positive-width and non-overlapping."
            )
        previous_stop = stop
    return scenario


def heat_scenario(wildcards):
    """Require district-heating settings only when a heat job is requested."""
    scenario = config["scenario"][wildcards.scenario]
    if "district_heating" not in scenario:
        raise ValueError(
            f"Scenario {wildcards.scenario}: heat outputs require district_heating settings."
        )
    heat = scenario["district_heating"]
    if heat["reinjection_celsius"] >= heat["production_celsius"]:
        raise ValueError(
            f"Scenario {wildcards.scenario}: heat reinjection temperature must be below production temperature."
        )
    return scenario


def power_cubes(wildcards):
    """Validate requested power jobs before resolving their technology cubes."""
    power_scenario(wildcards)
    return expand(
        rules.calculate_lcoe.output.cube,
        shapes=wildcards.shapes,
        scenario=wildcards.scenario,
        cycle=CYCLES,
    )


def eligibility_input(branch):
    """Use a branch-specific grid without creating a dependency on the other branch."""
    if not ELIGIBILITY_ENABLED:
        return []
    return [
        f"<resources>/automatic/{{shapes}}/{{scenario}}/eligibility/{branch}_fraction.tif"
    ]


def scenario_drilling_csv(wildcards):
    """Select the drilling baseline independently for each scenario."""
    curve = config["scenario"][wildcards.scenario]["economics"]["drilling_cost_curve"]
    files = {
        "getem_2017": "../internal/baseline_drilling_2017.csv",
        "getem_2025": "../internal/baseline_drilling_2025.csv",
    }
    return [workflow.source_path(files[curve])] if curve in files else []
