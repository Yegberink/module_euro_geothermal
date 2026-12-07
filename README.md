# European Geothermal Potential and Costs

This module calculates geothermal heat or power production in Europe based on a temperature model by Limberger et al. (2014).

<p align="center">
  <img src="./figures/lcoe_overview.png" alt="Geothermal LCOE and least-cost conversion technology across Europe" width="75%">
</p>

*LCOE for ORC, Flash, and Kalina cycles, with the least-cost technology
in each feasible grid cell. Grey areas are not feasible within the configured
maximum depth.*

## About
<!-- Please do not modify this templated section -->

This is a modular `snakemake` workflow created as part of the [Modelblocks project](https://www.modelblocks.org/). It can be imported directly into any `snakemake` workflow.

For more information, please consult the Modelblocks [documentation](https://modelblocks.readthedocs.io/en/latest/),
the [integration example](./tests/integration/Snakefile),
and the `snakemake` [documentation](https://snakemake.readthedocs.io/en/stable/snakefiles/modularization.html).

## How the module works

The requested output selects which calculations run. Both branches use the same
subsurface temperature and sediment data:

- **Power (`power_regions.parquet`).** Calculate electricity potential and LCOE
  for each selected cycle, select the least-cost depth per cell, and aggregate
  the results by region and price bin. Requires power settings and efficiency curves.
- **Heat (`heat_regions.parquet`).** Calculate LCOH at the shallowest required
  production temperature and allocate geothermal supply to district-heating
  networks. Requires heat settings and network polygons.
- **Heat and power (`geothermal_regions.parquet`).** Run both branches and
  identify competing resource uses before regional aggregation. Allocated heat
  partitions power into remaining and contested capacity; heat is contested
  where its source also supports price-eligible power generation. These are
  alternatives, not cogeneration.

The workflow produces regional results and internal report figures for the selected output. See the
[module interface](./INTERFACE.yaml) for input requirements and output units,
and the [configuration schema](./workflow/internal/config.schema.yaml) for model
parameters and assumptions.

All monetary inputs in euros and all cost results use **constant 2020 euros
(EUR2020)**

## Configuration

Electricity calculations require a user-supplied `{cycle}_efficiency_curves.csv`
for every selected cycle. See [examples](./examples/README.md) for sample curves,
the validated CSV format, and instructions for adding a custom cycle.

See the [configuration schema](./workflow/internal/config.schema.yaml) for workflow
controls, model parameters, and aggregation choices, and the
[module interface](./INTERFACE.yaml) for model assumptions. A complete configuration is available in [`config/config.yaml`](./config/config.yaml).

## Input and output structure

Please consult the [module interface](./INTERFACE.yaml) for more information.


## Development
<!-- Please do not modify this templated section -->

We use [`pixi`](https://pixi.sh/) as our package manager for development.
Once installed, run the following to clone this repository and install all dependencies.

```shell
git clone git@github.com:Yegberink/module_euro_geothermal.git
cd module_euro_geothermal
pixi install --all
```

Please be aware that this is a multi-environment project (see [pixi.toml](./pixi.toml) for details).
- `default`: used for development and integration testing.
Because it contains `Snakemake`, `conda` and `pytest` as dependencies it **should not be used** in `Snakemake` rules.
- `module`: contains minimal dependencies used in `Snakemake` rules.
If modified, be sure to export it to `Snakemake` so it can be recreated by module users:

```shell
# create module.yaml and conda-spec pin files in workflow/envs/
pixi run export-snakemake-env module
```


## Testing
<!-- Please do not modify this templated section -->

For testing, simply run:

```shell
pixi run test-integration
```

To test a minimal example of a workflow using this module:

```shell
pixi shell    # activate this project's environment
cd tests/integration/  # navigate to the integration example
snakemake --use-conda --cores 2  # run the workflow!
```

## Additional testing checks

For optional full workflow tests over three shape sets, including HTML reports
and PNG rule graphs, run:

```shell
pixi run pytest tests/local_test.py
```

These longer tests use the power integration configuration, disable eligibility,
and download their shape inputs. Heat networks and eligibility rasters are not
bundled test inputs. Graph rendering requires Graphviz's `dot` executable.
The CI integration task does not run these optional tests.

Run both workflow lint checks with:

```shell
pixi run snakemake --lint --snakefile workflow/Snakefile
pixi run snakemake --lint --snakefile tests/integration/Snakefile
```

## References

- [3D subsurface temperature model of Europe](https://doi.org/10.5281/zenodo.22149195), Zenodo dataset, CC BY 4.0.
- Limberger et al. (2014), [Assessing the prospective resource base for enhanced geothermal systems in Europe](https://doi.org/10.5194/gtes-2-55-2014), *Geothermal Energy Science* 2, 55–71.
- [Global Sediment Thickness Dataset v1 (GST-1)](https://doi.org/10.5281/zenodo.15320474), Zenodo dataset, CC BY 4.0.

## Contributors ✨

Thanks goes to these wonderful people, sorted alphabetically ([emoji key](https://allcontributors.org/en/reference/emoji-key/)):

<!-- ALL-CONTRIBUTORS-LIST:START - Do not remove or modify this section -->
<!-- prettier-ignore-start -->
<!-- markdownlint-disable -->
<!-- markdownlint-restore -->
<!-- prettier-ignore-end -->
<!-- ALL-CONTRIBUTORS-LIST:END -->

This project follows the [all-contributors](https://github.com/all-contributors/all-contributors) specification. Contributions of any kind welcome!
