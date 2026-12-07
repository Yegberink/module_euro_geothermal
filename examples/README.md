# Example efficiency curves

Each `{cycle}_efficiency_curves.csv` gives electricity conversion efficiency as
a function of temperature.

## Sources

- **Flash:** M. Li and N. Lior (2014), *Comparative Analysis of Power Plant
  Options for Enhanced Geothermal Systems (EGS)*, Energies 7, 8427–8445.
  [doi:10.3390/en7128427](https://doi.org/10.3390/en7128427).
  The source provides lower and upper efficiency bounds; intermediate values
  are assumed to vary linearly.
- **ORC:** W.K.A. Abbas and J. Vrabec (2021), *Cascaded dual-loop organic Rankine
  cycle with alkanes and low global warming potential refrigerants as working
  fluids*, Energy Conversion and Management 249, 114843.
  [doi:10.1016/j.enconman.2021.114843](https://doi.org/10.1016/j.enconman.2021.114843).
- **Kalina:** D. Lin, Q. Zhu, and X. Li (2015), *Thermodynamic Comparative
  Analyses between (organic) Rankine Cycle and Kalina Cycle*, Energy Procedia 75,
  1618–1623.
  [doi:10.1016/j.egypro.2015.07.385](https://doi.org/10.1016/j.egypro.2015.07.385).

## Input format and use

Required columns: `temperature_celsius` and `efficiency` (`0.07` = 7%).
Provide at least two finite points with strictly increasing, unique temperatures
and efficiencies in [0, 1]. Missing values and extra columns are rejected.
Interpolation is linear; temperatures outside the curve range are excluded.

Copy selected examples to `resources/user/efficiency_curves/`, or override the
`efficiency_curves` path variable. Examples are not loaded automatically;
heat-only runs need no curves.

To add a cycle, choose a name matching `[A-Za-z0-9][A-Za-z0-9_-]*`, provide
its CSV and a `power.technologies` block in each scenario with
`plant_capex_eur_per_kwe` and `turbine_outlet_celsius`, then select it in
`which_cycles`.
