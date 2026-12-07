# Internal drilling baseline data

The two CSV files contain depth–cost points used to fit the optional GETEM
drilling curves shared by the heat and power calculations.

| Column | Meaning |
| --- | --- |
| `depth_m` | Well depth in metres. |
| `cost_musd_per_well` | Drilling cost in million US dollars for one well, not a doublet. |

| File | Configuration choice | Currency year assumed by the model |
| --- | --- | --- |
| `baseline_drilling_2017.csv` | `getem_2017` | 2017 |
| `baseline_drilling_2025.csv` | `getem_2025` | 2025 |

`workflow/scripts/_economics.py` fits a log-quadratic curve to these points,
adjusts costs to 2020 USD using US CPI, and converts them to EUR2020 using the
2020 annual average exchange rate. Both calculations then account for the
number of wells separately. The CPI and exchange-rate references are recorded
alongside the conversion constants in that script.

## Baseline references

- Lowry, T. S., et al. (2017). *GeoVision Analysis Supporting Task Force
  Report: Reservoir Maintenance and Development*. Sandia National Laboratories.
  [doi:10.2172/1394062](https://doi.org/10.2172/1394062).
  Background for the 2017 GeoVision drilling baseline.
- Akindipe, D., and Witter, E. (2025). *2025 Geothermal Drilling Cost Curves
  Update*. Proceedings, 50th Workshop on Geothermal Reservoir Engineering,
  Stanford University, SGP-TR-229.
  [Paper](https://pangea.stanford.edu/ERE/db/GeoConf/papers/SGW/2025/Akindipe.pdf).
  Describes the revised 2025 baseline and compares it with the GeoVision baseline.

