# Replication data for: Does Renewable Energy Reduce Wholesale Electricity Prices? A panel of 28 European countries, 2015-2024

## Overview

This repository contains all data and code required to replicate the empirical
results reported in the associated research paper. Running the scripts in order
reproduces Tables 4 through 9 in the paper.

## Software Requirements

- **R** version 4.3.0 or later
- **RStudio** (recommended for setting working directory automatically)

### R Packages

The following packages are required. Script `01_packages_data.R` will install
any that are missing automatically.

```r
install.packages(c("readxl", "dplyr", "plm", "MASS", "openxlsx", "ggplot2", "Matrix"))
```

| Package    | Version tested | Purpose                          |
|------------|---------------|----------------------------------|
| readxl     | >= 1.4.0      | Import Excel panel data          |
| dplyr      | >= 1.1.0      | Data manipulation                |
| plm        | >= 2.6.0      | Panel data models (SYS-GMM)      |
| MASS       | >= 7.3        | Matrix operations                |
| openxlsx   | >= 4.2.0      | Export results to Excel          |
| ggplot2    | >= 3.4.0      | Expanding-window figure (Fig. 5) |

## Repository Structure

```
├── README.md                   This file
├── LICENSE                     MIT License
├── code/
│   ├── 00_run_all.R            Master script — runs all scripts in order
│   ├── 01_packages_data.R      Package loading and data preparation
│   ├── 02_prelim_tests.R       Table 4: CD, CIPS, slope homogeneity, BIC
│   ├── 03_main_estimation.R    Table 5 Panel A: price level (7 estimators)
│   ├── 04_volatility.R         Table 5 Panel B: price volatility
│   ├── 05_panel_c_robust.R     Table 5 Panel C: CCE-IV, GMM-LGS, GMM-CRE
│   ├── 06_subpanel_penetration.R  Table 6: High vs Low VRE sub-panels
│   ├── 07_temporal_geographic.R   Table 7: Temporal and geographic robustness
│   ├── 08_endogeneity_factors.R   Table 8: Endogeneity check + factor sensitivity
│   └── 09_sensitivity.R        Table 9: Sample sensitivity + wind vs solar
├── data/
│   ├── README_data.md          Variable definitions, sources, download instructions
│   └── replication_panel_data.xlsx  Processed panel dataset (N=28, T=2015-2024)
└── output/                     Results written here by the scripts (initially empty)
```

## Data

The panel dataset (`data/replication_panel_data.xlsx`) is the processed
estimation-ready version. All underlying raw data are publicly available —
see `data/README_data.md` for exact sources and download instructions.

- **Countries (N=28):** Austria, Belgium, Bulgaria, Switzerland, Czech Republic,
  Germany, Denmark, Spain, Estonia, Finland, France, United Kingdom, Greece,
  Croatia, Hungary, Ireland, Italy, Lithuania, Latvia, Luxembourg, Netherlands,
  Norway, Poland, Portugal, Romania, Slovakia, Slovenia, Sweden
- **Period:** 2015–2024 (annual, T=10)
- **Observations:** 273 (slightly unbalanced; 4 countries have T < 10)

## Replication Instructions

### Option 1: Run all at once

1. Clone or download this repository
2. Open `code/00_run_all.R` in RStudio
3. Set the working directory to the **repository root** (Session > Set Working Directory)
4. Click **Source** (or press Ctrl+Shift+S)
5. All output tables are saved to `output/` as `.xlsx` and `.csv` files

### Option 2: Run scripts individually

Source each script in order after setting the working directory to the repository root:

```r
source("code/01_packages_data.R")   # Always run first — loads data and objects
source("code/02_prelim_tests.R")    # Table 4
source("code/03_main_estimation.R") # Table 5 Panel A
source("code/04_volatility.R")      # Table 5 Panel B
source("code/05_panel_c_robust.R")  # Table 5 Panel C
source("code/06_subpanel_penetration.R") # Table 6
source("code/07_temporal_geographic.R")  # Table 7
source("code/08_endogeneity_factors.R")  # Table 8
source("code/09_sensitivity.R")          # Table 9
```

## Output Files

| Script | Output file | Paper table |
|--------|-------------|-------------|
| 02_prelim_tests.R | output/table4_prelim_tests.xlsx | Table 4 |
| 03_main_estimation.R | output/table5_panelA_price_level.csv | Table 5 Panel A |
| 04_volatility.R | output/table5_panelB_volatility.csv | Table 5 Panel B |
| 05_panel_c_robust.R | output/table5_panelC_identification.csv | Table 5 Panel C |
| 06_subpanel_penetration.R | output/table6_subpanel_penetration.csv | Table 6 |
| 07_temporal_geographic.R | output/table7_temporal_geographic.csv | Table 7 |
| 08_endogeneity_factors.R | output/table8_endogeneity_factors.xlsx | Table 8 |
| 09_sensitivity.R | output/table9_sensitivity.xlsx | Table 9 |

## Estimators Implemented

| Code label | Estimator | Reference |
|---|---|---|
| HPS-TQML | Transformed quasi-maximum likelihood | Hayakawa, Pesaran & Smith (2023) |
| DF-IV | Double-filter instrumental variable | Hayakawa, Qi & Breitung (2019) |
| BCMM | Bias-corrected method of moments | Breitung, Kripfganz & Hayakawa (2022) |
| SYS-GMM | System GMM | Blundell & Bond (1998) via plm |
| CCE-MG | Common correlated effects mean-group | Pesaran (2006) |
| FSYS-GMM | Forward system GMM | Hayakawa & Qi (2020) |
| HPJ-FE | Half-panel jackknife fixed effects | Chudik, Pesaran & Yang (2018) |
| CCE-IV | Cross-sectional average IV | Arif (2026a) |
| GMM-LGS | Latent group structure | Arif (2026b) |
| GMM-CRE | Correlated random effects | Arif (2026c) |

## Notes

- All code tested on R 4.3.2 under Windows 11 and Ubuntu 22.04
- Random seed is set at the top of each script for reproducibility
- Results may vary marginally across platforms due to floating-point arithmetic
- Estimated total runtime for `00_run_all.R`: approximately 10–25 minutes
- Scripts are self-contained except for the shared data objects created by `01_packages_data.R`

## License

MIT License. See LICENSE file.
