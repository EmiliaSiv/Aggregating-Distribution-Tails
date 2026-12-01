# Aggregating Distribution Tails in Multi-Model Climate Outputs for Bias Correction

## Requirements

Install the required R packages:

```r
install.packages(c(
  "xts",
  "zoo",
  "mev",
  "Rcpp",
  "future.apply",
  "goftest",
  "ggplot2",
  "latex2exp"
))
```

## Repository Structure

- **`datasets/`**: Raw ERA5 reanalysis and CMIP6 GCM datasets (`data/`), calendar/season utilities (`addendum.R`), and preprocessing scripts (`era5_data.R`, `models_data.R`).
- **`utils/`**: Utils files.
- **`figures/`**: Calibration/Validation QQ-plots, CDFs, CDF ratios, seasonal $\hat{\alpha}$ estimates, and model weights.

## Execution Pipeline

### Step 1: Prepare Datasets (run inside `datasets/`)

Set your working directory to `datasets/` first in order to write the combined `.Rdata` files directly inside `datasets/`:

```r
setwd("datasets")

source("era5_data.R")     # Generates datasets/era5-all.Rdata
source("models_data.R")   # Generates datasets/<GCM>_all.Rdata for all 5 CMIP6 models

setwd("..")               # Return to the main repository directory
```

---

### Step 2: Validation on ERA5 Reference (`EXP1`)

Run from the **main repository directory** (`Code Github/`):

```r
source("EXPERIMENT 1.R")
```

All figures are saved automatically under `results/figures/`.

---

### Step 3: Perfect Model Experiment (`EXP2`)

Run from the **main repository directory** (`Code Github/`), treating each of the 5 GCMs in turn (`Model1`–`Model5`) as the pseudo-reference across one calibration period (1981–2010) and three future validation periods (2011–2040, 2041–2070, 2071–2100):

```r
source("EXPERIMENT 2.R")
```

---

### Acknowledgements

We acknowledge the World Climate Research Programme's Working Group on Coupled Modelling, which is responsible for CMIP, and we thank the climate modelling groups for producing and making available their model outputs. For CMIP, the US Department of Energy's Program for Climate Model Diagnosis and Intercomparison provides coordinating support and led development of software infrastructure in partnership with the Global Organization for Earth System Science Portals. We also thank the Copernicus Climate Change Services for making the ERA5 reanalyses available.
