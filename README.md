# Spatial Confounding

Repository for spatial confounding analysis comparing various spatial and non-spatial statistical models across continuous and discrete response settings.

## Project Structure

- **analysis/**: Main analysis scripts to run the pipeline
  - `01_build_datasets.R`: Prepare all datasets for analysis
  - `02_fit_real_continuous.R`: Fit continuous-response spatial models
  - `03_fit_real_discrete.R`: Fit Poisson areal models
  
- **R/**: Core functionality
  - `data_fetch.R`: Functions to fetch raw datasets
  - `data_prepare.R`: Dataset preparation and standardization
  - `models/`: Model implementations (continuous and discrete)
  - `plotting/`: Visualization utilities
  
- **stan/**: Stan model definitions
  - `rsr_gp_glmm_opt.stan`: Gaussian Process GLMM for RSR models
  
- **data-raw/**: Raw datasets and data fetching scripts

## System Requirements

- **R**: Version 4.0 or later
- For **Stan-based models**: CmdStanR with a working C++ compiler (optional; GAM alternatives available)
- **INLA**: Requires R version compatibility (see INLA documentation)

## Installation & Dependencies

### Core Dependencies

The project requires the following R packages:

**Data & General Purpose:**
- `tidyverse` (includes `dplyr`, `ggplot2`)
- `sf` - Spatial data structures and operations
- `spdep` - Spatial dependence analysis and adjacency matrices
- `scales` - Numeric transformations and rescaling

**Statistical Modeling:**
- `mgcv` - Generalized Additive Models (GAM)
- `INLA` - Integrated Nested Laplace Approximation
- `cmdstanr` - Stan interface (for RSR models via Stan)
- `posterior` - Working with Stan posterior samples
- `MASS` - Statistical functions

**Spatial Data Sources (for datasets):**
- `SpatialEpi` - Scotland lip cancer and North Carolina SIDS
- `RASCO` - Slovenia stomach cancer data
- `ngspatial` - US infant mortality data
- `geoR` - Geostatistical data (Ohio radon)
- `spData` - Spatial data for examples
- `RiskMap` - Malaria in Gambia data
- `eCAR` - Conditional autoregressive models

## Quick Start

### Step 1: Build Datasets

Prepare all analysis datasets by running:

```r
source("data-raw/fetch_datasets.R")
```

This will:
- Fetch raw datasets from external packages
- Standardize and prepare them for modeling
- Save prepared datasets to `data/`
- Create necessary `data/` directory if it doesn't exist

Expected output: Files saved in the `data/` directory
- `lip_cancer_data.RData`
- `slovenia_data.RData`
- `infant_data.RData`
- `sids_data.RData`
- `lung_cancer_data.RData`
- `dowry_data.RData`
- `gambia_data.RData`
- `ohio_radon_data.RData`

### Step 2: Fit Continuous-Response Models

Analyze continuous spatial data (forestry defoliation, malaria prevalence):

```r
source("analysis/02_fit_real_continuous.R")
```

This script fits the following models:
- **NS**: Non-spatial GLM
- **SP**: Spatial GAM with thin-plate splines
- **SP+**: Spatial+ (with confounding adjustment)
- **SPDE**: INLA SPDE model
- **GSEM**: Gaussian Spatial Error Model
- **RSR**: Gaussian Process GLMM (via Stan or GAM)

Output: Estimates and plots saved to `images/results/continuous/`

### Step 3: Fit Discrete-Response (Areal) Models

Analyze areal disease count data from multiple regions:

```r
source("analysis/03_fit_real_discrete.R")
```

Datasets analyzed:
- Scotland lip cancer
- Slovenia stomach cancer
- Pennsylvania lung cancer
- Dowry deaths (India)
- US SIDS

Models fitted:
- **NS**: Non-spatial GLM
- **BYM**: Besag-York-Mollié (CAR/ICAR model)
- **ME**: Moran eigenvector filtering
- **HH**: Hughes-Haran RSR
- **BSF**: Bayesian Spectral Filtering
- **SPOCK**: SPOCK + Besag hybrid
- **SpatPlus**: Spatial+ for Poisson
- **Spectral**: Spectral methods (25%, 50%, 75%, 100% of eigenvalues)

Output: Estimates and maps saved to `images/results/discrete/`

## Model Registry

Available models can be accessed via:

```r
source("R/models/model_registry.R")
# Continuous models
continuous_model_registry

# Discrete (areal) models
discrete_model_registry
```

## Outputs

Analysis outputs are organized in `images/results/`:

- **continuous/**: Continuous-response model estimates and plots
- **discrete/**: Discrete (areal) model estimates and maps

## Notes

- The project is configured as an RStudio project (`spatial-confounding.Rproj`)
- All file paths assume the working directory is the project root
- INLA installation may require additional system dependencies (see INLA documentation)
- Stan models require a C++ toolchain; CmdStanR can verify this with `cmdstanr::check_cmdstan_toolchain()`
