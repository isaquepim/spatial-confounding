# Spatial Confounding

Code for *Spatial Confounding: A review of concepts, challenges, and current approaches* (Statistics Surveys, SS159).

## Install packages

Use R 4.4.3:

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("boot", "coda", "digest", "dplyr", "eCAR", "fmesher",
                   "geoR", "ggplot2", "GpGp", "mgcv", "ngspatial", "patchwork",
                   "posterior", "remotes",
                   "sf", "sp", "SpatialEpi", "spatialreg", "spdep", "tibble"))
remotes::install_version("INLA", "24.06.27",
  repos = c(getOption("repos"), INLA = "https://inla.r-inla-download.org/R/stable"),
  upgrade = "never")
remotes::install_github("DouglasMesquita/RASCO@9bd729da0145e5af33a2d884d2f40a0f6f0a8f96",
  upgrade = "never")
```

On Linux, building packages from source requires a compiler, and `sf` needs
GDAL, GEOS, PROJ, and UDUNITS2 development libraries.
The original fits used mgcv 1.9-1, GpGp 1.0.0, ngspatial 1.2-2, and eCAR 0.1.2.

Set the thread limits in the shell before starting either analysis.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
```

## Reproduce the figures

Download the original study data and put both files in `real-data/data-raw/`:

- [Dowry_death_2001.Rdata](https://github.com/spatialstatisticsupna/REMC_confounding_article/blob/main/Data/Dowry_death_2001.Rdata) from Urdangarin et al.
- `defol_2013.Rdata` from the code supplement to [Dupont, Wood, and Augustin](https://doi.org/10.1111/biom.13656). The study archive is named `biom13656-sup-0002-suppmat.zip`.

The other four datasets are loaded from R packages: Scotland and Pennsylvania
from SpatialEpi, Slovenia from RASCO, and The Gambia from geoR.

From the repository root, run the fitting and plotting scripts:

```sh
(cd real-data && Rscript refit.R && Rscript reproduce_figures.R)
```

`refit.R` saves model outputs in `real-data/revision-artifacts/`.
`reproduce_figures.R` reads those outputs and writes the three PDFs and their
plotting data to `real-data/output/`.

## Reproduce the simulation tables

The simulation scripts generate their own data. The fitting functions are in
`simulation/R/models/`.

```sh
cd simulation
Rscript analysis/01_tune_hh_bsf.R
Rscript analysis/02_run_simulations.R final 500
Rscript analysis/03_summarise_simulations.R
```

The scripts save checkpoints and numerical tables in `simulation/results/simulation/`.
The full simulation took about 46 hours in the recorded run. For a smaller run,
use `Rscript analysis/02_run_simulations.R pilot 1` from `simulation/`.
Pilot outputs go to `simulation/results/pilot/`.
