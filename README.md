# Spatial Confounding

Code for *Spatial Confounding: A review of concepts, challenges, and current approaches* (Statistics Surveys, SS159).

## Reproduce the figures and simulation tables

Install the two plotting packages in R:

```r
install.packages(c("ggplot2", "patchwork"), repos = "https://cloud.r-project.org")
```

From the repository root:

```sh
(cd real-data && Rscript reproduce_figures.R)
(cd simulation && Rscript reproduce_tables.R)
```

The three PDFs go to `real-data/output/` and the numeric tables go to
`simulation/output/`. The scripts use the estimates saved for the paper,
including the retained forestry DSR estimates. The plots were drawn with
R 4.4.3, ggplot2 3.5.1, patchwork 1.2.0, and the Cairo PDF device.

## Refit the models

Use R 4.4.3 and install the additional packages:

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("boot", "coda", "digest", "dplyr", "eCAR", "fmesher",
                   "geoR", "GpGp", "mgcv", "ngspatial", "posterior", "remotes",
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

```sh
(cd real-data && Rscript refit.R)
cd simulation
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
Rscript analysis/05_tune_hh_bsf.R
Rscript analysis/04_run_simulations.R final 500
Rscript analysis/06_summarise_final_simulations.R
```

Real-data refits go to `real-data/revision-artifacts/`. Data come from the
listed R packages and two original inputs downloaded from a pinned public
commit. The simulation saves checkpoints and tables under
`simulation/results/simulation/`. The full simulation took about 46 hours
in the recorded run. For a smaller run, use
`Rscript analysis/04_run_simulations.R pilot 1` from `simulation/`.
Pilot outputs are written to `simulation/results/pilot/`.

The figure script uses the published estimates on every run, including after
a refit, so readers can reproduce the paper and compare independently fitted
results with the published values.
