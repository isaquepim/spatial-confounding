# analysis/01_build_datasets.R ---------------------------------------------
# Run this script once (or whenever you want to refresh the prepared data)
# to build all analysis-ready datasets in data/.
# ------------------------------------------------------------------------- #
library(dplyr)

source("data-raw/fetch_datasets.R")

message("All datasets built and saved into 'data/'.")
