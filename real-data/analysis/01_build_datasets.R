# analysis/01_build_datasets.R ---------------------------------------------
# Run this script once (or whenever you want to refresh the prepared data)
# to build all analysis-ready datasets in data/.
# ------------------------------------------------------------------------- #
source("data-raw/fetch_datasets.R")
paths <- spconf_build_revision_data(getwd())
message("Built canonical datasets: ", paste(names(paths), collapse = ", "), ".")
