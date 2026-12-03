# Run from real-data/ with Rscript refit.R.
source("data-raw/fetch_datasets.R")
source("R/revision_config.R")
source("R/real_data_orchestrator.R")
source("published_estimates.R")

spconf_build_revision_data()
spconf_load_real_analysis_code()

config <- spconf_config(run_id = "paper", workers = 1L)
controls <- spconf_real_controls("production")
cases <- unique(published_estimates[c("dataset_id", "method_id")])
cases <- cases[!cases$method_id %in% c("hh", "bsf"), ]
for (i in seq_len(nrow(cases))) {
  case <- cases[i, ]
  message(case$dataset_id, " / ", case$method_id)
  result <- spconf_run_real_cell(case$dataset_id, case$method_id, config, controls)
  if (!any(result$estimates$status %in% c("ok", "warning"))) {
    stop("No usable estimate: ", case$dataset_id, " / ", case$method_id)
  }
}

# The published HH and BSF analyses used longer chains and a smaller proposal.
source("analysis/14_real_data_hh_bsf_mixing.R")
