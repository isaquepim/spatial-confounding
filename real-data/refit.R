# Run from real-data/ with Rscript refit.R.
source("data-raw/fetch_datasets.R")
source("R/revision_config.R")
source("R/real_data_orchestrator.R")
source("R/paper_analysis.R")

build_paper_data()
spconf_load_real_analysis_code()

config <- spconf_config(run_id = "paper", workers = 1L)
controls <- spconf_real_controls("production")
cases <- paper_model_runs()
for (i in seq_len(nrow(cases))) {
  case <- cases[i, ]
  message(case$dataset, " / ", case$method)
  result <- spconf_run_real_cell(case$dataset, case$method, config, controls)
  if (!any(result$estimates$status %in% c("ok", "warning"))) {
    stop("No usable estimate: ", case$dataset, " / ", case$method)
  }
}

# The published HH and BSF analyses used longer chains and a smaller proposal.
source("analysis/03_fit_hh_bsf.R")
refit_hh_bsf()
