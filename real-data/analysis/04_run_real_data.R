#!/usr/bin/env Rscript

# Execute one restartable Route A real-data dataset/method cell.
# No default dataset or method is supplied: accidental all-method runs are not
# permitted. Use --profile smoke for implementation checks and --profile
# production only for evidence-grade settings.

parse_real_args <- function(args) {
  allowed <- c("--dataset", "--method", "--profile", "--run-id", "--force")
  values <- list(force = FALSE)
  index <- 1L
  while (index <= length(args)) {
    flag <- args[[index]]
    if (!(flag %in% allowed)) stop("Unknown argument: ", flag, call. = FALSE)
    if (flag == "--force") {
      values$force <- TRUE
      index <- index + 1L
      next
    }
    if (index == length(args)) stop("Missing value for ", flag, call. = FALSE)
    values[[substring(flag, 3L)]] <- args[[index + 1L]]
    index <- index + 2L
  }
  required <- c("dataset", "method", "profile", "run-id")
  missing <- required[!required %in% names(values)]
  if (length(missing)) {
    stop(
      "Required arguments: --dataset ID --method ID --profile smoke|production --run-id ID",
      call. = FALSE
    )
  }
  values
}

source("R/revision_config.R")
source("R/real_data_orchestrator.R")
spconf_load_real_analysis_code()

arguments <- parse_real_args(commandArgs(trailingOnly = TRUE))
profile <- match.arg(arguments$profile, c("smoke", "production"))
config <- spconf_config(run_id = arguments[["run-id"]], workers = 1L)
command <- paste(c("Rscript --vanilla analysis/04_run_real_data.R",
                   commandArgs(trailingOnly = TRUE)), collapse = " ")
result <- spconf_run_real_cell(
  dataset_id = arguments$dataset,
  method_id = arguments$method,
  config = config,
  controls = spconf_real_controls(profile),
  force = arguments$force,
  command = command
)
cat(sprintf(
  "%s %s: %s (%s) -> %s\n",
  arguments$dataset, arguments$method,
  paste(unique(result$attempts$status), collapse = ","),
  attr(result, "artifact_status"), attr(result, "artifact_path")
))
