# Build the six datasets used in the paper.
# This script is safe to source: it defines the builder without writing files.

build_paper_data <- function(root = getwd(), output_dir = "data") {
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  build_env <- new.env(parent = globalenv())
  sys.source(file.path(root, "R", "data_contract.R"), envir = build_env)
  sys.source(file.path(root, "R", "data_fetch.R"), envir = build_env)
  sys.source(file.path(root, "R", "data_prepare.R"), envir = build_env)

  output_path <- if (grepl("^(/|[A-Za-z]:[/\\\\])", output_dir)) {
    output_dir
  } else {
    file.path(root, output_dir)
  }
  dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
  # The other four datasets are loaded from R packages. Keep these two
  # original study files alongside this script before running the analysis.
  local_inputs <- file.path(root, "data-raw",
                            c("Dowry_death_2001.Rdata", "defol_2013.Rdata"))
  missing <- local_inputs[!file.exists(local_inputs)]
  if (length(missing)) {
    stop("Place the downloaded study data in data-raw/ first. Missing: ",
         paste(basename(missing), collapse = ", "), call. = FALSE)
  }
  builders <- list(
    scotland = function() build_env$build_scotland_lip_cancer(),
    slovenia = function() build_env$build_slovenia_stomach_cancer(),
    pennsylvania = function() build_env$build_pennLC(),
    dowry = function() build_env$build_dowry(local_inputs[[1L]]),
    forestry = function() build_env$build_forestry(local_inputs[[2L]]),
    gambia = function() build_env$build_gambia_aggregated()
  )

  paths <- vapply(names(builders), function(dataset_id) {
    result <- builders[[dataset_id]]()
    build_env$validate_spconf_dataset(result)
    path <- file.path(output_path, paste0(dataset_id, ".rds"))
    saveRDS(result, path, version = 2L, compress = "xz")
    path
  }, character(1L), USE.NAMES = TRUE)
  invisible(paths)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  root <- if (length(args)) args[[1L]] else getwd()
  paths <- build_paper_data(root)
  message("Built six canonical datasets in ", dirname(paths[[1L]]), ".")
}
