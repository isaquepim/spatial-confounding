# Build the six canonical empirical datasets selected for the Route A review.
# This script is safe to source: it defines the builder without writing files.

# The original inputs are already available in the public repository history.
spconf_fetch_paper_inputs <- function(raw_dir) {
  base <- paste0("https://raw.githubusercontent.com/isaquepim/spatial-confounding/",
                 "282bb811ba427cca42cadba610e624a7bd8ece54/data-raw/")
  hashes <- c(
    "Dowry_death_2001.Rdata" = "5f659b3fb93628b89485609d7a252f96b52e44e95e972d12d082439dbd7bfe97",
    "defol_2013.Rdata" = "3d08e984ca0c4b86d29dab1c057ba7b49c26024b27fcef6497ae48375e6612de"
  )
  dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
  sha256 <- function(path) digest::digest(file = path, algo = "sha256")
  for (name in names(hashes)) {
    path <- file.path(raw_dir, name)
    if (!file.exists(path)) {
      temp <- tempfile(tmpdir = raw_dir)
      tryCatch({
        download.file(paste0(base, name), temp, mode = "wb", quiet = TRUE)
        if (sha256(temp) != hashes[[name]]) stop("Invalid checksum: ", name)
        if (!file.rename(temp, path)) stop("Could not save ", path)
      }, finally = unlink(temp))
    }
    if (sha256(path) != hashes[[name]]) stop("Invalid checksum: ", path)
  }
}

spconf_build_revision_data <- function(root = getwd(), output_dir = "data") {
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
  spconf_fetch_paper_inputs(file.path(root, "data-raw"))
  builders <- list(
    scotland = function() build_env$build_scotland_lip_cancer(),
    slovenia = function() build_env$build_slovenia_stomach_cancer(),
    pennsylvania = function() build_env$build_pennLC(),
    dowry = function() build_env$build_dowry(file.path(root, "data-raw", "Dowry_death_2001.Rdata")),
    forestry = function() build_env$build_forestry(file.path(root, "data-raw", "defol_2013.Rdata")),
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
  paths <- spconf_build_revision_data(root)
  message("Built six canonical datasets in ", dirname(paths[[1L]]), ".")
}
