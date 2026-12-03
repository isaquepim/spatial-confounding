# Define the model runs once so the fitting and figure scripts agree about
# which results to expect. HH and BSF use the separate four-chain script.
paper_model_runs <- function() {
  runs <- lapply(names(spconf_real_dataset_specs()), function(dataset) {
    methods <- spconf_real_methods(dataset, include_ineligible = FALSE)$id
    methods <- setdiff(methods, c("hh", "bsf"))
    data.frame(dataset = dataset, method = methods)
  })
  do.call(rbind, runs)
}

read_paper_fit_rows <- function(config, hh_bsf_dir) {
  runs <- paper_model_runs()
  model_files <- mapply(function(dataset, method) {
    spconf_run_paths(config, dataset, method)$result
  }, runs$dataset, runs$method, USE.NAMES = FALSE)

  grid <- hh_bsf_grid()
  chain_summaries <- file.path(hh_bsf_dir,
      sprintf("%s-%s-k%02d.rds", grid$dataset, grid$method, grid$n_basis))
  files <- c(model_files, chain_summaries)
  if (any(!file.exists(files))) {
    stop("Run Rscript refit.R before plotting. Missing fit results:\n",
         paste(files[!file.exists(files)], collapse = "\n"), call. = FALSE)
  }

  # Read the estimates and intervals produced by each fit. Some fits return a
  # row per sensitivity variant or frequency, so use the stored attempt ID
  # to match diagnostics to estimates rather than relying on row order.
  rows <- lapply(files, function(path) {
    fit <- readRDS(path)
    estimates <- fit$estimates
    diagnostics <- fit$diagnostics
    failed <- diagnostics$required & (is.na(diagnostics$passed) | !diagnostics$passed)
    displayed <- estimates$status %in% c("ok", "warning")
    if (any(displayed & estimates$attempt_id %in% diagnostics$attempt_id[failed])) {
      stop("A usable estimate has failed required diagnostics in ", path, call. = FALSE)
    }
    estimates$result_file <- path
    estimates
  })
  estimates <- dplyr::bind_rows(rows)
  if (anyDuplicated(estimates$attempt_id)) stop("Duplicate fitted estimate IDs.")
  estimates
}

select_hh_bsf_rows <- function(rows) {
  cells <- split(rows, interaction(rows$dataset_id, rows$method_id, drop = TRUE))
  selected <- lapply(cells, function(cell) {
    # Compare mixing on the exposure coefficient, using the smaller of bulk
    # and tail ESS. Prefer the smaller basis in a tie. A failed fit is omitted.
    passing <- cell[cell$status == "ok", , drop = FALSE]
    quality <- pmin(passing$ess_bulk, passing$ess_tail)
    ranked <- order(-quality, passing$attractive)
    passing[head(ranked, 1L), , drop = FALSE]
  })
  dplyr::bind_rows(selected)
}

paper_figure_rows <- function(estimates) {
  methods <- spconf_figure_methods()
  rows <- estimates[estimates$eligible & estimates$status %in% c("ok", "warning"), ]
  if (any(!is.finite(rows$estimate) | !is.finite(rows$lower) | !is.finite(rows$upper)) ||
      any(rows$lower > rows$upper) || any(rows$effect_scale != "link_per_exposure_sd") ||
      any(rows$interval_level != 0.95)) {
    stop("Invalid estimate, interval, or effect scale in saved fits.", call. = FALSE)
  }
  rows <- dplyr::left_join(rows, methods, by = "method_id")
  if (anyNA(rows$label)) stop("A fitted method has no figure label.")

  rows$interval_label <- ifelse(rows$interval_type == "confidence", "95% CI", "95% CrI")
  rows$display_label <- rows$label
  rows$variant_order <- 0L

  # Compare DSR using random folds and folds blocked by location.
  dsr <- rows$method_id == "dsr"
  spatial_folds <- grepl("blocked", rows$tuning_id[dsr])
  rows$display_label[dsr] <- ifelse(spatial_folds, "DSR (spatial folds)", "DSR (random folds)")
  rows$variant_order[dsr] <- ifelse(spatial_folds, 2L, 1L)
  advisory <- rows$status == "warning"
  rows$display_label[advisory] <- paste0(rows$display_label[advisory], " *")

  # The spectral figure uses the full fitted frequency path. The coefficient
  # panels show just the 25%, 50%, and 75% positions of that same grid.
  path <- rows[rows$method_id == "spectral_ecar", , drop = FALSE]
  path <- path[order(path$dataset_id, path$term, path$frequency_fraction), ]
  spectral_points <- spconf_spectral_display_points(path)

  hh_bsf <- rows$method_id %in% c("hh", "bsf")
  selected <- select_hh_bsf_rows(rows[hh_bsf, ])
  # The coefficient panels show the primary SPDE mesh and RASCO SPOCK graph.
  # Sensitivity fits using alternate meshes and graphs remain in the fit files.
  other <- rows[!hh_bsf & rows$method_id != "spectral_ecar" &
                  (rows$method_id != "spde" | rows$tuning_id == "mesh_primary") &
                  (rows$method_id != "spock" | rows$tuning_id == "projected_graph_primary"), ]
  main <- dplyr::bind_rows(other, selected, spectral_points)
  main <- main[order(main$dataset_id, main$term, main$order, main$variant_order), ]
  list(main = main, spectral = path)
}
