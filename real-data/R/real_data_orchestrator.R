# Registry-driven orchestration for Route A real-data analyses (RUN-04--RUN-09).
#
# This module defines functions only. Sourcing it never fits a model. Each call
# to spconf_run_real_cell() handles exactly one dataset/method cell and writes a
# compact result contract, so expensive cells can be restarted independently.

.spconf_real_source <- function(path, envir = parent.frame()) {
  if (!file.exists(path)) stop("Required source file is absent: ", path, call. = FALSE)
  sys.source(path, envir = envir)
}

spconf_load_real_analysis_code <- function(root = spconf_project_root(),
                                           envir = .GlobalEnv) {
  files <- c(
    "R/data_contract.R", "R/data_prepare.R", "R/scientific_contract.R",
    "R/models/model_registry.R", "R/result_contract.R",
    "R/models/spatial_diagnostics.R", "R/models/spatial_plus_utils.R",
    "R/models/continuous_gam_models.R", "R/models/continuous_spde_inla.R",
    "R/models/dsr.R",
    "R/models/discrete_glm_ngspatial.R", "R/models/discrete_inla_models.R",
    "R/models/discrete_spectral_models.R", "R/models/discrete_models.R"
  )
  for (path in file.path(root, files)) .spconf_real_source(path, envir)
  invisible(files)
}

spconf_real_dataset_specs <- function() {
  list(
    scotland = list(task_id = "RUN-04", response = "Y", exposures = "X",
                    coords = NULL, offset = "E", trials = NULL),
    slovenia = list(task_id = "RUN-05", response = "Y", exposures = "X",
                    coords = NULL, offset = "E", trials = NULL),
    pennsylvania = list(task_id = "RUN-06", response = "Y", exposures = "X",
                        coords = NULL, offset = "E", trials = NULL),
    dowry = list(task_id = "RUN-07", response = "Y", exposures = "X",
                 coords = NULL, offset = "E", trials = NULL),
    forestry = list(task_id = "RUN-08", response = "ratio",
                    exposures = c("age", "tmin_may_yl0"),
                    coords = c("x_scaled", "y_scaled"), offset = NULL,
                    trials = NULL),
    gambia = list(task_id = "RUN-09", response = "positive",
                  exposures = c("netuse", "green"),
                  coords = c("x_scaled", "y_scaled"), offset = NULL,
                  trials = "total")
  )
}

.spconf_real_scalar_choice <- function(x, choices, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !(x %in% choices)) {
    stop(sprintf("'%s' must be one of: %s.", name, paste(choices, collapse = ", ")),
         call. = FALSE)
  }
  x
}

.spconf_real_named_controls <- function(x, allowed, method_id) {
  if (!is.list(x) || (length(x) && (is.null(names(x)) || any(!nzchar(names(x)))))) {
    stop(sprintf("Controls for '%s' must be a named list.", method_id), call. = FALSE)
  }
  unknown <- setdiff(names(x), allowed)
  if (length(unknown)) {
    stop(sprintf("Unsupported controls for '%s': %s.", method_id,
                 paste(unknown, collapse = ", ")), call. = FALSE)
  }
  x
}

spconf_real_controls <- function(profile = c("production", "smoke")) {
  profile <- match.arg(profile)
  smoke <- identical(profile, "smoke")
  list(
    profile = profile,
    k_sp = if (smoke) 10L else 30L,
    spatial_plus_k = if (smoke) c(5L, 10L) else c(5L, 10L, 20L, 30L),
    spatial_plus_uncertainty = if (smoke) "conditional" else "parametric_bootstrap",
    spatial_plus_bootstrap_reps = if (smoke) 0L else 499L,
    spatial_plus_bootstrap_min_success = 0.9,
    hh_bsf_grid = if (smoke) 5L else c(5L, 10L, 20L),
    hh_bsf_mcmc = if (smoke) list(minit = 100L, maxit = 200L, verbose = FALSE,
                                  parallel = FALSE) else
      list(minit = 10000L, maxit = 50000L, verbose = FALSE, parallel = FALSE),
    moran_nsim = if (smoke) 19L else 999L,
    stan = if (smoke) {
      list(chains = 4L, parallel_chains = 2L, iter_warmup = 50L,
           iter_sampling = 50L, refresh = 0L, max_dense_n = 400L)
    } else {
      list(chains = 4L, parallel_chains = 2L, iter_warmup = 1000L,
           iter_sampling = 1000L, refresh = 100L, max_dense_n = 400L)
    },
    spde_grid = if (smoke) {
      list(
        list(tuning_id = "mesh_primary", max_edge_fraction = c(0.10, 0.20),
             cutoff_fraction = 1 / 30),
        list(tuning_id = "mesh_coarse", max_edge_fraction = c(0.15, 0.30),
             cutoff_fraction = 0.04)
      )
    } else {
      list(
        list(tuning_id = "mesh_primary", max_edge_fraction = c(0.10, 0.20),
             cutoff_fraction = 1 / 30),
        list(tuning_id = "mesh_coarse", max_edge_fraction = c(0.15, 0.30),
             cutoff_fraction = 0.04),
        list(tuning_id = "mesh_refined", max_edge_fraction = c(0.075, 0.15),
             cutoff_fraction = 0.025)
      )
    },
    spde_priors = list(
      prior_range_fraction = 0.20,
      prior_range_probability = 0.50,
      prior_sigma = 1,
      prior_sigma_probability = 0.01
    ),
    spock_grid = list(list(
      tuning_id = "projected_graph_primary",
      design = "intercept_plus_standardized_exposure",
      geometry_neighbor_rule = "polygon contiguity inherited from canonical graph",
      transformation = "RASCO::spock"
    )),
    spock_sensitivity_limitation = paste(
      "RASCO::spock exposes no graph-construction tuning parameter in the",
      "installed API. The prespecified symmetrized projected-centroid 4-NN",
      "graph is therefore fitted as an explicit sensitivity using the same",
      "Poisson-Besag likelihood; it is not a universal validity criterion."
    ),
    dsr = list(
      grid = if (smoke) {
        list(
          list(tuning_id = "random_k02_primary_2rep", k_folds = 2L,
               fold_type = "random", repetitions = 2L, role = "primary",
               seed_offset = 0L, parallel_repetitions = 2L),
          list(tuning_id = "blocked_k02_sensitivity", k_folds = 2L,
               fold_type = "blocked", repetitions = 1L, role = "sensitivity",
               seed_offset = 104729L, parallel_repetitions = 1L)
        )
      } else {
        list(
          list(tuning_id = "random_k05_primary_11rep", k_folds = 5L,
               fold_type = "random", repetitions = 11L, role = "primary",
               seed_offset = 0L, parallel_repetitions = 4L),
          list(tuning_id = "blocked_k05_sensitivity", k_folds = 5L,
               fold_type = "blocked", repetitions = 1L, role = "sensitivity",
               seed_offset = 104729L, parallel_repetitions = 1L)
        )
      },
      nuisance_control = if (smoke) list(m_seq = 5L, max_iter = 5L) else
        list(m_seq = 60L, max_iter = 50L),
      retain_nuisance_fits = FALSE
    )
  )
}

.spconf_real_validate_grid <- function(grid, fields, label) {
  if (!is.list(grid) || !length(grid) ||
      !all(vapply(grid, function(item) {
        is.list(item) && all(fields %in% names(item)) &&
          is.character(item$tuning_id) && length(item$tuning_id) == 1L &&
          !is.na(item$tuning_id) && nzchar(item$tuning_id)
      }, logical(1L)))) {
    stop(sprintf("'%s' must be a non-empty list of named tuning specifications.",
                 label), call. = FALSE)
  }
  ids <- vapply(grid, `[[`, character(1L), "tuning_id")
  if (anyDuplicated(ids)) stop("Duplicate tuning IDs in '", label, "'.", call. = FALSE)
  invisible(grid)
}

.spconf_real_validate_sensitivity_controls <- function(controls) {
  .spconf_real_validate_grid(
    controls$spde_grid,
    c("tuning_id", "max_edge_fraction", "cutoff_fraction"), "spde_grid"
  )
  valid_spde <- vapply(controls$spde_grid, function(item) {
    is.numeric(item$max_edge_fraction) && length(item$max_edge_fraction) == 2L &&
      all(is.finite(item$max_edge_fraction)) &&
      all(item$max_edge_fraction > 0) &&
      item$max_edge_fraction[[1L]] <= item$max_edge_fraction[[2L]] &&
      is.numeric(item$cutoff_fraction) && length(item$cutoff_fraction) == 1L &&
      is.finite(item$cutoff_fraction) && item$cutoff_fraction > 0
  }, logical(1L))
  if (!all(valid_spde)) stop("SPDE mesh sensitivity controls are invalid.", call. = FALSE)
  prior_names <- c("prior_range_fraction", "prior_range_probability",
                   "prior_sigma", "prior_sigma_probability")
  if (!is.list(controls$spde_priors) ||
      !identical(sort(names(controls$spde_priors)), sort(prior_names)) ||
      !all(vapply(controls$spde_priors, function(value) {
        is.numeric(value) && length(value) == 1L && is.finite(value) && value > 0
      }, logical(1L))) || controls$spde_priors$prior_range_probability >= 1 ||
      controls$spde_priors$prior_sigma_probability >= 1) {
    stop("SPDE PC-prior sensitivity controls are invalid.", call. = FALSE)
  }
  .spconf_real_validate_grid(
    controls$spock_grid,
    c("tuning_id", "design", "geometry_neighbor_rule", "transformation"),
    "spock_grid"
  )
  if (length(controls$spock_grid) != 1L ||
      !is.character(controls$spock_sensitivity_limitation) ||
      length(controls$spock_sensitivity_limitation) != 1L ||
      !nzchar(controls$spock_sensitivity_limitation)) {
    stop("SPOCK controls must retain one primary graph and its API limitation.",
         call. = FALSE)
  }
  .spconf_real_validate_grid(
    controls$dsr$grid,
    c("tuning_id", "k_folds", "fold_type", "repetitions", "role",
      "seed_offset"), "dsr_grid"
  )
  valid_dsr <- vapply(controls$dsr$grid, function(item) {
    is.numeric(item$k_folds) && length(item$k_folds) == 1L &&
      item$k_folds >= 2 && item$k_folds == as.integer(item$k_folds) &&
      item$fold_type %in% c("blocked", "random") &&
      is.numeric(item$repetitions) && length(item$repetitions) == 1L &&
      item$repetitions >= 1 && item$repetitions == as.integer(item$repetitions) &&
      item$role %in% c("primary", "sensitivity") &&
      is.numeric(item$seed_offset) && length(item$seed_offset) == 1L &&
      is.finite(item$seed_offset) && item$seed_offset >= 0
  }, logical(1L))
  if (!all(valid_dsr)) stop("DSR fold sensitivity controls are invalid.", call. = FALSE)
  dsr_roles <- vapply(controls$dsr$grid, `[[`, character(1L), "role")
  if (sum(dsr_roles == "primary") != 1L || sum(dsr_roles == "sensitivity") != 1L) {
    stop("DSR controls must contain exactly one primary and one sensitivity split.",
         call. = FALSE)
  }
  primary <- controls$dsr$grid[[which(dsr_roles == "primary")[[1L]]]]
  sensitivity <- controls$dsr$grid[[which(dsr_roles == "sensitivity")[[1L]]]]
  if (!identical(primary$fold_type, "random") ||
      !identical(sensitivity$fold_type, "blocked")) {
    stop("DSR primary must be random folds and its sensitivity must be blocked folds.",
         call. = FALSE)
  }
  invisible(controls)
}

spconf_real_methods <- function(dataset_id, include_ineligible = TRUE,
                                contract = spconf_scientific_contract(),
                                registry = spconf_model_registry()) {
  .spconf_real_scalar_choice(dataset_id, names(contract$datasets), "dataset_id")
  resolved <- do.call(rbind, lapply(registry$id, function(method_id) {
    resolve_spconf_method(dataset_id, method_id, contract, registry)
  }))
  rownames(resolved) <- NULL
  if (!isTRUE(include_ineligible)) resolved <- resolved[resolved$available, , drop = FALSE]
  resolved
}

.spconf_real_load_dataset <- function(dataset_id, root, data_object = NULL) {
  object <- if (is.null(data_object)) {
    path <- file.path(root, "data", paste0(dataset_id, ".rds"))
    if (!file.exists(path)) {
      stop("Canonical dataset is absent: ", path,
           ". Run analysis/01_build_datasets.R first.", call. = FALSE)
    }
    readRDS(path)
  } else data_object
  validate_spconf_dataset(object)
  if (!identical(object$metadata$dataset_id, dataset_id)) {
    stop("Dataset object identity does not match the requested dataset.", call. = FALSE)
  }
  object
}

.spconf_real_prepare_data <- function(dataset_id, object, spec) {
  dat <- object$df_data
  ids <- as.character(dat$observation_id)
  family_name <- spconf_scientific_contract()$datasets[[dataset_id]]$family
  family <- switch(family_name, gaussian = stats::gaussian(),
                   binomial = stats::binomial(), poisson = stats::poisson())
  if (family_name == "poisson") {
    .spconf_validate_integer_counts(dat[[spec$response]], spec$response)
    .spconf_validate_offset(dat[[spec$offset]], spec$offset)
  }
  if (family_name == "binomial") {
    .spconf_validate_trials(dat[[spec$response]], dat[[spec$trials]],
                            spec$response, spec$trials)
    # Model wrappers consume a binomial proportion plus integer trial weights.
    # The original successes and trials remain unchanged in the canonical data.
    dat$.spconf_binomial_proportion <- dat[[spec$response]] / dat[[spec$trials]]
  }
  if (!all(vapply(c(spec$response, spec$exposures, spec$coords), function(name) {
    is.numeric(dat[[name]]) && length(dat[[name]]) == nrow(dat) &&
      all(is.finite(dat[[name]]))
  }, logical(1L)))) stop("Real-data analysis variables must be complete and finite.", call. = FALSE)
  # Some upstream uses of scale() retain a one-dimensional matrix attribute.
  # Model and diagnostic interfaces require aligned numeric vectors; normalize
  # only the analysis copy and leave the canonical source object unchanged.
  numeric_columns <- unique(c(
    spec$response, spec$exposures, spec$coords, spec$offset, spec$trials
  ))
  numeric_columns <- numeric_columns[
    !is.na(numeric_columns) & numeric_columns %in% names(dat)
  ]
  for (name in numeric_columns) dat[[name]] <- as.numeric(dat[[name]])

  spatial <- NULL
  if (family_name == "poisson") {
    projected <- prepare_areal_analysis_geometry(dat, dataset_id)
    centroid <- compute_centroid_coords(projected)
    projected$.spconf_centroid_x <- centroid[, 1L]
    projected$.spconf_centroid_y <- centroid[, 2L]
    provenance <- attr(projected, "analysis_geometry_provenance")
    spatial <- list(
      W = object$W, ids = ids, data = projected,
      coords = c(".spconf_centroid_x", ".spconf_centroid_y"),
      coordinate_units = sf::st_crs(projected)$units_gdal,
      crs = sf::st_crs(projected)$input,
      crs_epsg = sf::st_crs(projected)$epsg,
      provenance = provenance,
      graph = validate_spatial_graph(object$W, ids, require_binary = TRUE,
                                     require_named_order = TRUE)
    )
    dat <- projected
  } else {
    coordinate_matrix <- as.matrix(dat[, spec$coords, drop = FALSE])
    spatial <- list(
      coords = spec$coords,
      coordinate_matrix = coordinate_matrix,
      coordinate_hash = spconf_hash_object(list(ids = ids, coordinates = coordinate_matrix)),
      coordinate_units = "dimensionless standardized source axes",
      crs = NA_character_, crs_epsg = NA_integer_,
      provenance = object$metadata$spatial$coordinates
    )
  }
  list(dat = dat, ids = ids, family = family, family_name = family_name,
       spatial = spatial)
}

.spconf_real_attempt_id <- function(dataset_id, method_id, term, tuning_id = NULL) {
  paste(c(dataset_id, method_id, term, tuning_id), collapse = "::")
}

.spconf_real_diag <- function(method_id, attempt_id, diagnostic, passed = TRUE,
                              required = TRUE, value = NA_character_,
                              threshold = NA_character_, detail) {
  spconf_diagnostic(method_id, diagnostic, passed, required, value, threshold,
                    detail, attempt_id)
}

.spconf_real_failed_attempts <- function(dataset_id, method_id, target, terms,
                                          effect_scale, reason) {
  lapply(terms, function(term) spconf_result_failed(
    dataset_id, method_id, target, term, effect_scale, reason,
    attempt_id = .spconf_real_attempt_id(dataset_id, method_id, term)
  ))
}

.spconf_real_ineligible_attempts <- function(dataset_id, method_id, target, terms,
                                              effect_scale, reason) {
  lapply(terms, function(term) spconf_result_ineligible(
    dataset_id, method_id, target, term, effect_scale, reason,
    attempt_id = .spconf_real_attempt_id(dataset_id, method_id, term)
  ))
}

.spconf_real_wald_attempt <- function(dataset_id, method_id, target, term,
                                      effect_scale, estimate, std_error,
                                      interval_type, interval_method,
                                      extra_diagnostics = NULL, status = "ok",
                                      reason = NA_character_, tuning_id = NULL,
                                      ...) {
  attempt_id <- .spconf_real_attempt_id(dataset_id, method_id, term, tuning_id)
  z <- stats::qnorm(0.975)
  diagnostics <- rbind(
    .spconf_real_diag(method_id, attempt_id, "finite_interval",
      passed = all(is.finite(c(estimate, std_error))) && std_error >= 0,
      value = paste(signif(c(estimate, std_error), 8), collapse = ","),
      threshold = "finite estimate and nonnegative standard error",
      detail = "The named coefficient and its uncertainty must be finite."),
    extra_diagnostics
  )
  constructor <- if (identical(status, "warning")) spconf_result_warning else spconf_result_ok
  arguments <- list(dataset_id, method_id, target, term, effect_scale,
                    estimate, std_error, estimate - z * std_error,
                    estimate + z * std_error, 0.95, interval_type,
                    interval_method, diagnostics, attempt_id = attempt_id)
  if (identical(status, "warning")) arguments$reason <- reason
  if (!is.null(tuning_id)) arguments$tuning_id <- tuning_id
  arguments <- c(arguments, list(...))
  do.call(constructor, arguments)
}

.spconf_real_interval_attempt <- function(dataset_id, method_id, target, term,
                                           effect_scale, estimate, std_error,
                                           lower, upper, interval_type,
                                           interval_method, diagnostics,
                                           status = "ok", reason = NA_character_,
                                           tuning_id = NULL, ...) {
  attempt_id <- .spconf_real_attempt_id(dataset_id, method_id, term, tuning_id)
  diagnostics$attempt_id <- attempt_id
  constructor <- switch(status, ok = spconf_result_ok,
                        warning = spconf_result_warning,
                        stop("Unsupported active result status.", call. = FALSE))
  arguments <- list(dataset_id, method_id, target, term, effect_scale,
                    estimate, std_error, lower, upper, 0.95, interval_type,
                    interval_method, diagnostics, attempt_id = attempt_id)
  if (identical(status, "warning")) arguments$reason <- reason
  if (!is.null(tuning_id)) arguments$tuning_id <- tuning_id
  do.call(constructor, c(arguments, list(...)))
}

.spconf_real_term_extras <- function(object, term, estimate, lower, upper) {
  scaling <- object$metadata$scaling[[term]]
  if (is.null(scaling) || !is.finite(scaling$scale) || scaling$scale <= 0) return(list())
  list(
    original_unit_estimate = estimate / scaling$scale,
    original_unit_lower = lower / scaling$scale,
    original_unit_upper = upper / scaling$scale,
    original_unit = scaling$source_variable
  )
}

.spconf_real_fit_diagnostics <- function(method_id, attempt_id, fit,
                                          family_name, spatial = NULL) {
  rows <- list(.spconf_real_diag(
    method_id, attempt_id, "fit_returned", !is.null(fit), TRUE,
    value = !is.null(fit), threshold = TRUE,
    detail = "The backend must return a non-null fitted model."
  ))
  if (inherits(fit, c("glm", "lm", "gam"))) {
    converged <- if (!is.null(fit$converged)) isTRUE(fit$converged) else TRUE
    rows[[length(rows) + 1L]] <- .spconf_real_diag(
      method_id, attempt_id, "optimizer_converged", converged, TRUE,
      value = converged, threshold = TRUE,
      detail = "The frequentist model must report successful fitting."
    )
    leverage <- tryCatch(stats::hatvalues(fit), error = function(error) numeric())
    if (length(leverage)) rows[[length(rows) + 1L]] <- .spconf_real_diag(
      method_id, attempt_id, "maximum_leverage", all(is.finite(leverage)), FALSE,
      value = max(leverage), threshold = "descriptive",
      detail = "Maximum diagonal leverage from the fitted frequentist model."
    )
    if (family_name %in% c("poisson", "binomial") && is.finite(fit$df.residual) &&
        fit$df.residual > 0) {
      dispersion <- sum(stats::residuals(fit, type = "pearson")^2) / fit$df.residual
      rows[[length(rows) + 1L]] <- .spconf_real_diag(
        method_id, attempt_id, "pearson_dispersion", is.finite(dispersion), FALSE,
        value = dispersion, threshold = "descriptive",
        detail = "Pearson residual sum of squares divided by residual degrees of freedom."
      )
    }
    if (!is.null(spatial$W)) {
      residual <- stats::residuals(fit, type = if (family_name == "poisson") "pearson" else "response")
      moran <- moran_i_diagnostic(residual, spatial$W, spatial$ids)
      rows[[length(rows) + 1L]] <- .spconf_real_diag(
        method_id, attempt_id, "residual_moran_i", identical(moran$status, "ok"),
        required = FALSE,
        value = if (identical(moran$status, "ok")) moran$moran_i else NA,
        threshold = "descriptive; no pass/fail cutoff",
        detail = if (identical(moran$status, "ok")) {
          "Moran's I of model residuals on the canonical graph; descriptive only."
        } else moran$reason
      )
    }
  }
  do.call(rbind, rows)
}

.spconf_real_point_exposure_diagnostics <- function(method_id, attempt_id,
                                                     prepared, object, term) {
  diagnostic <- location_only_exposure_diagnostics(
    object$df_data[[term]], prepared$spatial$coordinate_matrix,
    method = "gam", k = min(10L, nrow(object$df_data) - 1L)
  )
  if (!identical(diagnostic$status, "ok")) {
    return(.spconf_real_diag(
      method_id, attempt_id, "residual_exposure_information", FALSE, FALSE,
      value = NA, threshold = "descriptive",
      detail = diagnostic$reason
    ))
  }
  .spconf_real_diag(
    method_id, attempt_id, "residual_exposure_information", TRUE, FALSE,
    value = diagnostic$information$effective_information_fraction,
    threshold = "descriptive; no universal cutoff",
    detail = paste(
      "Fraction of standardized exposure sum of squares remaining after a",
      "location-only thin-plate GAM; descriptive, not causal positivity."
    )
  )
}

.spconf_real_glm_attempts <- function(result, dataset_id, method_id, target,
                                       terms, family_name, spatial, object,
                                       coefficient_terms = terms,
                                       interval_method = "Wald confidence interval",
                                       warning_reason = NULL) {
  fit <- result$fit
  coefficient_table <- if (inherits(fit, "gam")) summary(fit)$p.table else
    summary(fit)$coefficients
  lapply(seq_along(terms), function(index) {
    term <- terms[[index]]
    coefficient_term <- coefficient_terms[[index]]
    estimate <- unname(stats::coef(fit)[coefficient_term])
    std_error <- unname(coefficient_table[coefficient_term, "Std. Error"])
    z <- stats::qnorm(0.975)
    lower <- estimate - z * std_error
    upper <- estimate + z * std_error
    attempt_id <- .spconf_real_attempt_id(dataset_id, method_id, term)
    diagnostics <- .spconf_real_fit_diagnostics(
      method_id, attempt_id, fit, family_name, spatial
    )
    if (is.null(spatial$W)) diagnostics <- rbind(
      diagnostics,
      .spconf_real_point_exposure_diagnostics(
        method_id, attempt_id,
        list(spatial = spatial), object, term
      )
    )
    extras <- .spconf_real_term_extras(object, term, estimate, lower, upper)
    status <- if (is.null(warning_reason)) "ok" else "warning"
    do.call(.spconf_real_interval_attempt, c(list(
      dataset_id, method_id, target, term, "link_per_exposure_sd",
      estimate, std_error, lower, upper, "confidence", interval_method,
      diagnostics, status = status,
      reason = if (is.null(warning_reason)) NA_character_ else warning_reason
    ), extras))
  })
}

.spconf_real_fit_point <- function(dataset_id, method_id, prepared, object,
                                    spec, controls, seed) {
  dat <- prepared$dat
  response <- if (prepared$family_name == "binomial") {
    ".spconf_binomial_proportion"
  } else spec$response
  weights <- if (prepared$family_name == "binomial") dat[[spec$trials]] else NULL
  terms <- spec$exposures
  family <- prepared$family
  common <- list(dat = dat, response = response, covariates = terms,
                 family = family)

  if (method_id == "ns_point") {
    result <- do.call(fit_model_ns_glm, c(common, list(weights = weights)))
    return(list(attempts = .spconf_real_glm_attempts(
      result, dataset_id, method_id, "nonspatial_projection", terms,
      prepared$family_name, prepared$spatial, object), fit = result,
      details = list(formula = paste(response, "~", paste(terms, collapse = " + ")))))
  }
  if (method_id == "sp_gam") {
    result <- do.call(fit_model_spatial_gam, c(common, list(
      coords = spec$coords, k_sp = controls$k_sp, method_gam = "REML",
      weights = weights)))
    return(list(attempts = .spconf_real_glm_attempts(
      result, dataset_id, method_id, "beta", terms, prepared$family_name,
      prepared$spatial, object, interval_method = "mgcv approximate Wald interval"),
      fit = result, details = list(k_sp = controls$k_sp, method = "REML")))
  }
  if (method_id == "spatial_plus_point") {
    result <- do.call(fit_model_spatial_plus, c(common, list(
      coords = spec$coords, method_gam = "REML", weights = weights,
      k_candidates = controls$spatial_plus_k,
      uncertainty = controls$spatial_plus_uncertainty,
      bootstrap_reps = max(2L, controls$spatial_plus_bootstrap_reps),
      bootstrap_seed = seed,
      bootstrap_min_success = controls$spatial_plus_bootstrap_min_success)))
    attempts <- as_spconf_attempts_spatial_plus_point(
      result, dataset_id, "link_per_exposure_sd"
    )
    attempts <- lapply(attempts, function(attempt) {
      term <- attempt$estimates$term[[1L]]
      extras <- .spconf_real_term_extras(
        object, term, attempt$estimates$estimate,
        attempt$estimates$lower, attempt$estimates$upper
      )
      for (name in names(extras)) attempt$estimates[[name]] <- extras[[name]]
      attempt
    })
    return(list(attempts = attempts, fit = result,
                details = list(tuning_rule = result$tuning_rule,
                               tuning_path = result$tuning_path,
                               uncertainty_policy = result$uncertainty_policy,
                               bootstrap = result$bootstrap)))
  }
  if (method_id == "gsem") {
    residuals <- fit_model_spatial_plus(
      dat, response, terms, spec$coords, family, method_gam = "REML",
      weights = weights, k_candidates = controls$spatial_plus_k
    )
    result <- fit_model_gsem(dat, response, family, "REML", residuals)
    attempts <- .spconf_real_glm_attempts(
      result, dataset_id, method_id, "beta_pl", terms, prepared$family_name,
      prepared$spatial, object, coefficient_terms = result$resid_names,
      interval_method = "linear-model Wald confidence interval",
      warning_reason = "gSEM is not cross-fitted and its interval does not correct for nuisance estimation."
    )
    return(list(attempts = attempts, fit = result,
                details = list(nuisance_tuning = residuals$tuning_path)))
  }
  if (method_id == "rsr_gam") {
    fit <- fit_rsr_gam(dat, response, terms, spec$coords, controls$k_sp,
                       family, weights, "REML")
    result <- list(fit = fit)
    return(list(attempts = .spconf_real_glm_attempts(
      result, dataset_id, method_id, "delta", terms, prepared$family_name,
      prepared$spatial, object, interval_method = "mgcv approximate Wald interval"),
      fit = result, details = attr(fit, "rsr_projection")))
  }
  if (method_id == "spde") {
    fits <- vector("list", length(controls$spde_grid))
    names(fits) <- vapply(controls$spde_grid, `[[`, character(1L), "tuning_id")
    attempts <- unlist(lapply(seq_along(controls$spde_grid), function(index) {
      mesh_control <- controls$spde_grid[[index]]
      tuning_id <- mesh_control$tuning_id
      arguments <- c(list(
        dat = dat, response = response, covariates = terms,
        coords = spec$coords, family = family, weights.trial = weights,
        max_edge_fraction = mesh_control$max_edge_fraction,
        cutoff_fraction = mesh_control$cutoff_fraction,
        num_threads = "1:1"
      ), controls$spde_priors)
      result <- tryCatch(do.call(fit_model_spde, arguments), error = identity)
      fits[[index]] <<- if (inherits(result, "error")) NULL else result
      if (inherits(result, "error")) {
        return(lapply(terms, function(term) spconf_result_failed(
          dataset_id, method_id, "beta", term, "link_per_exposure_sd",
          conditionMessage(result),
          attempt_id = .spconf_real_attempt_id(
            dataset_id, method_id, term, tuning_id
          ),
          tuning_id = tuning_id,
          max_edge_inner = mesh_control$max_edge_fraction[[1L]],
          max_edge_outer = mesh_control$max_edge_fraction[[2L]],
          cutoff_fraction = mesh_control$cutoff_fraction
        )))
      }
      if (is.null(result$fit)) stop("INLA SPDE returned a null fit.", call. = FALSE)
      lapply(terms, function(term) {
        summary <- result$fit$summary.fixed[term, , drop = FALSE]
        estimate <- summary[1L, "mean"]
        sd <- summary[1L, "sd"]
        lower <- summary[1L, "0.025quant"]
        upper <- summary[1L, "0.975quant"]
        attempt_id <- .spconf_real_attempt_id(
          dataset_id, method_id, term, tuning_id
        )
        diagnostics <- rbind(
          .spconf_real_diag(method_id, attempt_id, "inla_ok",
            isTRUE(result$fit$ok), TRUE, result$fit$ok, TRUE,
            "INLA must report a successful fit for every mesh."),
          .spconf_real_diag(method_id, attempt_id, "finite_marginal",
            all(is.finite(c(estimate, sd, lower, upper))), TRUE,
            value = "fixed-effect marginal", threshold = "finite",
            detail = "INLA fixed-effect summaries must be finite."),
          .spconf_real_diag(method_id, attempt_id, "mesh_vertices", TRUE, FALSE,
            result$diagnostics$mesh_vertices, "descriptive",
            "Number of vertices in this independently rebuilt SPDE mesh."),
          .spconf_real_diag(method_id, attempt_id, "cpo_failures",
            is.na(result$diagnostics$cpo_failures) ||
              result$diagnostics$cpo_failures == 0, FALSE,
            result$diagnostics$cpo_failures, "0 preferred",
            "Number of nonzero INLA CPO failure flags for this mesh."),
          .spconf_real_diag(method_id, attempt_id, "pc_priors_retained", TRUE,
            TRUE, paste(unlist(controls$spde_priors), collapse = ","),
            "identical across mesh grid",
            "Range and marginal-SD PC priors are held fixed across mesh sensitivity fits.")
        )
        extras <- c(
          .spconf_real_term_extras(object, term, estimate, lower, upper),
          list(max_edge_inner = mesh_control$max_edge_fraction[[1L]],
               max_edge_outer = mesh_control$max_edge_fraction[[2L]],
               cutoff_fraction = mesh_control$cutoff_fraction,
               mesh_vertices = result$diagnostics$mesh_vertices)
        )
        do.call(.spconf_real_interval_attempt, c(list(
          dataset_id, method_id, "beta", term, "link_per_exposure_sd",
          estimate, sd, lower, upper, "credible_approx_marginal",
          "INLA marginal quantiles", diagnostics, tuning_id = tuning_id
        ), extras))
      })
    }), recursive = FALSE)
    return(list(
      attempts = attempts, fit = fits,
      details = list(mesh_grid = controls$spde_grid,
                     pc_priors = controls$spde_priors,
                     sensitivity_rule = paste(
                       "Prespecified coarse, primary, and refined meshes;",
                       "no outcome-based mesh selection."
                     ))
    ))
  }
  if (method_id == "rsr_stan") {
    null <- fit_model_ns_glm(dat, response, terms, family, weights)$fit
    stan_controls <- .spconf_real_named_controls(
      controls$stan,
      c("chains", "parallel_chains", "iter_warmup", "iter_sampling",
        "adapt_delta", "max_treedepth", "refresh", "max_dense_n"), method_id)
    result <- do.call(fit_model_rsr, c(list(
      dat = dat, response = response, covariates = terms, coords = spec$coords,
      family = family, weights.trial = weights,
      binomial_response = if (prepared$family_name == "binomial") "proportion" else NULL,
      m_null = null, seed = seed
    ), stan_controls))
    attempts <- lapply(terms, function(term) {
      draws <- result$beta_draws[, match(term, result$X_rsr_names)]
      estimate <- mean(draws)
      sd <- stats::sd(draws)
      interval <- stats::quantile(draws, c(0.025, 0.975), names = FALSE)
      attempt_id <- .spconf_real_attempt_id(dataset_id, method_id, term)
      diagnostic <- result$diagnostics
      diagnostics <- do.call(rbind, lapply(seq_len(nrow(diagnostic)), function(i) {
        row <- diagnostic[i, ]
        .spconf_real_diag(method_id, attempt_id, row$diagnostic, row$passed,
                          row$required, row$value, row$threshold, row$detail)
      }))
      do.call(.spconf_real_interval_attempt, c(list(
        dataset_id, method_id, "delta", term, "link_per_exposure_sd",
        estimate, sd, interval[1L], interval[2L], "credible_equal_tail",
        "Stan posterior equal-tail quantiles", diagnostics,
        status = if (isTRUE(result$diagnostics_passed)) "ok" else "warning",
        reason = "Stan fit failed one or more required HMC diagnostics."
      ), .spconf_real_term_extras(object, term, estimate, interval[1L], interval[2L])))
    })
    return(list(attempts = attempts, fit = result, details = result$metadata))
  }
  if (method_id == "dsr") {
    dsr_controls <- .spconf_real_named_controls(
      controls$dsr, c("grid", "nuisance_control", "retain_nuisance_fits"),
      method_id)
    fits <- vector("list", length(dsr_controls$grid))
    names(fits) <- vapply(dsr_controls$grid, `[[`, character(1L), "tuning_id")
    attempts <- unlist(lapply(seq_along(dsr_controls$grid), function(index) {
      split <- dsr_controls$grid[[index]]
      tuning_id <- split$tuning_id
      split_seed <- as.integer(max(1, (
        as.double(seed) + as.double(split$seed_offset)
      ) %% .Machine$integer.max))
      result <- tryCatch(do.call(fit_model_dsr_repeated, list(
        dat = dat, response = spec$response, exposures = terms,
        coords = spec$coords, observation_ids = prepared$ids,
        k_folds = as.integer(split$k_folds),
        primary_fold_type = split$fold_type,
        repetitions = as.integer(split$repetitions), seed = split_seed,
        parallel_repetitions = as.integer(split$parallel_repetitions %||% 1L),
        include_blocked_sensitivity = FALSE,
        standardize_exposures = FALSE,
        nuisance_control = dsr_controls$nuisance_control,
        retain_nuisance_fits = dsr_controls$retain_nuisance_fits
      )), error = identity)
      fits[[index]] <<- if (inherits(result, "error")) NULL else result
      if (inherits(result, "error")) {
        return(lapply(terms, function(term) spconf_result_failed(
          dataset_id, method_id, "beta_pl", term, "link_per_exposure_sd",
          conditionMessage(result),
          attempt_id = .spconf_real_attempt_id(
            dataset_id, method_id, term, tuning_id
          ),
          tuning_id = tuning_id, fold_type = split$fold_type,
          k_folds = as.integer(split$k_folds), split_seed = split_seed,
          repetitions = as.integer(split$repetitions), role = split$role
        )))
      }
      lapply(seq_len(nrow(result$estimates)), function(i) {
        row <- result$estimates[i, ]
        term <- row$term
        attempt_id <- .spconf_real_attempt_id(
          dataset_id, method_id, term, tuning_id
        )
        fraction <- result$diagnostics$residual_exposure_fraction[[term]]
        residual_sd <- result$diagnostics$residual_exposure_sd[[term]]
        fold_n <- as.integer(result$diagnostics$fold_n)
        diagnostics <- rbind(
          .spconf_real_diag(method_id, attempt_id, "moment_condition", TRUE,
            FALSE, result$diagnostics$moment_condition, "descriptive",
            "Condition number of the cross-fitted residual-exposure moment matrix."),
          .spconf_real_diag(method_id, attempt_id,
            "residual_exposure_fraction", is.finite(fraction) && fraction > 0,
            TRUE, fraction, "> 0",
            "DSR requires residual exposure information after nuisance fitting."),
          .spconf_real_diag(method_id, attempt_id, "residual_exposure_sd",
            is.finite(residual_sd) && residual_sd > 0, TRUE, residual_sd, "> 0",
            "Out-of-fold residual exposure must retain nonzero empirical variation."),
          .spconf_real_diag(method_id, attempt_id, "fold_count",
            length(fold_n) == split$k_folds, TRUE, length(fold_n),
            as.character(split$k_folds),
            "Every prespecified fold must contribute held-out predictions."),
          .spconf_real_diag(method_id, attempt_id, "fold_size_range", TRUE,
            FALSE, paste(range(fold_n), collapse = "--"), "descriptive",
            "Minimum and maximum held-out fold sizes."),
          .spconf_real_diag(method_id, attempt_id, "fold_assignment_hash", TRUE,
            FALSE, spconf_hash_object(result$fold_assignments), "recorded",
            "Hash of canonical IDs, fold type, split seed, and assignments.")
        )
        extras <- c(
          .spconf_real_term_extras(
            object, term, row$estimate, row$lower, row$upper
          ),
          {
            nuisance <- result$metadata$nuisance %||% list()
            scalar_text <- function(value) {
              if (is.null(value) || !length(value)) NA_character_ else
                as.character(value[[1L]])
            }
            repeat_table <- result$diagnostics$repeat_table
            if (is.null(repeat_table)) repeat_table <- data.frame()
            list(
              repeat_seed_values = paste(result$metadata$split_seeds %||% integer(),
                                         collapse = ","),
              repeat_statuses = paste(repeat_table$status %||% character(),
                                      collapse = ","),
              repeat_warnings = paste(
                na.omit(c(repeat_table$warnings %||% character(),
                          repeat_table$reason %||% character())),
                collapse = "; "
              ),
              nuisance_learner = scalar_text(nuisance$learner),
              nuisance_covariance = scalar_text(nuisance$covfun_name),
              nuisance_hyperparameter_fitting =
                scalar_text(nuisance$hyperparameter_fitting),
              variance_aggregation = scalar_text(result$metadata$aggregation)
            )
          },
          list(fold_type = split$fold_type,
               k_folds = as.integer(split$k_folds), split_seed = split_seed,
               repetitions = as.integer(split$repetitions), role = split$role,
               attempted_repetitions = result$diagnostics$attempted_repetitions,
               successful_repetitions = result$diagnostics$successful_repetitions,
               failed_repetitions = result$diagnostics$failed_repetitions,
               warning_repetitions = result$diagnostics$warning_repetitions,
               residual_exposure_fraction = fraction,
               residual_exposure_sd = residual_sd)
        )
        do.call(.spconf_real_interval_attempt, c(list(
          dataset_id, method_id, "beta_pl", term, "link_per_exposure_sd",
          row$estimate, row$std_error, row$lower, row$upper,
          row$interval_type, row$interval_method, diagnostics,
          tuning_id = tuning_id
        ), extras))
      })
    }), recursive = FALSE)
    primary_index <- which(vapply(
      dsr_controls$grid, function(item) identical(item$role, "primary"),
      logical(1L)
    ))
    if (length(primary_index) != 1L) {
      stop("DSR controls must declare exactly one primary split.", call. = FALSE)
    }
    primary_dsr <- dsr_controls$grid[[primary_index[[1L]]]]
    return(list(
      attempts = attempts, fit = fits,
      details = list(
        split_grid = dsr_controls$grid,
        nuisance_control = dsr_controls$nuisance_control,
        retain_nuisance_fits = dsr_controls$retain_nuisance_fits,
        primary_fold_type = primary_dsr$fold_type,
        primary_k_folds = as.integer(primary_dsr$k_folds),
        primary_repetitions = as.integer(primary_dsr$repetitions),
        aggregation = paste0(
          "primary ", primary_dsr$fold_type, " K=", primary_dsr$k_folds,
          " marginal median point and marginal median sandwich variance;",
          " blocked K=", primary_dsr$k_folds, " sensitivity"
        ),
        sensitivity_rule = paste(
          "Completely random K=5 folds are primary and repeated 11 times with",
          "deterministic seeds. Blocked K=5 is a prespecified split sensitivity;",
          "no result-based split selection."
        )
      )
    ))
  }
  stop("No point-model dispatch exists for registered method: ", method_id,
       call. = FALSE)
}

.spconf_real_areal_diagnostics <- function(method_id, attempt_id, prepared,
                                            fit = NULL) {
  graph <- prepared$spatial$graph
  exposure_moran <- moran_i_diagnostic(
    prepared$dat$X, prepared$spatial$W, prepared$spatial$ids
  )
  rate_moran <- moran_i_diagnostic(
    prepared$dat$Y / prepared$dat$E, prepared$spatial$W, prepared$spatial$ids
  )
  rows <- list(
    .spconf_real_diag(method_id, attempt_id, "graph_order_verified",
      isTRUE(graph$order_verified), TRUE, graph$order_status,
      "verified_dimnames", "Graph IDs must match canonical observation order."),
    .spconf_real_diag(method_id, attempt_id, "graph_components_recorded",
      is.finite(graph$n_components), TRUE, graph$n_components, ">= 1",
      "Connected components and islands are retained, not silently repaired."),
    .spconf_real_diag(method_id, attempt_id, "exposure_moran_i",
      identical(exposure_moran$status, "ok"), FALSE,
      if (identical(exposure_moran$status, "ok")) exposure_moran$moran_i else NA,
      "descriptive; no pass/fail cutoff",
      "Moran's I for the standardized focal exposure on the canonical graph."),
    .spconf_real_diag(method_id, attempt_id, "crude_rate_moran_i",
      identical(rate_moran$status, "ok"), FALSE,
      if (identical(rate_moran$status, "ok")) rate_moran$moran_i else NA,
      "descriptive; no pass/fail cutoff",
      "Moran's I for the observed-to-expected crude rate on the canonical graph.")
  )
  if (!is.null(fit)) rows[[length(rows) + 1L]] <-
    .spconf_real_fit_diagnostics(method_id, attempt_id, fit, "poisson",
                                 prepared$spatial)
  do.call(rbind, rows)
}

.spconf_real_graph_sensitivity <- function(original_W, projected_W, exposure,
                                             ids, basis_size = NULL) {
  original <- validate_spatial_graph(original_W, ids, require_binary = TRUE)
  projected <- validate_spatial_graph(projected_W, ids, require_binary = TRUE)
  normalized_laplacian <- function(graph) {
    degree <- rowSums(graph$W > 0)
    inverse_root <- ifelse(degree > 0, 1 / sqrt(degree), 0)
    diag(nrow(graph$W)) - (inverse_root * graph$W) *
      rep(inverse_root, each = nrow(graph$W))
  }
  spectral_summary <- function(graph) {
    normalized_eig <- eigen(normalized_laplacian(graph), symmetric = TRUE)
    order_index <- order(normalized_eig$values)
    values <- normalized_eig$values[order_index]
    # SPOCK's INLA Besag term is defined by the intrinsic precision
    # Q = D - W.  Use its non-null eigenvectors for O_X rather than borrowing
    # the normalized-Laplacian eigenvectors used for the separate spectral
    # distance diagnostic.
    precision <- diag(rowSums(graph$W > 0)) - graph$W
    basis_eig <- eigen(precision, symmetric = TRUE)
    basis_order <- order(basis_eig$values)
    basis_values <- basis_eig$values[basis_order]
    basis_vectors <- basis_eig$vectors[, basis_order, drop = FALSE]
    eligible <- which(basis_values > sqrt(.Machine$double.eps))
    keep <- if (is.null(basis_size)) {
      eligible
    } else {
      if (length(basis_size) != 1L || !is.numeric(basis_size) ||
          !is.finite(basis_size) || basis_size < 1L ||
          basis_size != as.integer(basis_size)) {
        stop("'basis_size' must be NULL or a positive integer.", call. = FALSE)
      }
      head(eligible, min(as.integer(basis_size), length(eligible)))
    }
    overlap <- if (length(keep)) {
      exposure_basis_overlap(exposure, basis_vectors[, keep, drop = FALSE])
    } else {
      list(status = "not_applicable", overlap_r2 = NA_real_)
    }
    list(values = values, overlap = overlap, retained = length(keep),
         basis_type = "non-null eigenvectors of intrinsic Besag precision Q = D - W")
  }
  original_spectrum <- spectral_summary(original)
  projected_spectrum <- spectral_summary(projected)
  comparison <- compare_spatial_graphs(original$W, projected$W, ids, ids)
  degree_difference <- projected$degree - original$degree
  list(
    edge_jaccard = comparison$edge_jaccard,
    shared_edges = comparison$shared_edges,
    union_edges = comparison$union_edges,
    original_graph_hash = original$graph_hash,
    projected_graph_hash = projected$graph_hash,
    original_graph_hash_algorithm = original$hash_algorithm,
    projected_graph_hash_algorithm = projected$hash_algorithm,
    original_graph_hash_input = original$hash_input,
    projected_graph_hash_input = projected$hash_input,
    original_edges = original$n_edges,
    projected_edges = projected$n_edges,
    original_components = original$n_components,
    projected_components = projected$n_components,
    degree_rmse = sqrt(mean(degree_difference^2)),
    degree_max_absolute_difference = max(abs(degree_difference)),
    normalized_laplacian_spectral_l2 = sqrt(mean(
      (original_spectrum$values - projected_spectrum$values)^2
    )),
    exposure_overlap_original = original_spectrum$overlap$overlap_r2,
    exposure_overlap_projected = projected_spectrum$overlap$overlap_r2,
    exposure_overlap_difference = projected_spectrum$overlap$overlap_r2 -
      original_spectrum$overlap$overlap_r2,
    exposure_basis_size = c(original = original_spectrum$retained,
                            projected = projected_spectrum$retained),
    exposure_basis_type = c(original = original_spectrum$basis_type,
                             projected = projected_spectrum$basis_type),
    formulas = spconf_graph_diagnostic_formulas()
  )
}

.spconf_real_fit_areal <- function(dataset_id, method_id, prepared, object,
                                    spec, controls, seed, graph_dir) {
  dat <- prepared$dat
  E <- dat[[spec$offset]]
  W <- prepared$spatial$W
  term <- spec$exposures[[1L]]
  target <- resolve_spconf_method(dataset_id, method_id)$target

  if (method_id == "ns_areal") {
    result <- fit_model_ns_poisson(dat, E, spec$response, term)
    return(list(attempts = .spconf_real_glm_attempts(
      result, dataset_id, method_id, target, term, "poisson",
      prepared$spatial, object, interval_method = "Poisson GLM Wald confidence interval"),
      fit = result, details = list(offset = "log(E)")))
  }
  if (method_id == "bym") {
    result <- fit_model_bym(dat, E, W, spec$response, term, num_threads = "1:1")
    summary <- result$fit$summary.fixed[term, , drop = FALSE]
    attempt_id <- .spconf_real_attempt_id(dataset_id, method_id, term)
    diagnostics <- rbind(
      .spconf_real_areal_diagnostics(method_id, attempt_id, prepared),
      .spconf_real_diag(method_id, attempt_id, "inla_ok", isTRUE(result$fit$ok),
        TRUE, result$fit$ok, TRUE, "INLA must report a successful BYM fit."),
      .spconf_real_diag(method_id, attempt_id, "scaled_constrained_graph",
        isTRUE(result$specification$graph_scaled) &&
          isTRUE(result$specification$sum_to_zero), TRUE,
        value = "scaled and constrained", threshold = "scaled and constrained",
        detail = "The BYM spatial component uses scaling and a sum-to-zero constraint.")
    )
    attempt <- do.call(.spconf_real_interval_attempt, c(list(
      dataset_id, method_id, target, term, "link_per_exposure_sd",
      summary[1L, "mean"], summary[1L, "sd"], summary[1L, "0.025quant"],
      summary[1L, "0.975quant"], "credible_approx_marginal",
      "INLA marginal quantiles", diagnostics
    ), .spconf_real_term_extras(object, term, summary[1L, "mean"],
                                summary[1L, "0.025quant"], summary[1L, "0.975quant"])))
    return(list(attempts = list(attempt), fit = result,
                details = result$specification))
  }
  if (method_id %in% c("hh", "bsf")) {
    mcmc_controls <- .spconf_real_named_controls(
      controls$hh_bsf_mcmc,
      c("alpha", "tol", "minit", "maxit", "tune", "hyper", "verbose",
        "parallel", "repulsive"), method_id)
    fitter <- if (method_id == "hh") fit_model_hh else fit_model_bsf
    result <- do.call(fitter, c(list(
      df_data = dat, E = E, W = W, attractive_grid = controls$hh_bsf_grid,
      outcome = spec$response, covariate = term, seed = seed
    ), mcmc_controls))
    attempts <- lapply(result$results, function(grid_result) {
      tuning_id <- grid_result$tuning_id
      attempt_id <- .spconf_real_attempt_id(dataset_id, method_id, term, tuning_id)
      if (identical(grid_result$status, "failed")) {
        return(spconf_result_failed(
          dataset_id, method_id, target, term, "link_per_exposure_sd",
          grid_result$error %||% "ngspatial fit failed a required diagnostic.",
          attempt_id = attempt_id, tuning_id = tuning_id,
          attractive = grid_result$attractive,
          repulsive = grid_result$repulsive
        ))
      }
      diagnostics <- rbind(
        .spconf_real_areal_diagnostics(method_id, attempt_id, prepared),
        do.call(rbind, lapply(seq_len(nrow(grid_result$diagnostics)), function(i) {
          row <- grid_result$diagnostics[i, ]
          .spconf_real_diag(method_id, attempt_id, row$diagnostic, row$passed,
                            row$required, row$value, row$threshold, row$detail)
        }))
      )
      extras <- c(.spconf_real_term_extras(
        object, term, grid_result$beta, grid_result$q025, grid_result$q975
      ), list(tuning_id = tuning_id, attractive = grid_result$attractive,
              repulsive = grid_result$repulsive))
      do.call(.spconf_real_interval_attempt, c(list(
        dataset_id, method_id, target, term, "link_per_exposure_sd",
        grid_result$beta, grid_result$posterior_sd, grid_result$q025,
        grid_result$q975, grid_result$interval_type,
        grid_result$interval_method, diagnostics,
        status = if (identical(grid_result$status, "warning")) "warning" else "ok",
        reason = if (length(grid_result$warnings))
          paste(unique(grid_result$warnings), collapse = "; ") else NA_character_,
        tuning_id = tuning_id
      ), extras[setdiff(names(extras), "tuning_id")]))
    })
    return(list(attempts = attempts, fit = result,
                details = list(grid = result$grid,
                               tuning_rule = result$tuning_rule)))
  }
  if (method_id == "spock") {
    graph_control <- controls$spock_grid[[1L]]
    tuning_id <- graph_control$tuning_id
    result <- fit_model_spock(
      dat, E, W, dataset_id, prepared$ids,
      prepared$spatial$coordinate_units, spec$response, term, graph_dir
    )
    summary <- result$fit$summary.fixed[term, , drop = FALSE]
    comparison <- .spconf_real_graph_sensitivity(
      W, result$graph$W, dat[[term]], prepared$ids
    )
    # The RASCO graph is the primary SPOCK analysis.  A symmetrized projected-
    # centroid 4-NN graph is retained as a prespecified refitted sensitivity
    # with its own hash and diagnostics; it is never conflated with the primary
    # package graph.
    centroid_4nn <- result$graph$diagnostics$original_vs_projected_centroid_4nn
    centroid_4nn_graph <- result$graph$diagnostics$projected_centroid_4nn
    if (is.null(centroid_4nn) || is.null(centroid_4nn_graph)) {
      stop("SPOCK graph did not retain the projected-centroid 4-NN sensitivity.",
           call. = FALSE)
    }
    centroid_4nn_audit <- .spconf_real_graph_sensitivity(
      W, centroid_4nn_graph$W, dat[[term]], prepared$ids
    )
    attempt_id <- .spconf_real_attempt_id(
      dataset_id, method_id, term, tuning_id
    )
    diagnostics <- rbind(
      .spconf_real_areal_diagnostics(method_id, attempt_id, prepared),
      .spconf_real_diag(method_id, attempt_id, "inla_ok", isTRUE(result$fit$ok),
        TRUE, result$fit$ok, TRUE, "INLA must report a successful SPOCK fit."),
      .spconf_real_diag(method_id, attempt_id, "projected_graph_hash_recorded",
        nzchar(result$graph$provenance$projected_graph_hash), TRUE,
        result$graph$provenance$projected_graph_hash, "non-empty hash",
        "Every dataset-specific projected graph is rebuilt and hashed."),
      .spconf_real_diag(method_id, attempt_id, "edge_jaccard", TRUE, FALSE,
        comparison$edge_jaccard, "descriptive",
        "Jaccard similarity between original and projected graph edges."),
      .spconf_real_diag(method_id, attempt_id, "degree_rmse", TRUE, FALSE,
        comparison$degree_rmse, "descriptive",
        "Root mean squared node-degree change after SPOCK projection."),
      .spconf_real_diag(method_id, attempt_id,
        "degree_max_absolute_difference", TRUE, FALSE,
        comparison$degree_max_absolute_difference, "descriptive",
        "Largest absolute node-degree change after SPOCK projection."),
      .spconf_real_diag(method_id, attempt_id,
        "normalized_laplacian_spectral_l2", TRUE, FALSE,
        comparison$normalized_laplacian_spectral_l2, "descriptive",
        "Root mean squared change in the complete normalized-Laplacian spectrum."),
      .spconf_real_diag(method_id, attempt_id,
        "exposure_overlap_original", TRUE, FALSE,
        comparison$exposure_overlap_original, "descriptive",
        "Exposure R-squared in the original graph's first ten non-null Laplacian eigenvectors."),
      .spconf_real_diag(method_id, attempt_id,
        "exposure_overlap_projected", TRUE, FALSE,
        comparison$exposure_overlap_projected, "descriptive",
        "Exposure R-squared in the projected graph's first ten non-null Laplacian eigenvectors."),
      .spconf_real_diag(method_id, attempt_id,
        "centroid_4nn_edge_jaccard", TRUE, FALSE,
        centroid_4nn_audit$edge_jaccard, "descriptive",
        "Edge Jaccard for the original graph and symmetrized projected-centroid 4-NN graph."),
      .spconf_real_diag(method_id, attempt_id,
        "centroid_4nn_graph_hash_recorded", nzchar(centroid_4nn_graph$graph_hash), TRUE,
        centroid_4nn_graph$graph_hash, "non-empty hash",
        "The prespecified projected-centroid 4-NN graph is hashed independently."),
      .spconf_real_diag(method_id, attempt_id,
        "graph_sensitivity_api_limitation", TRUE, FALSE,
        "primary package graph plus refitted 4-NN sensitivity", "recorded",
        controls$spock_sensitivity_limitation
      )
    )
    extras <- c(
      .spconf_real_term_extras(
        object, term, summary[1L, "mean"], summary[1L, "0.025quant"],
        summary[1L, "0.975quant"]
      ),
      list(original_graph_hash = comparison$original_graph_hash,
           projected_graph_hash = comparison$projected_graph_hash,
           edge_jaccard = comparison$edge_jaccard,
           degree_rmse = comparison$degree_rmse,
           normalized_laplacian_spectral_l2 =
             comparison$normalized_laplacian_spectral_l2,
           exposure_overlap_original = comparison$exposure_overlap_original,
           exposure_overlap_projected = comparison$exposure_overlap_projected,
           centroid_4nn_graph_hash = centroid_4nn_graph$graph_hash,
           centroid_4nn_coordinate_hash = centroid_4nn_graph$construction$coordinate_hash,
           centroid_4nn_edge_jaccard = centroid_4nn_audit$edge_jaccard,
           centroid_4nn_shared_edges = centroid_4nn_audit$shared_edges,
           centroid_4nn_union_edges = centroid_4nn_audit$union_edges,
           graph_diagnostic_formulas = paste(
             unname(spconf_graph_diagnostic_formulas()), collapse = " | "
           ))
    )
    attempt <- do.call(.spconf_real_interval_attempt, c(list(
      dataset_id, method_id, target, term, "link_per_exposure_sd",
      summary[1L, "mean"], summary[1L, "sd"], summary[1L, "0.025quant"],
      summary[1L, "0.975quant"], "credible_approx_marginal",
      "INLA marginal quantiles", diagnostics, tuning_id = tuning_id
    ), extras))
    attempts <- list(attempt)
    sensitivity_attempt <- NULL
    if (!is.null(result$sensitivity)) {
      sensitivity <- result$sensitivity
      sensitivity_tuning_id <- "projected_centroid_4nn"
      sensitivity_attempt_id <- .spconf_real_attempt_id(
        dataset_id, method_id, term, sensitivity_tuning_id
      )
      sensitivity_summary <- sensitivity$fit$summary.fixed[term, , drop = FALSE]
      sensitivity_diagnostics <- rbind(
        .spconf_real_areal_diagnostics(
          method_id, sensitivity_attempt_id, prepared, sensitivity$fit
        ),
        .spconf_real_diag(method_id, sensitivity_attempt_id, "inla_ok",
          isTRUE(sensitivity$fit$ok), TRUE, sensitivity$fit$ok, TRUE,
          "INLA must report a successful projected-centroid 4-NN sensitivity fit."),
        .spconf_real_diag(method_id, sensitivity_attempt_id,
          "projected_centroid_4nn_graph_hash_recorded",
          nzchar(sensitivity$graph$graph_hash), TRUE,
          sensitivity$graph$graph_hash, "non-empty hash",
          "The prespecified 4-NN sensitivity graph is rebuilt and hashed."),
        .spconf_real_diag(method_id, sensitivity_attempt_id,
          "centroid_4nn_edge_jaccard", TRUE, FALSE,
          centroid_4nn_audit$edge_jaccard, "descriptive",
          "Jaccard similarity between original and projected-centroid 4-NN graph edges."),
        .spconf_real_diag(method_id, sensitivity_attempt_id,
          "centroid_4nn_degree_rmse", TRUE, FALSE,
          centroid_4nn_audit$degree_rmse, "descriptive",
          "Root mean squared node-degree change for the 4-NN graph."),
        .spconf_real_diag(method_id, sensitivity_attempt_id,
          "centroid_4nn_exposure_overlap_original", TRUE, FALSE,
          centroid_4nn_audit$exposure_overlap_original, "descriptive",
          "Residual exposure overlap in the original graph basis."),
        .spconf_real_diag(method_id, sensitivity_attempt_id,
          "centroid_4nn_exposure_overlap_projected", TRUE, FALSE,
          centroid_4nn_audit$exposure_overlap_projected, "descriptive",
          "Residual exposure overlap in the projected-centroid 4-NN graph basis."),
        .spconf_real_diag(method_id, sensitivity_attempt_id,
          "graph_sensitivity_type", TRUE, TRUE,
          "refit", "prespecified symmetrized projected-centroid 4-NN graph",
          "The graph-construction sensitivity refits the same Poisson-Besag model with the alternate graph." )
      )
      sensitivity_extras <- c(
        .spconf_real_term_extras(
          object, term, sensitivity$beta, sensitivity$q025, sensitivity$q975
        ),
        list(
          tuning_id = sensitivity_tuning_id,
          original_graph_hash = comparison$original_graph_hash,
          projected_graph_hash = sensitivity$graph$graph_hash,
          edge_jaccard = centroid_4nn_audit$edge_jaccard,
          degree_rmse = centroid_4nn_audit$degree_rmse,
          normalized_laplacian_spectral_l2 = centroid_4nn_audit$normalized_laplacian_spectral_l2,
          exposure_overlap_original = centroid_4nn_audit$exposure_overlap_original,
          exposure_overlap_projected = centroid_4nn_audit$exposure_overlap_projected,
          centroid_4nn_graph_hash = sensitivity$graph$graph_hash,
          centroid_4nn_coordinate_hash = sensitivity$graph$construction$coordinate_hash,
          graph_diagnostic_formulas = paste(
            unname(spconf_graph_diagnostic_formulas()), collapse = " | "
          )
        )
      )
      sensitivity_attempt <- do.call(.spconf_real_interval_attempt, c(list(
        dataset_id, method_id, target, term, "link_per_exposure_sd",
        sensitivity_summary[1L, "mean"], sensitivity_summary[1L, "sd"],
        sensitivity_summary[1L, "0.025quant"], sensitivity_summary[1L, "0.975quant"],
        "credible_approx_marginal", "INLA marginal quantiles",
        sensitivity_diagnostics, tuning_id = sensitivity_tuning_id
      ), sensitivity_extras[setdiff(names(sensitivity_extras), "tuning_id")]))
      attempts[[length(attempts) + 1L]] <- sensitivity_attempt
    }
    return(list(attempts = attempts, fit = result,
                details = list(graph = result$graph$provenance,
                               graph_control = graph_control,
                               comparison = comparison,
                               centroid_4nn = list(
                                 graph_hash = centroid_4nn_graph$graph_hash,
                                 graph_hash_algorithm = centroid_4nn_graph$hash_algorithm,
                                 graph_hash_input = centroid_4nn_graph$hash_input,
                                 coordinate_hash = centroid_4nn_graph$construction$coordinate_hash,
                                 n_edges = centroid_4nn_graph$n_edges,
                                 n_components = centroid_4nn_graph$n_components,
                                 n_islands = centroid_4nn_graph$n_islands,
                                 comparison = centroid_4nn_audit,
                                 formulas = centroid_4nn_graph$formulas,
                                 sensitivity_status = if (is.null(result$sensitivity))
                                   "not_fitted" else "refit",
                                 sensitivity_fit_status = if (is.null(result$sensitivity))
                                   "not_run" else result$sensitivity$status,
                                 sensitivity_graph_file = if (is.null(result$sensitivity))
                                   NA_character_ else result$sensitivity$graph_file,
                                 sensitivity_graph_file_hash = if (is.null(result$sensitivity))
                                   NA_character_ else result$sensitivity$graph_file_hash
                               ),
                               sensitivity_limitation =
                                 controls$spock_sensitivity_limitation,
                               sensitivity_refit = !is.null(result$sensitivity))))
  }
  if (method_id == "spatial_plus_areal") {
    requested_k_candidates <- controls$spatial_plus_k
    valid_k_candidates <- requested_k_candidates[
      requested_k_candidates >= 5L &
        requested_k_candidates <= floor(nrow(dat) / 2L)
    ]
    if (!length(valid_k_candidates)) {
      stop("Spatial+ has no valid candidate basis dimension for this areal sample.",
           call. = FALSE)
    }
    result <- fit_model_spatial_plus_poisson(
      dat, E, prepared$spatial$coords, spec$response, term,
      k_candidates = valid_k_candidates, method_gam = "REML",
      uncertainty = controls$spatial_plus_uncertainty,
      bootstrap_reps = max(2L, controls$spatial_plus_bootstrap_reps),
      bootstrap_seed = seed
    )
    result$requested_k_candidates <- requested_k_candidates
    result$omitted_k_candidates <- setdiff(
      requested_k_candidates, valid_k_candidates
    )
    attempt <- as_spconf_attempt_spatial_plus_poisson(result, dataset_id, term,
                                                       "link_per_exposure_sd")
    extras <- .spconf_real_term_extras(
      object, term, attempt$estimates$estimate, attempt$estimates$lower,
      attempt$estimates$upper
    )
    for (name in names(extras)) attempt$estimates[[name]] <- extras[[name]]
    return(list(attempts = list(attempt), fit = result,
                details = list(tuning_path = result$tuning_path,
                  requested_k_candidates = result$requested_k_candidates,
                  omitted_k_candidates = result$omitted_k_candidates,
                  uncertainty_policy = result$uncertainty_policy,
                  residual_exposure = result$residual_exposure)))
  }
  if (method_id == "moran_ef") {
    result <- fit_model_me(dat, E, W, spec$response, term,
                           nsim = controls$moran_nsim, selection_seed = seed)
    fit <- result$fit
    estimate <- result$beta
    sd <- summary(fit)$coefficients[term, "Std. Error"]
    attempt_id <- .spconf_real_attempt_id(dataset_id, method_id, term)
    diagnostics <- rbind(
      .spconf_real_areal_diagnostics(method_id, attempt_id, prepared, fit),
      .spconf_real_diag(method_id, attempt_id, "poisson_basis_selection",
        identical(result$selection_family, "poisson") &&
          identical(result$selection_offset, "log(E)"), TRUE,
        paste(result$selection_family, result$selection_offset),
        "poisson log(E)", "Moran basis selection must use the analysis count family and offset."),
      .spconf_real_diag(method_id, attempt_id, "selected_eigenvectors", TRUE,
        FALSE, length(result$selected_eigenvectors), "descriptive",
        "Number of Moran eigenvectors selected; zero is an explicit valid selection outcome.")
    )
    attempt <- do.call(.spconf_real_interval_attempt, c(list(
      dataset_id, method_id, target, term, "link_per_exposure_sd", estimate,
      sd, result$q025, result$q975, "confidence",
      "Poisson GLM Wald interval conditional on Moran basis selection", diagnostics
    ), .spconf_real_term_extras(object, term, estimate, result$q025, result$q975)))
    return(list(attempts = list(attempt), fit = result,
                details = list(selection_status = result$selection_status,
                  selected_eigenvectors = result$selected_eigenvectors,
                  selection_seed = result$selection_seed)))
  }
  if (method_id == "spectral_ecar") {
    result <- fit_model_spectral(dat, E, W, spec$response, term, "1:1")
    path <- result$estimates
    # Graph and Moran summaries are identical for every omega. Compute them
    # once so retaining a long spectral path does not repeat O(n^2) checks.
    base_diagnostics <- .spconf_real_areal_diagnostics(
      method_id, "spectral-base", prepared
    )
    attempts <- lapply(seq_len(nrow(path)), function(i) {
      row <- path[i, ]
      tuning_id <- sprintf("omega_%04d", i)
      attempt_id <- .spconf_real_attempt_id(dataset_id, method_id, term, tuning_id)
      diagnostics <- base_diagnostics
      diagnostics$attempt_id <- attempt_id
      diagnostics <- rbind(
        diagnostics,
        .spconf_real_diag(method_id, attempt_id, "complete_spectral_path",
          nrow(path) >= 2L && !is.unsorted(path$omega), TRUE, nrow(path), ">= 2",
          "The complete ordered omega path is retained rather than selected points.")
      )
      extras <- c(.spconf_real_term_extras(
        object, term, row$estimate, row$lower, row$upper
      ), list(tuning_id = tuning_id, omega = row$omega,
              frequency_fraction = row$frequency_fraction))
      do.call(.spconf_real_interval_attempt, c(list(
        dataset_id, method_id, target, term, "link_per_exposure_sd",
        row$estimate, row$std_error, row$lower, row$upper,
        row$interval_type, row$interval_method, diagnostics,
        tuning_id = tuning_id
      ), extras[setdiff(names(extras), "tuning_id")]))
    })
    return(list(attempts = attempts, fit = result,
                details = list(path_length = nrow(path), omega = path$omega)))
  }
  stop("No areal-model dispatch exists for registered method: ", method_id,
       call. = FALSE)
}

`%||%` <- function(x, y) if (is.null(x) || !length(x) || is.na(x[[1L]])) y else x

.spconf_real_package_versions <- function(package_field) {
  package_field <- as.character(package_field)
  package_field <- package_field[!is.na(package_field) & nzchar(package_field)]
  packages <- if (length(package_field)) {
    unique(unlist(strsplit(package_field, "[|]")))
  } else character()
  packages <- packages[!is.na(packages) & nzchar(packages)]
  versions <- vapply(packages, function(package) {
    if (requireNamespace(package, quietly = TRUE))
      as.character(utils::packageVersion(package)) else NA_character_
  }, character(1L))
  as.list(c(R = R.version.string, versions))
}

.spconf_real_metadata <- function(dataset_id, resolution, object, prepared,
                                   spec, controls, seed, runtime_seconds,
                                   warnings, command, details, root) {
  registry_row <- resolution[1L, , drop = FALSE]
  source_description <- object$metadata$source
  spatial_hash <- if (!is.null(prepared$spatial$graph)) {
    object$metadata$spatial$graph$graph_hash
  } else prepared$spatial$coordinate_hash
  crs <- prepared$spatial$crs
  if (is.na(crs)) crs <- "source CRS unknown; standardized coordinate axes used"
  packages <- registry_row$package[[1L]]
  versions <- .spconf_real_package_versions(packages)
  revision <- spconf_git_revision(root)
  revision_label <- if (isTRUE(revision$available)) {
    paste0(revision$commit, if (isTRUE(revision$dirty)) "+dirty" else "")
  } else "git-unavailable"
  list(
    data = list(
      source = source_description,
      support = resolution$dataset_support[[1L]],
      observation_id_hash = object$metadata$id_hash,
      spatial_object_hash = spatial_hash,
      crs = crs,
      distance_units = prepared$spatial$coordinate_units,
      variables = list(
        outcome = spec$response, exposures = spec$exposures,
        offset = spec$offset, successes = if (prepared$family_name == "binomial")
          spec$response else NULL,
        trials = spec$trials
      ),
      scaling = object$metadata$scaling,
      missingness = "canonical complete analysis rows; no run-time omission",
      canonical_id_order = prepared$ids,
      geometry_provenance = prepared$spatial$provenance
    ),
    model = list(
      formula = paste(spec$response, "~", paste(spec$exposures, collapse = " + ")),
      likelihood = prepared$family_name,
      link = prepared$family$link,
      target = registry_row$target[[1L]],
      assumptions = c(
        "Associational/model-based real-data sensitivity; no automatic causal interpretation.",
        spconf_scientific_contract()$datasets[[dataset_id]]$eligibility_principle
      ),
      spatial_structure = registry_row$method_class[[1L]],
      priors = if (registry_row$fit_route[[1L]] %in% c("inla", "stan", "package_graph_then_inla"))
        "method-specific defaults and controls recorded in details" else "none",
      constraints = "method-specific graph, basis, or projection checks retained in diagnostics",
      tuning = list(profile = controls$profile, method = details),
      std_error_na_reason = "Some scale-indexed package paths do not expose a posterior SD; their interval remains fully labeled."
    ),
    implementation = list(
      backend = registry_row$fit_route[[1L]],
      package = packages,
      `function` = registry_row$package_function[[1L]],
      version = versions,
      reference = registry_row$tuning[[1L]],
      output_schema = "spconf-real-data-result-v1",
      extraction_rule = "named exposure coefficient or complete named scale path",
      departures = "none beyond explicit controls and registered eligibility"
    ),
    computation = list(
      seed = seed, controls = controls,
      control_hash = spconf_hash_object(controls),
      threads = spconf_runtime(1L),
      runtime_seconds = runtime_seconds, command = command,
      task_id = spec$task_id,
      restart_policy = "existing validated cell is reused unless force = TRUE"
    ),
    software_versions = versions,
    warnings = unique(as.character(warnings)),
    created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = ""),
    code_revision = revision_label
  )
}

spconf_run_real_cell <- function(dataset_id, method_id,
                                  config = spconf_config(),
                                  controls = spconf_real_controls("production"),
                                  data_object = NULL, force = FALSE,
                                  save = TRUE, command = NULL) {
  specs <- spconf_real_dataset_specs()
  .spconf_real_scalar_choice(dataset_id, names(specs), "dataset_id")
  registry <- spconf_model_registry()
  .spconf_real_scalar_choice(method_id, registry$id, "method_id")
  if (!is.list(controls) || is.null(controls$profile) ||
      !(controls$profile %in% c("production", "smoke"))) {
    stop("Use spconf_real_controls() to construct bounded method controls.", call. = FALSE)
  }
  .spconf_real_validate_sensitivity_controls(controls)
  spconf_apply_runtime(spconf_runtime(1L))
  root <- config$paths$root
  spec <- specs[[dataset_id]]
  cell_id <- paste(dataset_id, method_id, sep = "--")
  paths <- spconf_run_paths(config, spec$task_id, cell_id)
  requested_control_hash <- spconf_hash_object(controls)
  if (isTRUE(save) && file.exists(paths$result) && !isTRUE(force)) {
    existing <- readRDS(paths$result)
    validate_spconf_result_contract(existing)
    existing_control_hash <- existing$metadata$computation$control_hash
    if (is.character(existing_control_hash) &&
        length(existing_control_hash) == 1L &&
        identical(existing_control_hash, requested_control_hash)) {
      return(invisible(structure(existing,
        artifact_status = "reused", artifact_path = paths$result)))
    }
  }

  object <- .spconf_real_load_dataset(dataset_id, root, data_object)
  prepared <- .spconf_real_prepare_data(dataset_id, object, spec)
  resolution <- resolve_spconf_method(dataset_id, method_id)
  effect_scale <- "link_per_exposure_sd"
  seed <- spconf_seed(paste(spec$task_id, dataset_id, method_id, sep = "::"),
                      config$master_seed)
  if (is.null(command)) {
    command <- sprintf(
      "Rscript --vanilla analysis/04_run_real_data.R --dataset %s --method %s --profile %s --run-id %s",
      dataset_id, method_id, controls$profile, config$run_id
    )
  }

  captured_warnings <- character()
  started <- proc.time()[["elapsed"]]
  fit_output <- NULL
  if (!isTRUE(resolution$scientifically_eligible) || !isTRUE(resolution$available)) {
    reason <- resolution$ineligibility_reason
    if (is.na(reason)) reason <- resolution$availability_reason
    attempts <- .spconf_real_ineligible_attempts(
      dataset_id, method_id, resolution$target, spec$exposures,
      effect_scale, reason
    )
    fit_output <- list(attempts = attempts, fit = NULL,
                       details = list(ineligibility_reason = reason))
  } else {
    fit_output <- tryCatch(
      withCallingHandlers({
        if (identical(prepared$family_name, "poisson")) {
          .spconf_real_fit_areal(
            dataset_id, method_id, prepared, object, spec, controls, seed,
            graph_dir = paths$directory
          )
        } else {
          .spconf_real_fit_point(
            dataset_id, method_id, prepared, object, spec, controls, seed
          )
        }
      }, warning = function(condition) {
        captured_warnings <<- c(captured_warnings, conditionMessage(condition))
        invokeRestart("muffleWarning")
      }),
      error = function(condition) condition
    )
    if (inherits(fit_output, "error")) {
      reason <- conditionMessage(fit_output)
      captured_warnings <- c(captured_warnings, reason)
      fit_output <- list(
        attempts = .spconf_real_failed_attempts(
          dataset_id, method_id, resolution$target, spec$exposures,
          effect_scale, reason
        ),
        fit = NULL, details = list(fit_error = reason)
      )
    }
  }
  runtime_seconds <- unname(proc.time()[["elapsed"]] - started)
  metadata <- .spconf_real_metadata(
    dataset_id, resolution, object, prepared, spec, controls, seed,
    runtime_seconds, captured_warnings, command, fit_output$details, root
  )
  result <- spconf_result_contract(fit_output$attempts, metadata,
                                    fit = fit_output$fit)
  if (isTRUE(save)) {
    spconf_save_result_contract(result, paths$result, include_fit = FALSE)
    session_packages <- as.character(resolution$package)
    session_packages <- session_packages[!is.na(session_packages) &
                                           nzchar(session_packages)]
    session_packages <- if (length(session_packages)) {
      unique(unlist(strsplit(session_packages, "[|]")))
    } else character()
    session <- spconf_session_snapshot(
      packages = session_packages,
      root = root, runtime = spconf_runtime(1L)
    )
    spconf_atomic_save_rds(session, paths$session)
  }
  invisible(structure(result, artifact_status = if (isTRUE(save)) "written" else "not_saved",
                      artifact_path = if (isTRUE(save)) paths$result else NA_character_))
}
