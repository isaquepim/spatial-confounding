# discrete_models.R ---------------------------------------------------------
# High-level wrapper for areal Poisson models:
#   NS, BYM, HH, BSF, SPOCK, SpatPlus, ME, and a complete Spectral path
#
# Returns a data.frame (for plotting) with attributes(models) containing
# the fitted model objects.
# --------------------------------------------------------------------------- #


source("R/models/discrete_glm_ngspatial.R")
source("R/models/spatial_diagnostics.R")
source("R/models/discrete_inla_models.R")
source("R/models/discrete_spectral_models.R")


.spatial_plus_poisson_core <- function(df_data,
                                       E,
                                       coords,
                                       outcome = "Y",
                                       covariate = "X",
                                       k_candidates = NULL,
                                       method_gam = "REML") {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required for Spatial+ Poisson.")
  }
  if (!exists("choose_spatial_plus_df")) {
    source("R/models/spatial_plus_utils.R")
  }
  stopifnot(
    all(c(outcome, covariate, coords) %in% names(df_data)),
    length(E) == nrow(df_data),
    all(is.finite(E)),
    all(E > 0),
    all(is.finite(df_data[[outcome]])),
    all(df_data[[outcome]] >= 0),
    all(abs(df_data[[outcome]] - round(df_data[[outcome]])) < 1e-8),
    all(is.finite(df_data[[covariate]])),
    all(vapply(coords, function(name) {
      all(is.finite(df_data[[name]]))
    }, logical(1L)))
  )

  df_candidates <- if (is.null(k_candidates)) {
    df_candidates <- choose_spatial_plus_df(nrow(df_data))
  } else unique(as.integer(k_candidates))
  if (length(df_candidates) == 0L || any(df_candidates < 5L) ||
      any(df_candidates > floor(nrow(df_data) / 2))) {
    stop("Spatial+ candidate basis dimensions must lie between 5 and floor(n/2).")
  }
  best_metric <- Inf
  best_data <- NULL
  best_k <- NULL
  best_exposure_fit <- NULL
  tuning_rows <- vector("list", length(df_candidates))

  for (candidate_index in seq_along(df_candidates)) {
    k_df <- df_candidates[candidate_index]
    # Spatial model for X
    f_x <- stats::as.formula(
      sprintf("%s ~ s(%s, %s, k = %d, bs = 'tp')",
              covariate, coords[1], coords[2], k_df)
    )

    mod_X <- tryCatch(
      mgcv::gam(f_x, data = df_data, method = method_gam),
      error = function(error) error
    )
    failed <- inherits(mod_X, "error") || !isTRUE(mod_X$converged)
    metric <- if (failed) Inf else stats::AIC(mod_X)
    tuning_rows[[candidate_index]] <- data.frame(
      k_sp = k_df,
      exposure_aic = metric,
      residual_variance = if (failed) NA_real_ else stats::var(stats::residuals(mod_X)),
      status = if (failed) "failed" else "ok",
      detail = if (inherits(mod_X, "error")) {
        conditionMessage(mod_X)
      } else if (!isTRUE(mod_X$converged)) {
        "The exposure-stage mgcv fit did not converge."
      } else {
        NA_character_
      },
      stringsAsFactors = FALSE
    )
    if (failed) next

    if (metric < best_metric) {
      best_metric <- metric
      best_exposure_fit <- mod_X
      best_k <- k_df
    }
  }

  if (is.null(best_exposure_fit)) {
    stop("Spatial+ exposure fitting failed for all candidate basis dimensions.")
  }
  best_data <- df_data
  best_data$E <- E
  best_data$X_resid <- stats::residuals(best_exposure_fit)
  f_y <- stats::as.formula(
    sprintf("%s ~ offset(log(E)) + X_resid + s(%s, %s, k = %d, bs = 'tp')",
            outcome, coords[1], coords[2], best_k)
  )
  best_model <- mgcv::gam(
    f_y,
    family = stats::poisson(),
    data = best_data,
    method = method_gam
  )
  if (!isTRUE(best_model$converged)) {
    stop("The Spatial+ outcome-stage mgcv fit did not converge.", call. = FALSE)
  }

  coefs <- stats::coef(best_model)
  se    <- sqrt(diag(stats::vcov(best_model)))
  if (!("X_resid" %in% names(coefs)) || !("X_resid" %in% names(se)) ||
      !is.finite(coefs[["X_resid"]]) || !is.finite(se[["X_resid"]]) ||
      se[["X_resid"]] <= 0) {
    stop("The Spatial+ exposure coefficient or conditional standard error is invalid.",
         call. = FALSE)
  }
  z_crit <- stats::qnorm(1 - 0.05 / 2)

  conditional <- list(
    estimate = unname(coefs["X_resid"]),
    std_error = unname(se["X_resid"]),
    lower = unname(coefs["X_resid"] - z_crit * se["X_resid"]),
    upper = unname(coefs["X_resid"] + z_crit * se["X_resid"]),
    interval_level = 0.95,
    interval_type = "confidence",
    interval_method = "mgcv conditional Wald interval"
  )
  residual_exposure <- residual_exposure_diagnostics(
    df_data[[covariate]], best_data$X_resid
  )

  list(
    name = "SpatPlus",
    fit  = best_model,
    beta = conditional$estimate,
    q025 = conditional$lower,
    q975 = conditional$upper,
    k_sp = best_k,
    tuning_metric = best_metric,
    tuning_rule = "minimum exposure-model AIC",
    tuning_path = do.call(rbind, tuning_rows),
    exposure_fit = best_exposure_fit,
    residual_exposure = residual_exposure,
    conditional = conditional,
    data = best_data
  )
}

.spatial_plus_seed <- function(master_seed, replicate, stream) {
  modulus <- 2147483646
  as.integer((as.double(master_seed) + 104729 * replicate + 1000003 * stream) %%
               modulus + 1)
}

.spatial_plus_with_seed <- function(seed, code) {
  seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (seed_exists) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  force(code)
}

bootstrap_spatial_plus_poisson <- function(base_result,
                                           df_data,
                                           E,
                                           coords,
                                           outcome = "Y",
                                           covariate = "X",
                                           k_candidates = NULL,
                                           method_gam = "REML",
                                           reps = 499L,
                                           seed = 2602007L,
                                           min_success_fraction = 0.9,
                                           interval_level = 0.95,
                                           refit_function = .spatial_plus_poisson_core) {
  reps <- as.integer(reps)
  seed <- as.integer(seed)
  if (length(reps) != 1L || is.na(reps) || reps < 2L) {
    stop("'reps' must be one integer of at least 2.", call. = FALSE)
  }
  if (length(seed) != 1L || is.na(seed) || seed <= 0L) {
    stop("'seed' must be one positive integer.", call. = FALSE)
  }
  if (!is.numeric(min_success_fraction) || length(min_success_fraction) != 1L ||
      !is.finite(min_success_fraction) || min_success_fraction <= 0 ||
      min_success_fraction > 1) {
    stop("'min_success_fraction' must lie in (0, 1].", call. = FALSE)
  }
  if (!is.numeric(interval_level) || length(interval_level) != 1L ||
      !is.finite(interval_level) || interval_level <= 0 || interval_level >= 1) {
    stop("'interval_level' must lie in (0, 1).", call. = FALSE)
  }

  exposure_mean <- as.numeric(stats::fitted(base_result$exposure_fit))
  exposure_sd <- sqrt(as.numeric(base_result$exposure_fit$sig2))
  outcome_eta <- as.numeric(stats::predict(base_result$fit, type = "link"))
  observed_residual <- as.numeric(base_result$data$X_resid)
  structural_eta <- outcome_eta - base_result$beta * observed_residual
  valid_generating_model <-
    length(exposure_mean) == nrow(df_data) &&
    length(structural_eta) == nrow(df_data) &&
    is.finite(exposure_sd) && exposure_sd > 0 &&
    all(is.finite(exposure_mean)) && all(is.finite(structural_eta))
  if (!valid_generating_model) {
    stop("The fitted Spatial+ model does not define a finite bootstrap generating model.",
         call. = FALSE)
  }

  rows <- vector("list", reps)
  warnings <- vector("list", reps)
  tuning_paths <- vector("list", reps)
  start_time <- proc.time()[["elapsed"]]
  for (replicate in seq_len(reps)) {
    exposure_seed <- .spatial_plus_seed(seed, replicate, 1L)
    outcome_seed <- .spatial_plus_seed(seed, replicate, 2L)
    exposure_star <- .spatial_plus_with_seed(
      exposure_seed,
      exposure_mean + stats::rnorm(nrow(df_data), sd = exposure_sd)
    )
    generating_residual <- exposure_star - exposure_mean
    mu_star <- exp(structural_eta + base_result$beta * generating_residual)
    if (any(!is.finite(mu_star)) || any(mu_star < 0)) {
      rows[[replicate]] <- data.frame(
        replicate = replicate, exposure_seed = exposure_seed,
        outcome_seed = outcome_seed, estimate = NA_real_, selected_k = NA_integer_,
        status = "failed",
        detail = "Bootstrap generating model produced a non-finite Poisson mean.",
        stringsAsFactors = FALSE
      )
      warnings[[replicate]] <- character()
      tuning_paths[replicate] <- list(NULL)
      next
    }
    outcome_star <- .spatial_plus_with_seed(
      outcome_seed,
      stats::rpois(nrow(df_data), lambda = mu_star)
    )

    bootstrap_data <- df_data
    bootstrap_data[[covariate]] <- exposure_star
    bootstrap_data[[outcome]] <- outcome_star
    replicate_warnings <- character()
    fit_star <- tryCatch(
      withCallingHandlers(
        refit_function(
          bootstrap_data, E, coords, outcome, covariate,
          k_candidates = k_candidates, method_gam = method_gam
        ),
        warning = function(warning) {
          replicate_warnings <<- c(replicate_warnings, conditionMessage(warning))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(error) error
    )
    warnings[[replicate]] <- unique(replicate_warnings)
    if (inherits(fit_star, "error")) {
      tuning_paths[replicate] <- list(NULL)
      rows[[replicate]] <- data.frame(
        replicate = replicate, exposure_seed = exposure_seed,
        outcome_seed = outcome_seed, estimate = NA_real_, selected_k = NA_integer_,
        status = "failed", detail = conditionMessage(fit_star),
        stringsAsFactors = FALSE
      )
    } else {
      tuning_paths[[replicate]] <- fit_star$tuning_path
      rows[[replicate]] <- data.frame(
        replicate = replicate, exposure_seed = exposure_seed,
        outcome_seed = outcome_seed, estimate = fit_star$beta,
        selected_k = fit_star$k_sp, status = "ok",
        detail = if (length(replicate_warnings)) {
          paste(unique(replicate_warnings), collapse = "; ")
        } else NA_character_,
        stringsAsFactors = FALSE
      )
    }
  }
  runtime <- proc.time()[["elapsed"]] - start_time
  replicate_table <- do.call(rbind, rows)
  successful <- replicate_table$status == "ok" & is.finite(replicate_table$estimate)
  success_count <- sum(successful)
  required_successes <- ceiling(reps * min_success_fraction)
  enough_successes <- success_count >= required_successes

  if (enough_successes) {
    estimates <- replicate_table$estimate[successful]
    bootstrap_se <- stats::sd(estimates)
    z_crit <- stats::qnorm(1 - (1 - interval_level) / 2)
    lower <- base_result$beta - z_crit * bootstrap_se
    upper <- base_result$beta + z_crit * bootstrap_se
    percentile <- as.numeric(stats::quantile(
      estimates, probs = c((1 - interval_level) / 2,
                           1 - (1 - interval_level) / 2), names = FALSE
    ))
  } else {
    bootstrap_se <- lower <- upper <- NA_real_
    percentile <- c(NA_real_, NA_real_)
  }
  status <- if (enough_successes && is.finite(bootstrap_se) && bootstrap_se > 0) {
    "ok"
  } else {
    "failed"
  }

  diagnostics <- data.frame(
    diagnostic = c(
      "bootstrap_success_fraction", "finite_bootstrap_standard_error",
      "relative_bootstrap_se_mcse", "recommended_bootstrap_repetitions",
      "exposure_residual_standard_deviation"
    ),
    value = c(
      success_count / reps, bootstrap_se,
      if (success_count > 1L) 1 / sqrt(2 * (success_count - 1L)) else NA_real_,
      reps, exposure_sd
    ),
    threshold = c(
      min_success_fraction, "finite and positive", "<= 0.1", ">= 200", "> 0"
    ),
    required = c(TRUE, TRUE, FALSE, FALSE, TRUE),
    passed = c(
      success_count >= required_successes,
      is.finite(bootstrap_se) && bootstrap_se > 0,
      success_count > 1L && 1 / sqrt(2 * (success_count - 1L)) <= 0.1,
      reps >= 200L,
      is.finite(exposure_sd) && exposure_sd > 0
    ),
    detail = c(
      sprintf("%d of %d fixed-location parametric bootstrap refits succeeded.",
              success_count, reps),
      "The reported standard error is the SD of successful bootstrap estimates.",
      "Approximate relative Monte Carlo error of the bootstrap SD under normality.",
      "At least 200 repetitions are recommended for manuscript-facing sensitivity evidence.",
      "Exposure draws use the Gaussian first-stage GAM's estimated residual scale."
    ),
    stringsAsFactors = FALSE
  )

  list(
    status = status,
    estimate = if (identical(status, "ok")) base_result$beta else NA_real_,
    std_error = bootstrap_se,
    lower = lower,
    upper = upper,
    interval_level = interval_level,
    interval_type = "confidence",
    interval_method = "fixed-location model-based parametric bootstrap normal interval",
    percentile_sensitivity = setNames(percentile, c("lower", "upper")),
    bias = if (identical(status, "ok")) {
      mean(replicate_table$estimate[successful]) - base_result$beta
    } else NA_real_,
    reps = reps,
    successful_reps = success_count,
    min_success_fraction = min_success_fraction,
    seed = seed,
    runtime_seconds = unname(runtime),
    replicate_table = replicate_table,
    tuning_paths = tuning_paths,
    selected_k_distribution = table(replicate_table$selected_k[successful]),
    warnings = as.character(unique(unlist(warnings, use.names = FALSE))),
    diagnostics = diagnostics,
    software_versions = list(
      R = R.version.string,
      mgcv = as.character(utils::packageVersion("mgcv"))
    ),
    implementation = list(
      generator = "fitted exposure Gaussian GAM and fitted outcome Poisson GAM",
      resampling_unit = "fixed observed areal locations",
      retuning = "minimum exposure-model AIC in each replicate",
      failed_refits = "retained in replicate_table and success denominator"
    ),
    assumptions = c(
      "fixed observed locations and offsets",
      "Gaussian independent residuals around the fitted exposure smooth",
      "conditionally independent Poisson counts under the fitted outcome smooth",
      "exposure-only AIC retuning in every bootstrap replicate"
    )
  )
}

fit_model_spatial_plus_poisson <- function(df_data,
                                           E,
                                           coords,
                                           outcome = "Y",
                                           covariate = "X",
                                           k_candidates = NULL,
                                           method_gam = "REML",
                                           uncertainty = c("conditional", "parametric_bootstrap"),
                                           bootstrap_reps = 499L,
                                           bootstrap_seed = 2602007L,
                                           bootstrap_min_success = 0.9,
                                           interval_level = 0.95) {
  uncertainty <- match.arg(uncertainty)
  result <- .spatial_plus_poisson_core(
    df_data, E, coords, outcome, covariate, k_candidates, method_gam
  )
  result$uncertainty_policy <- if (identical(uncertainty, "conditional")) {
    "conditional mgcv Wald interval; parametric bootstrap sensitivity not run"
  } else {
    "fixed-location model-based parametric bootstrap sensitivity"
  }
  result$status <- "ok"
  result$uncertainty <- result$conditional
  result$bootstrap <- NULL

  if (identical(uncertainty, "parametric_bootstrap")) {
    result$bootstrap <- bootstrap_spatial_plus_poisson(
      result, df_data, E, coords, outcome, covariate, k_candidates, method_gam,
      reps = bootstrap_reps, seed = bootstrap_seed,
      min_success_fraction = bootstrap_min_success,
      interval_level = interval_level
    )
    result$uncertainty <- result$bootstrap
    result$status <- result$bootstrap$status
    result$beta <- result$bootstrap$estimate
    result$q025 <- result$bootstrap$lower
    result$q975 <- result$bootstrap$upper
  }
  result
}

as_spconf_attempt_spatial_plus_poisson <- function(result,
                                                    dataset_id,
                                                    term = "X",
                                                    effect_scale = "link") {
  if (!exists("spconf_diagnostic", mode = "function") ||
      !exists("spconf_result_ok", mode = "function")) {
    stop("Source 'R/result_contract.R' before adapting a Spatial+ result.",
         call. = FALSE)
  }
  uncertainty <- result$uncertainty
  if (is.null(uncertainty)) {
    stop("The Spatial+ result does not contain uncertainty metadata.", call. = FALSE)
  }

  diagnostic_rows <- rbind(
    spconf_diagnostic(
      "spatial_plus_areal", "outcome_fit_converged",
      passed = isTRUE(result$fit$converged), required = TRUE,
      value = isTRUE(result$fit$converged), threshold = TRUE,
      detail = "The outcome-stage mgcv fit must report convergence."
    ),
    spconf_diagnostic(
      "spatial_plus_areal", "exposure_only_tuning",
      passed = identical(result$tuning_rule, "minimum exposure-model AIC"),
      required = TRUE, value = result$tuning_rule,
      threshold = "exposure-only selection",
      detail = "The basis grid is scored only with first-stage exposure-model AIC."
    )
  )
  if (is.null(result$bootstrap)) {
    diagnostic_rows <- rbind(diagnostic_rows, spconf_diagnostic(
      "spatial_plus_areal", "first_stage_uncertainty_propagated",
      passed = FALSE, required = FALSE, value = "not run",
      threshold = "bootstrap sensitivity run",
      detail = "The conditional mgcv interval does not propagate exposure-stage estimation uncertainty."
    ))
  } else {
    diagnostic_rows <- rbind(diagnostic_rows, do.call(rbind, lapply(seq_len(nrow(result$bootstrap$diagnostics)),
      function(index) {
        row <- result$bootstrap$diagnostics[index, ]
        spconf_diagnostic(
          "spatial_plus_areal", row$diagnostic, passed = row$passed,
          required = row$required, value = row$value, threshold = row$threshold,
          detail = row$detail
        )
      }
    )))
  }

  if (!identical(result$status, "ok")) {
    reason <- sprintf(
      "Spatial+ bootstrap produced %d successful refits; at least %.0f%% were required.",
      result$bootstrap$successful_reps,
      100 * result$bootstrap$min_success_fraction
    )
    return(spconf_result_warning(
      dataset_id = dataset_id, method_id = "spatial_plus_areal",
      target = "beta", term = term, effect_scale = effect_scale,
      estimate = result$conditional$estimate,
      std_error = result$conditional$std_error,
      lower = result$conditional$lower, upper = result$conditional$upper,
      interval_level = result$conditional$interval_level,
      interval_type = result$conditional$interval_type,
      interval_method = result$conditional$interval_method,
      diagnostics = diagnostic_rows, reason = reason
    ))
  }

  constructor <- if (is.null(result$bootstrap)) {
    spconf_result_warning
  } else {
    spconf_result_ok
  }
  arguments <- list(
    dataset_id = dataset_id, method_id = "spatial_plus_areal",
    target = "beta", term = term, effect_scale = effect_scale,
    estimate = uncertainty$estimate, std_error = uncertainty$std_error,
    lower = uncertainty$lower, upper = uncertainty$upper,
    interval_level = uncertainty$interval_level,
    interval_type = uncertainty$interval_type,
    interval_method = uncertainty$interval_method,
    diagnostics = diagnostic_rows
  )
  if (is.null(result$bootstrap)) {
    arguments$reason <- "First-stage uncertainty was not propagated; use only as a conditional sensitivity."
  }
  do.call(constructor, arguments)
}

run_poisson_models <- function(df_data,
                               E,
                               W,
                               coords,
                               dataset_id,
                               canonical_ids,
                               coordinate_units,
                               hh_attractive_grid,
                               bsf_attractive_grid,
                               outcome   = "Y",
                               covariate = "X",
                               spatial_plus_k = NULL,
                               spatial_plus_controls = list(),
                               spock_graph_dir = tempdir(),
                               ngspatial_controls = list()) {

  stopifnot(
    all(c(outcome, covariate) %in% names(df_data)),
    length(E) == nrow(df_data),
    nrow(W) == nrow(df_data),
    ncol(W) == nrow(df_data)
  )
  if (!is.list(spatial_plus_controls) || is.null(names(spatial_plus_controls)) &&
      length(spatial_plus_controls)) {
    stop("'spatial_plus_controls' must be a named list.", call. = FALSE)
  }
  reserved_spatial_plus_controls <- intersect(
    names(spatial_plus_controls),
    c("df_data", "E", "coords", "outcome", "covariate", "k_candidates")
  )
  if (length(reserved_spatial_plus_controls)) {
    stop("Reserved Spatial+ controls cannot be overridden: ",
         paste(reserved_spatial_plus_controls, collapse = ", "), call. = FALSE)
  }

  # Fit each model -----------------------------------------------------------

  ns_res   <- fit_model_ns_poisson(df_data, E, outcome, covariate)
  bym_res  <- fit_model_bym(df_data, E, W, outcome, covariate)
  hh_res <- do.call(
    fit_model_hh,
    c(list(df_data = df_data, E = E, W = W,
           attractive_grid = hh_attractive_grid,
           outcome = outcome, covariate = covariate), ngspatial_controls)
  )
  bsf_res <- do.call(
    fit_model_bsf,
    c(list(df_data = df_data, E = E, W = W,
           attractive_grid = bsf_attractive_grid,
           outcome = outcome, covariate = covariate), ngspatial_controls)
  )
  spock_res <- fit_model_spock(
    df_data, E, W, dataset_id, canonical_ids, coordinate_units,
    outcome, covariate, spock_graph_dir
  )
  splus_res <- do.call(
    fit_model_spatial_plus_poisson,
    c(list(
      df_data = df_data, E = E, coords = coords, outcome = outcome,
      covariate = covariate, k_candidates = spatial_plus_k
    ), spatial_plus_controls)
  )
  me_res    <- fit_model_me(df_data, E, W, outcome, covariate)
  spec_res  <- fit_model_spectral(df_data, E, W, outcome, covariate)

  # Collect estimates --------------------------------------------------------

  row_df <- function(res) {
    data.frame(
      model = res$name,
      beta  = res$beta,
      q025  = res$q025,
      q975  = res$q975,
      tuning_id = NA_character_,
      attractive = NA_integer_,
      repulsive = NA_integer_,
      status = if (is.null(res$status)) "ok" else res$status,
      stringsAsFactors = FALSE
    )
  }

  row_ngspatial_grid <- function(grid_result) {
    do.call(rbind, lapply(grid_result$results, function(res) {
      data.frame(
        model = grid_result$name,
        beta = if (identical(res$status, "failed")) NA_real_ else res$beta,
        q025 = if (identical(res$status, "failed")) NA_real_ else res$q025,
        q975 = if (identical(res$status, "failed")) NA_real_ else res$q975,
        tuning_id = res$tuning_id,
        attractive = res$attractive,
        repulsive = res$repulsive,
        status = res$status,
        stringsAsFactors = FALSE
      )
    }))
  }

  est_list <- list(
    row_df(ns_res),
    row_df(bym_res),
    row_df(me_res),
    row_ngspatial_grid(hh_res),
    row_ngspatial_grid(bsf_res),
    row_df(spock_res),
    row_df(splus_res)
  )

  estimates <- do.call(rbind, est_list)

  estimates$beta  <- as.numeric(estimates$beta)
  estimates$q025  <- as.numeric(estimates$q025)
  estimates$q975  <- as.numeric(estimates$q975)
  estimates$model <- factor(estimates$model, levels = unique(estimates$model))

  # store fitted model objects as an attribute for advanced use
  models <- list(
    NS        = ns_res$fit,
    BYM       = bym_res$fit,
    ME        = me_res$fit,
    HH        = lapply(hh_res$results, `[[`, "fit"),
    BSF       = lapply(bsf_res$results, `[[`, "fit"),
    SPOCK     = spock_res$fit,
    SpatPlus  = splus_res$fit,
    Spectral  = spec_res$fit
  )

  attr(estimates, "models") <- models
  attr(estimates, "ngspatial_grid") <- list(HH = hh_res, BSF = bsf_res)
  attr(estimates, "spectral_path") <- spec_res$estimates
  attr(estimates, "spock_graph") <- spock_res$graph
  attr(estimates, "spatial_plus") <- splus_res

  estimates
}
