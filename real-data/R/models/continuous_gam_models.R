# continuous_gam_models.R ---------------------------------------------------
# GAM-based models for continuous (geostatistical) responses:
#   - Null GLM
#   - Spatial GAM
#   - Spatial+ (Dupont et al.)
#   - GSEM (Wang & Ranalli) for Gaussian responses
# --------------------------------------------------------------------------- #

build_spatial_smooth_term <- function(coords, k_sp) {
  stopifnot(length(coords) == 2L)
  sprintf("s(%s, %s, k = %d, bs = 'tp')", coords[1], coords[2], k_sp)
}

# Spatial+ residualisation: covariates ~ s(x, y) ----------------------------

compute_spatial_plus_residuals <- function(dat,
                                           covariates,
                                           coords,
                                           k_sp,
                                           method_gam = "REML") {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required for Spatial+ residualisation.")
  }

  smooth_term <- build_spatial_smooth_term(coords, k_sp)
  resid_names <- paste0("r_", covariates)
  dat_resid   <- dat
  exposure_fits <- vector("list", length(covariates))
  names(exposure_fits) <- covariates

  for (i in seq_along(covariates)) {
    f_tmp <- stats::reformulate(smooth_term, covariates[i])
    fit_i <- mgcv::gam(f_tmp, data = dat, method = method_gam)
    exposure_fits[[i]] <- fit_i
    dat_resid[[resid_names[i]]] <- stats::residuals(fit_i)
  }

  list(
    dat_resid   = dat_resid,
    resid_names = resid_names,
    exposure_fits = exposure_fits,
    smooth_term = smooth_term,
    k_sp        = k_sp
  )
}

# 1) Null GLM ---------------------------------------------------------------

fit_model_ns_glm <- function(dat,
                             response,
                             covariates,
                             family,
                             weights = NULL) {

  f_null <- stats::reformulate(covariates, response)
  m_null <- stats::glm(f_null, data = dat, family = family, weights = weights)

  list(
    name = "NS",
    fit  = m_null
  )
}

# 2) Spatial GAM ------------------------------------------------------------

fit_model_spatial_gam <- function(dat,
                                  response,
                                  covariates,
                                  coords,
                                  family,
                                  k_sp       = 100,
                                  method_gam = "GCV.Cp",
                                  weights    = NULL) {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required for spatial GAM.")
  }

  smooth_term <- build_spatial_smooth_term(coords, k_sp)
  f_sp <- stats::reformulate(c(covariates, smooth_term), response)

  m_sp <- mgcv::gam(
    f_sp,
    data   = dat,
    family = family,
    method = method_gam,
    weights = weights
  )

  list(
    name        = "SP",
    fit         = m_sp,
    smooth_term = smooth_term
  )
}

# 3) Spatial+ ---------------------------------------------------------------

.spatial_plus_point_core <- function(dat,
                                     response,
                                     covariates,
                                     coords,
                                     family,
                                     method_gam = "REML",
                                     weights = NULL,
                                     k_candidates = NULL,
                                     interval_level = 0.95) {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required for Spatial+.")
  }
  if (!is.data.frame(dat) || !all(c(response, covariates, coords) %in% names(dat)) ||
      length(response) != 1L || !length(covariates) || anyDuplicated(covariates) ||
      length(coords) != 2L || any(!vapply(dat[c(response, covariates, coords)],
                                         is.numeric, logical(1L))) ||
      any(!vapply(dat[c(response, covariates, coords)], function(value) {
        all(is.finite(value))
      }, logical(1L)))) {
    stop("Spatial+ requires finite numeric response, exposure, and coordinate columns.",
         call. = FALSE)
  }
  family_name <- family$family
  if (!family_name %in% c("gaussian", "binomial")) {
    stop("Point Spatial+ supports Gaussian and aggregated-binomial outcomes only.",
         call. = FALSE)
  }
  if (!is.numeric(interval_level) || length(interval_level) != 1L ||
      !is.finite(interval_level) || interval_level <= 0 || interval_level >= 1) {
    stop("'interval_level' must lie in (0, 1).", call. = FALSE)
  }
  if (family_name == "binomial") {
    if (is.null(weights) || length(weights) != nrow(dat) ||
        any(!is.finite(weights)) || any(weights <= 0) ||
        any(abs(weights - round(weights)) > 1e-8) ||
        any(dat[[response]] < 0 | dat[[response]] > 1)) {
      stop(paste(
        "Aggregated-binomial Spatial+ requires proportions in [0, 1] and",
        "positive integer trial weights."
      ), call. = FALSE)
    }
  } else if (!is.null(weights) && length(weights) != nrow(dat)) {
    stop("Gaussian Spatial+ weights must align with observations.", call. = FALSE)
  }

  if (!exists("choose_spatial_plus_df")) {
    source("R/models/spatial_plus_utils.R")
  }

  df_candidates <- if (is.null(k_candidates)) {
    choose_spatial_plus_df(nrow(dat))
  } else {
    unique(as.integer(k_candidates))
  }
  if (length(df_candidates) == 0L || any(df_candidates < 5L) ||
      any(df_candidates > floor(nrow(dat) / 2))) {
    stop("Spatial+ candidate basis dimensions must lie between 5 and floor(n/2).")
  }
  best_metric <- Inf
  best_resid_info <- NULL
  tuning_rows <- vector("list", length(df_candidates))

  for (candidate_index in seq_along(df_candidates)) {
    k_df <- df_candidates[candidate_index]
    resid_tmp <- tryCatch(
      compute_spatial_plus_residuals(
        dat = dat,
        covariates = covariates,
        coords = coords,
        k_sp = k_df,
        method_gam = method_gam
      ),
      error = function(error) error
    )
    failed <- inherits(resid_tmp, "error") ||
      any(!vapply(resid_tmp$exposure_fits, function(fit) isTRUE(fit$converged),
                  logical(1L)))
    metric <- if (failed) Inf else {
      score_spatial_plus_exposure_fits(resid_tmp$exposure_fits)
    }
    residual_variance <- if (failed) {
      NA_character_
    } else {
      paste(
        sprintf(
          "%s=%.17g",
          covariates,
          vapply(resid_tmp$resid_names, function(name) {
            stats::var(resid_tmp$dat_resid[[name]])
          }, numeric(1))
        ),
        collapse = ";"
      )
    }
    tuning_rows[[candidate_index]] <- data.frame(
      k_sp = k_df,
      exposure_aic = metric,
      residual_variance = residual_variance,
      status = if (failed) "failed" else "ok",
      detail = if (inherits(resid_tmp, "error")) {
        conditionMessage(resid_tmp)
      } else if (failed) {
        "At least one exposure-stage mgcv fit did not converge."
      } else NA_character_,
      stringsAsFactors = FALSE
    )

    if (metric < best_metric) {
      best_metric <- metric
      best_resid_info <- resid_tmp
    }
  }

  if (is.null(best_resid_info)) {
    stop("Spatial+ exposure fitting failed for all candidate basis dimensions.")
  }

  smooth_term <- best_resid_info$smooth_term
  resid_names <- best_resid_info$resid_names
  dat_resid   <- best_resid_info$dat_resid
  f_spplus <- stats::reformulate(c(resid_names, smooth_term), response)
  best_fit <- mgcv::gam(
    f_spplus,
    data = dat_resid,
    family = family,
    method = method_gam,
    weights = weights
  )
  if (!isTRUE(best_fit$converged)) {
    stop("The Spatial+ outcome-stage mgcv fit did not converge.", call. = FALSE)
  }
  coefficient_table <- summary(best_fit)$p.table
  missing_coefficients <- setdiff(resid_names, rownames(coefficient_table))
  if (length(missing_coefficients) ||
      any(!is.finite(coefficient_table[resid_names, "Estimate"])) ||
      any(!is.finite(coefficient_table[resid_names, "Std. Error"])) ||
      any(coefficient_table[resid_names, "Std. Error"] <= 0)) {
    stop("Spatial+ exposure coefficients or conditional standard errors are invalid.",
         call. = FALSE)
  }
  alpha <- 1 - interval_level
  critical <- stats::qnorm(1 - alpha / 2)
  conditional <- data.frame(
    term = covariates,
    coefficient_term = resid_names,
    estimate = unname(coefficient_table[resid_names, "Estimate"]),
    std_error = unname(coefficient_table[resid_names, "Std. Error"]),
    stringsAsFactors = FALSE
  )
  conditional$lower <- conditional$estimate - critical * conditional$std_error
  conditional$upper <- conditional$estimate + critical * conditional$std_error
  conditional$interval_level <- interval_level
  conditional$interval_type <- "confidence"
  conditional$interval_method <- "mgcv conditional approximate Wald interval"

  list(
    name        = "SP+",
    fit         = best_fit,
    resid_names = resid_names,
    dat_resid   = dat_resid,
    smooth_term = smooth_term,
    k_sp        = best_resid_info$k_sp,
    tuning_metric = best_metric,
    tuning_rule = "minimum summed exposure-model AIC",
    tuning_path = do.call(rbind, tuning_rows),
    exposure_fits = best_resid_info$exposure_fits,
    conditional = conditional,
    weights = weights,
    family_name = family_name
  )
}

.spatial_plus_point_seed <- function(master_seed, replicate, stream) {
  modulus <- 2147483646
  as.integer((as.double(master_seed) + 104729 * replicate + 1000003 * stream) %%
               modulus + 1)
}

.spatial_plus_point_with_seed <- function(seed, code) {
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

.spatial_plus_point_residual_factor <- function(covariance) {
  decomposition <- eigen((covariance + t(covariance)) / 2, symmetric = TRUE)
  tolerance <- max(1, max(abs(decomposition$values))) *
    nrow(covariance) * .Machine$double.eps^0.5
  if (any(decomposition$values < -tolerance)) {
    stop("The fitted exposure residual covariance is not positive semidefinite.",
         call. = FALSE)
  }
  retained <- pmax(decomposition$values, 0)
  if (!any(retained > tolerance)) {
    stop("The fitted exposure residual covariance has no positive variation.",
         call. = FALSE)
  }
  sweep(t(decomposition$vectors), 1L, sqrt(retained), "*")
}

bootstrap_spatial_plus_point <- function(base_result,
                                         dat,
                                         response,
                                         covariates,
                                         coords,
                                         family,
                                         method_gam = "REML",
                                         weights = NULL,
                                         k_candidates = NULL,
                                         reps = 499L,
                                         seed = 2602007L,
                                         min_success_fraction = 0.9,
                                         interval_level = 0.95,
                                         refit_function = .spatial_plus_point_core) {
  seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (seed_exists) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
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

  n <- nrow(dat)
  exposure_mean <- vapply(base_result$exposure_fits, stats::fitted,
                          numeric(n))
  observed_residual <- vapply(base_result$resid_names, function(name) {
    base_result$dat_resid[[name]]
  }, numeric(n))
  if (!is.matrix(exposure_mean)) exposure_mean <- matrix(exposure_mean, ncol = 1L)
  if (!is.matrix(observed_residual)) {
    observed_residual <- matrix(observed_residual, ncol = 1L)
  }
  colnames(exposure_mean) <- colnames(observed_residual) <- covariates
  residual_covariance <- stats::cov(observed_residual)
  if (!is.matrix(residual_covariance)) {
    residual_covariance <- matrix(residual_covariance, 1L, 1L,
                                  dimnames = list(covariates, covariates))
  }
  dimnames(residual_covariance) <- list(covariates, covariates)
  residual_factor <- .spatial_plus_point_residual_factor(residual_covariance)
  beta <- setNames(base_result$conditional$estimate, covariates)
  outcome_eta <- as.numeric(stats::predict(base_result$fit, type = "link"))
  structural_eta <- outcome_eta - as.numeric(observed_residual %*% beta)
  gaussian_sd <- if (identical(base_result$family_name, "gaussian")) {
    sqrt(as.numeric(summary(base_result$fit)$scale))
  } else NA_real_
  valid_generator <- all(dim(exposure_mean) == c(n, length(covariates))) &&
    all(is.finite(exposure_mean)) && all(is.finite(structural_eta)) &&
    (!identical(base_result$family_name, "gaussian") ||
       (is.finite(gaussian_sd) && gaussian_sd > 0))
  if (!valid_generator) {
    stop("The fitted Spatial+ model does not define a finite bootstrap generating model.",
         call. = FALSE)
  }
  trials <- if (identical(base_result$family_name, "binomial")) {
    as.integer(round(weights))
  } else NULL

  rows <- vector("list", reps)
  replicate_warnings <- vector("list", reps)
  tuning_paths <- vector("list", reps)
  start <- proc.time()[["elapsed"]]
  for (replicate in seq_len(reps)) {
    exposure_seed <- .spatial_plus_point_seed(seed, replicate, 1L)
    outcome_seed <- .spatial_plus_point_seed(seed, replicate, 2L)
    residual_star <- .spatial_plus_point_with_seed(
      exposure_seed,
      matrix(stats::rnorm(n * length(covariates)), nrow = n) %*% residual_factor
    )
    exposure_star <- exposure_mean + residual_star
    eta_star <- structural_eta + as.numeric(residual_star %*% beta)
    outcome_star <- .spatial_plus_point_with_seed(outcome_seed, {
      if (identical(base_result$family_name, "gaussian")) {
        stats::rnorm(n, mean = eta_star, sd = gaussian_sd)
      } else {
        stats::rbinom(n, size = trials, prob = family$linkinv(eta_star)) / trials
      }
    })
    bootstrap_data <- dat
    bootstrap_data[covariates] <- as.data.frame(exposure_star)
    bootstrap_data[[response]] <- outcome_star
    captured <- character()
    fit_star <- tryCatch(
      withCallingHandlers(
        refit_function(
          bootstrap_data, response, covariates, coords, family,
          method_gam = method_gam, weights = weights,
          k_candidates = k_candidates, interval_level = interval_level
        ),
        warning = function(warning) {
          captured <<- c(captured, conditionMessage(warning))
          invokeRestart("muffleWarning")
        }
      ),
      error = identity
    )
    replicate_warnings[[replicate]] <- unique(captured)
    if (inherits(fit_star, "error")) {
      tuning_paths[replicate] <- list(NULL)
      rows[[replicate]] <- data.frame(
        replicate = replicate, term = covariates,
        exposure_seed = exposure_seed, outcome_seed = outcome_seed,
        estimate = NA_real_, selected_k = NA_integer_, status = "failed",
        detail = conditionMessage(fit_star), stringsAsFactors = FALSE
      )
    } else {
      tuning_paths[[replicate]] <- fit_star$tuning_path
      rows[[replicate]] <- data.frame(
        replicate = replicate, term = covariates,
        exposure_seed = exposure_seed, outcome_seed = outcome_seed,
        estimate = fit_star$conditional$estimate,
        selected_k = fit_star$k_sp, status = "ok",
        detail = if (length(captured)) paste(unique(captured), collapse = "; ") else NA_character_,
        stringsAsFactors = FALSE
      )
    }
  }
  runtime <- proc.time()[["elapsed"]] - start
  replicate_table <- do.call(rbind, rows)
  successful_replicates <- vapply(split(replicate_table, replicate_table$replicate),
    function(rows) all(rows$status == "ok" & is.finite(rows$estimate)), logical(1L))
  success_count <- sum(successful_replicates)
  enough_successes <- success_count >= ceiling(reps * min_success_fraction)
  summaries <- do.call(rbind, lapply(covariates, function(term) {
    values <- replicate_table$estimate[
      replicate_table$term == term &
        replicate_table$replicate %in% as.integer(names(successful_replicates)[successful_replicates])
    ]
    base_estimate <- beta[[term]]
    standard_error <- if (enough_successes) stats::sd(values) else NA_real_
    critical <- stats::qnorm(1 - (1 - interval_level) / 2)
    percentile <- if (enough_successes) stats::quantile(
      values, c((1 - interval_level) / 2, 1 - (1 - interval_level) / 2),
      names = FALSE
    ) else c(NA_real_, NA_real_)
    data.frame(
      term = term, estimate = if (enough_successes) base_estimate else NA_real_,
      std_error = standard_error,
      lower = if (enough_successes) base_estimate - critical * standard_error else NA_real_,
      upper = if (enough_successes) base_estimate + critical * standard_error else NA_real_,
      percentile_lower = percentile[[1L]], percentile_upper = percentile[[2L]],
      bias = if (enough_successes) mean(values) - base_estimate else NA_real_,
      mean_mcse = if (enough_successes) standard_error / sqrt(success_count) else NA_real_,
      relative_se_mcse = if (success_count > 1L) 1 / sqrt(2 * (success_count - 1L)) else NA_real_,
      interval_level = interval_level, interval_type = "confidence",
      interval_method = "fixed-location model-based parametric bootstrap normal interval",
      stringsAsFactors = FALSE
    )
  }))
  finite_se <- enough_successes && all(is.finite(summaries$std_error)) &&
    all(summaries$std_error > 0)
  diagnostics <- data.frame(
    diagnostic = c("bootstrap_success_fraction", "finite_bootstrap_standard_errors",
      "relative_bootstrap_se_mcse", "recommended_bootstrap_repetitions",
      "exposure_residual_covariance_psd"),
    value = c(success_count / reps, finite_se,
      if (success_count > 1L) 1 / sqrt(2 * (success_count - 1L)) else NA_real_,
      reps, min(eigen(residual_covariance, symmetric = TRUE, only.values = TRUE)$values)),
    threshold = c(min_success_fraction, "all finite and positive", "<= 0.1",
      ">= 200", ">= numerical tolerance"),
    required = c(TRUE, TRUE, FALSE, FALSE, TRUE),
    passed = c(enough_successes, finite_se,
      success_count > 1L && 1 / sqrt(2 * (success_count - 1L)) <= 0.1,
      reps >= 200L, TRUE),
    detail = c(
      sprintf("%d of %d fixed-location parametric bootstrap refits succeeded.",
              success_count, reps),
      "Each reported standard error is the SD of successful bootstrap estimates.",
      "Approximate relative Monte Carlo error of a bootstrap SD under normality.",
      "At least 200 repetitions are recommended for manuscript-facing sensitivity evidence.",
      "Exposure draws preserve the fitted cross-exposure residual covariance."
    ), stringsAsFactors = FALSE
  )
  list(
    status = if (finite_se) "ok" else "failed", summary = summaries,
    reps = reps, successful_reps = success_count,
    min_success_fraction = min_success_fraction, seed = seed,
    runtime_seconds = unname(runtime), replicate_table = replicate_table,
    tuning_paths = tuning_paths,
    selected_k_distribution = table(replicate_table$selected_k[
      replicate_table$replicate %in% as.integer(names(successful_replicates)[successful_replicates])]),
    warnings = unique(unlist(replicate_warnings, use.names = FALSE)),
    residual_covariance = residual_covariance, diagnostics = diagnostics,
    software_versions = list(R = R.version.string,
                             mgcv = as.character(utils::packageVersion("mgcv"))),
    implementation = list(
      generator = paste("fitted multivariate Gaussian exposure stage and fitted",
                        base_result$family_name, "outcome GAM"),
      resampling_unit = "fixed observed point locations",
      retuning = "minimum summed exposure-model AIC in each replicate",
      failed_refits = "retained in replicate_table and success denominator"
    ),
    assumptions = c(
      "fixed observed locations and trial totals",
      "multivariate Gaussian exposure residuals with constant fitted covariance",
      paste("conditionally independent", base_result$family_name,
            "outcomes under the fitted outcome GAM"),
      "exposure-only AIC retuning in every bootstrap replicate",
      paste("model-based sensitivity only; it is neither unconditional location",
            "uncertainty nor causal uncertainty")
    )
  )
}

fit_model_spatial_plus <- function(dat,
                                   response,
                                   covariates,
                                   coords,
                                   family,
                                   method_gam = "REML",
                                   weights = NULL,
                                   k_candidates = NULL,
                                   uncertainty = c("conditional", "parametric_bootstrap"),
                                   bootstrap_reps = 499L,
                                   bootstrap_seed = 2602007L,
                                   bootstrap_min_success = 0.9,
                                   interval_level = 0.95) {
  uncertainty <- match.arg(uncertainty)
  result <- .spatial_plus_point_core(
    dat, response, covariates, coords, family, method_gam, weights,
    k_candidates, interval_level
  )
  result$status <- "ok"
  result$bootstrap <- NULL
  result$uncertainty_policy <- if (uncertainty == "conditional") {
    "conditional mgcv Wald intervals; model-based bootstrap sensitivity not run"
  } else {
    "fixed-location model-based parametric bootstrap sensitivity"
  }
  if (uncertainty == "parametric_bootstrap") {
    result$bootstrap <- bootstrap_spatial_plus_point(
      result, dat, response, covariates, coords, family, method_gam, weights,
      k_candidates, bootstrap_reps, bootstrap_seed, bootstrap_min_success,
      interval_level
    )
    result$status <- result$bootstrap$status
  }
  result
}

as_spconf_attempts_spatial_plus_point <- function(result,
                                                   dataset_id,
                                                   effect_scale = "link") {
  if (!exists("spconf_diagnostic", mode = "function") ||
      !exists("spconf_result_ok", mode = "function")) {
    stop("Source 'R/result_contract.R' before adapting a Spatial+ result.",
         call. = FALSE)
  }
  terms <- result$conditional$term
  lapply(seq_along(terms), function(index) {
    term <- terms[[index]]
    conditional <- result$conditional[index, , drop = FALSE]
    diagnostics <- rbind(
      spconf_diagnostic(
        "spatial_plus_point", "outcome_fit_converged",
        passed = isTRUE(result$fit$converged), required = TRUE,
        value = isTRUE(result$fit$converged), threshold = TRUE,
        detail = "The outcome-stage mgcv fit must report convergence."
      ),
      spconf_diagnostic(
        "spatial_plus_point", "exposure_only_tuning",
        passed = identical(result$tuning_rule,
                           "minimum summed exposure-model AIC"),
        required = TRUE, value = result$tuning_rule,
        threshold = "exposure-only selection",
        detail = "The basis grid is scored only with summed first-stage exposure-model AIC."
      )
    )
    if (is.null(result$bootstrap)) {
      diagnostics <- rbind(diagnostics, spconf_diagnostic(
        "spatial_plus_point", "first_stage_uncertainty_propagated",
        passed = FALSE, required = FALSE, value = "not run",
        threshold = "bootstrap sensitivity run",
        detail = "The conditional mgcv interval does not propagate exposure-stage estimation uncertainty."
      ))
      return(spconf_result_warning(
        dataset_id, "spatial_plus_point", "beta", term, effect_scale,
        conditional$estimate, conditional$std_error,
        conditional$lower, conditional$upper, conditional$interval_level,
        conditional$interval_type, conditional$interval_method, diagnostics,
        reason = paste("First-stage uncertainty was not propagated; use only",
                       "as a conditional sensitivity.")
      ))
    }

    diagnostics <- rbind(diagnostics, do.call(rbind, lapply(
      seq_len(nrow(result$bootstrap$diagnostics)), function(row_index) {
        row <- result$bootstrap$diagnostics[row_index, ]
        spconf_diagnostic(
          "spatial_plus_point", row$diagnostic, passed = row$passed,
          required = row$required, value = row$value,
          threshold = row$threshold, detail = row$detail
        )
      }
    )))
    bootstrap <- result$bootstrap$summary[
      result$bootstrap$summary$term == term, , drop = FALSE
    ]
    if (nrow(bootstrap) != 1L) {
      stop("The Spatial+ bootstrap summary is not aligned with exposure terms.",
           call. = FALSE)
    }
    spconf_result_ok(
      dataset_id, "spatial_plus_point", "beta", term, effect_scale,
      bootstrap$estimate, bootstrap$std_error, bootstrap$lower,
      bootstrap$upper, bootstrap$interval_level, bootstrap$interval_type,
      bootstrap$interval_method, diagnostics,
      reason = if (identical(result$bootstrap$status, "ok")) NA_character_ else
        sprintf(
          "Spatial+ bootstrap produced %d successful refits; at least %.0f%% were required.",
          result$bootstrap$successful_reps,
          100 * result$bootstrap$min_success_fraction
        ),
      percentile_lower = bootstrap$percentile_lower,
      percentile_upper = bootstrap$percentile_upper,
      bootstrap_bias = bootstrap$bias,
      bootstrap_mean_mcse = bootstrap$mean_mcse,
      bootstrap_relative_se_mcse = bootstrap$relative_se_mcse
    )
  })
}

# 4) GSEM (Gaussian only) ---------------------------------------------------

fit_model_gsem <- function(dat,
                           response,
                           family,
                           method_gam = "GCV.Cp",
                           resid_info) {
  if (family$family != "gaussian") {
    return(list(name = "GSEM", fit = NULL))
  }

  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required for GSEM.")
  }

  smooth_term <- resid_info$smooth_term
  resid_names <- resid_info$resid_names
  dat_resid   <- resid_info$dat_resid

  # residualise the response on the spatial field
  f_tmp <- stats::reformulate(smooth_term, response)
  fit_r <- mgcv::gam(f_tmp, data = dat, method = method_gam)

  dat_resid$r_response <- stats::residuals(fit_r)

  f_gsem <- stats::reformulate(resid_names, "r_response")
  m_gsem <- stats::lm(f_gsem, data = dat_resid)

  list(
    name        = "GSEM",
    fit         = m_gsem,
    resid_names = resid_names
  )
}

# TPS-RSR GAM variant -------------------------
# RSR-style GAM model.

fit_rsr_gam <- function(dat,
                        response,
                        covariates,
                        coords,
                        k_sp    = 100,
                        family,
                        weights = NULL,
                        method  = "GCV.Cp") {

  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required for RSR-GAM.")
  }

  f_rsr_setup <- stats::reformulate(
    c(
      covariates,
      sprintf("s(%s, %s, k = %d, bs = 'tp', fx = TRUE)",
              coords[1], coords[2], k_sp)
    ),
    response
  )

  gam_setup <- mgcv::gam(
    f_rsr_setup,
    data    = dat,
    family  = family,
    weights = weights,
    fx      = TRUE,
    fit     = FALSE
  )

  smooth_info <- gam_setup$smooth[[1]]
  spline_cols <- smooth_info$first.para:smooth_info$last.para
  fixed_cols <- seq_len(smooth_info$first.para - 1L)
  X <- gam_setup$X[, fixed_cols, drop = FALSE]
  B_sp <- gam_setup$X[, spline_cols, drop = FALSE]
  if (ncol(X) >= nrow(X)) {
    stop("RSR-GAM requires fewer fixed-effect columns than observations.",
         call. = FALSE)
  }
  qr_x <- qr(X, tol = 1e-10, LAPACK = FALSE)
  if (qr_x$rank != ncol(X)) {
    stop(sprintf("RSR-GAM fixed-effect design is rank deficient: rank %d < %d.",
                 qr_x$rank, ncol(X)), call. = FALSE)
  }
  Q <- qr.Q(qr_x, complete = FALSE)
  # Avoid both a generalized inverse and the dense N by N projection matrix.
  B_t <- B_sp - Q %*% crossprod(Q, B_sp)
  projection_error <- max(abs(crossprod(X, B_t)))
  projection_scale <- max(1, max(abs(X)), max(abs(B_sp)))
  projection_tolerance <- 1e-8 * nrow(X) * projection_scale^2
  if (!is.finite(projection_error) || projection_error > projection_tolerance) {
    stop("RSR-GAM basis projection failed its orthogonality check.",
         call. = FALSE)
  }

  gam_setup$X[, spline_cols] <- B_t

  fit <- mgcv::gam(G = gam_setup, family = family, method = method,
                   weights = weights)
  attr(fit, "rsr_projection") <- list(
    fixed_effect_columns = colnames(X),
    fixed_effect_rank = qr_x$rank,
    smooth_basis_columns = ncol(B_sp),
    maximum_crossproduct = projection_error,
    tolerance = projection_tolerance,
    algorithm = "thin QR; B - Q crossprod(Q, B)"
  )
  fit
}
