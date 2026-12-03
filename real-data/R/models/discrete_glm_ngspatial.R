# discrete_glm_ngspatial.R --------------------------------------------------
# Non-spatial GLM and ngspatial-backed HH/BSF models for areal Poisson data.
# HH/BSF basis dimensions are prespecified sensitivities. No grid member is
# selected using the outcome fit or the estimated exposure coefficient.
# --------------------------------------------------------------------------- #

.ngspatial_assert_whole <- function(x, name, minimum = 0L) {
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(!is.finite(x)) ||
      any(x != floor(x)) || any(x < minimum)) {
    stop(sprintf("'%s' must contain whole numbers >= %d.", name, minimum),
         call. = FALSE)
  }
  as.integer(x)
}

.validate_ngspatial_poisson_inputs <- function(df_data, E, W, outcome,
                                                covariate) {
  if (!is.data.frame(df_data) || !all(c(outcome, covariate) %in% names(df_data))) {
    stop("'df_data' must contain the named outcome and covariate.", call. = FALSE)
  }
  n <- nrow(df_data)
  if (!is.numeric(E) || length(E) != n || anyNA(E) ||
      any(!is.finite(E)) || any(E <= 0)) {
    stop("'E' must be a finite, strictly positive numeric vector with one value per area.",
         call. = FALSE)
  }
  y <- df_data[[outcome]]
  if (!is.numeric(y) || length(y) != n || anyNA(y) ||
      any(!is.finite(y)) || any(y < 0) || any(abs(y - round(y)) > 1e-8)) {
    stop("The Poisson outcome must contain finite non-negative integer counts.",
         call. = FALSE)
  }
  if (!is.matrix(W) || !is.numeric(W) || !identical(dim(W), c(n, n)) ||
      anyNA(W) || any(!is.finite(W)) || !isTRUE(all.equal(W, t(W))) ||
      any(!W %in% c(0, 1)) || any(diag(W) != 0)) {
    stop("'W' must be an n by n symmetric binary adjacency matrix with zero diagonal.",
         call. = FALSE)
  }
  # Disconnected graphs and isolated areas are valid inputs to
  # ngspatial::sparse.sglmm().  The full graph Laplacian is then singular, as
  # expected; validity depends on the selected basis precision M' Q M, which is
  # checked after fitting instead of inventing a no-islands restriction.
  invisible(n)
}

.ngspatial_basis_capacity <- function(df_data, E, W, outcome, covariate,
                                      method,
                                      eigen_tol = sqrt(.Machine$double.eps)) {
  method <- match.arg(method, c("RSR", "BSF"))
  formula <- stats::as.formula(
    sprintf("%s ~ %s + offset(log(E))", outcome, covariate)
  )
  frame <- stats::model.frame(formula, data = df_data)
  terms <- stats::terms(frame)
  full_design <- stats::model.matrix(terms, frame)
  full_rank <- qr(full_design)$rank
  if (full_rank != ncol(full_design)) {
    stop("The HH/BSF fixed-effect design matrix is rank deficient.", call. = FALSE)
  }

  projection_design <- if (method == "BSF") {
    matrix(1, nrow(df_data), 1L, dimnames = list(NULL, "(Intercept)"))
  } else {
    nonspatial <- stats::glm(formula, family = stats::poisson(), data = df_data)
    working_weights <- stats::weights(nonspatial, type = "working")
    if (anyNA(working_weights) || any(!is.finite(working_weights)) ||
        any(working_weights <= 0)) {
      stop("The initial Poisson GLM produced invalid working weights.",
           call. = FALSE)
    }
    diag(1 / sqrt(working_weights), nrow(df_data)) %*% full_design
  }
  projection_rank <- qr(projection_design)$rank
  projection <- diag(nrow(df_data)) -
    qr.Q(qr(projection_design))[, seq_len(projection_rank), drop = FALSE] %*%
    t(qr.Q(qr(projection_design))[, seq_len(projection_rank), drop = FALSE])
  eigenvalues <- eigen(projection %*% W %*% projection,
                       symmetric = TRUE, only.values = TRUE)$values
  max_attractive <- sum(eigenvalues > eigen_tol)
  max_repulsive <- sum(eigenvalues < -eigen_tol)

  list(
    n_areas = nrow(df_data),
    graph_edges = sum(W) / 2,
    graph_components = nrow(W) - qr(diag(rowSums(W)) - W)$rank,
    graph_islands = sum(rowSums(W) == 0),
    graph_rank = qr(W)$rank,
    laplacian_rank = qr(diag(rowSums(W)) - W)$rank,
    fixed_effect_columns = colnames(full_design),
    fixed_effect_rank = full_rank,
    projection_rank = projection_rank,
    residual_dimension = nrow(df_data) - projection_rank,
    max_attractive = max_attractive,
    max_repulsive = max_repulsive,
    eigen_tolerance = eigen_tol,
    positive_eigenvalue_range = if (max_attractive) {
      range(eigenvalues[eigenvalues > eigen_tol])
    } else c(NA_real_, NA_real_),
    negative_eigenvalue_range = if (max_repulsive) {
      range(eigenvalues[eigenvalues < -eigen_tol])
    } else c(NA_real_, NA_real_)
  )
}

.validate_ngspatial_grid <- function(attractive_grid, repulsive,
                                     basis_capacity) {
  attractive_grid <- .ngspatial_assert_whole(
    attractive_grid, "attractive_grid", minimum = 1L
  )
  if (anyDuplicated(attractive_grid)) {
    stop("'attractive_grid' must not contain duplicate basis dimensions.",
         call. = FALSE)
  }
  repulsive <- .ngspatial_assert_whole(repulsive, "repulsive", minimum = 0L)
  if (length(repulsive) != 1L) {
    stop("'repulsive' must be one whole number.", call. = FALSE)
  }
  if (!basis_capacity$max_attractive ||
      any(attractive_grid > basis_capacity$max_attractive)) {
    stop(sprintf(
      "Attractive grid values must not exceed the available positive Moran rank (%d).",
      basis_capacity$max_attractive
    ), call. = FALSE)
  }
  if (repulsive > basis_capacity$max_repulsive) {
    stop(sprintf(
      "'repulsive' must not exceed the available negative Moran rank (%d).",
      basis_capacity$max_repulsive
    ), call. = FALSE)
  }
  list(attractive = attractive_grid, repulsive = repulsive)
}

.extract_ngspatial_beta <- function(fit, covariate, alpha = 0.05) {
  if (!requireNamespace("coda", quietly = TRUE)) {
    stop("Package 'coda' is required for ngspatial HPD intervals and ESS.",
         call. = FALSE)
  }
  draws <- fit$beta.sample
  if (!is.matrix(draws) || !nrow(draws) || !ncol(draws)) {
    stop("ngspatial did not return a non-empty beta.sample matrix.",
         call. = FALSE)
  }
  draw_names <- colnames(draws)
  if (is.null(draw_names)) draw_names <- names(fit$coefficients)
  column <- match(covariate, draw_names)
  if (is.na(column)) {
    stop("Covariate not found in ngspatial beta.sample columns.", call. = FALSE)
  }
  covariate_draws <- as.numeric(draws[, column])
  hpd <- coda::HPDinterval(coda::as.mcmc(covariate_draws), prob = 1 - alpha)
  estimate <- unname(fit$coefficients[covariate])
  if (length(estimate) != 1L || !is.finite(estimate)) {
    estimate <- mean(covariate_draws)
  }
  list(
    estimate = estimate,
    posterior_sd = stats::sd(covariate_draws),
    lower = unname(hpd[1L, "lower"]),
    upper = unname(hpd[1L, "upper"]),
    draws = covariate_draws,
    effective_sample_size = unname(coda::effectiveSize(covariate_draws)),
    interval_level = 1 - alpha,
    interval_type = "credible_hpd",
    interval_method = sprintf(
      "coda::HPDinterval on ngspatial %s posterior draws",
      as.character(utils::packageVersion("ngspatial"))
    ),
    estimate_type = "ngspatial batch-means posterior estimate"
  )
}

.ngspatial_fit_diagnostics <- function(fit, W, covariate, attractive, repulsive,
                                       tol, minit, maxit, beta_summary) {
  mcse_names <- grep("\\.mcse$", names(fit), value = TRUE)
  mcse <- unlist(fit[mcse_names], recursive = TRUE, use.names = TRUE)
  acceptance_names <- grep("\\.accept$", names(fit), value = TRUE)
  acceptance <- unlist(fit[acceptance_names], recursive = TRUE,
                       use.names = TRUE)
  expected_basis <- attractive + repulsive
  basis_dimension <- if (is.matrix(fit$M)) ncol(fit$M) else NA_integer_
  graph_precision <- diag(rowSums(W)) - W
  reduced_precision <- if (is.matrix(fit$M) && nrow(fit$M) == nrow(W) &&
                           ncol(fit$M)) {
    crossprod(fit$M, graph_precision %*% fit$M)
  } else NULL
  reduced_eigenvalues <- if (!is.null(reduced_precision)) {
    eigen((reduced_precision + t(reduced_precision)) / 2,
          symmetric = TRUE, only.values = TRUE)$values
  } else numeric()
  reduced_tolerance <- if (length(reduced_eigenvalues)) {
    sqrt(.Machine$double.eps) * max(1, max(abs(reduced_eigenvalues)))
  } else NA_real_
  reduced_rank <- if (length(reduced_eigenvalues)) {
    sum(reduced_eigenvalues > reduced_tolerance)
  } else NA_integer_
  target_mcse <- unname(fit$beta.mcse[covariate])
  max_mcse <- if (length(mcse) && all(is.finite(mcse))) max(mcse) else Inf

  diagnostics <- data.frame(
    diagnostic = c(
      "posterior_draws_finite", "basis_dimension",
      "reduced_precision_full_rank", "graph_islands_recorded",
      "mcse_tolerance", "target_effective_sample_size",
      "posterior_iterations"
    ),
    value = c(
      as.character(all(is.finite(beta_summary$draws))),
      as.character(basis_dimension),
      as.character(reduced_rank),
      as.character(sum(rowSums(W) == 0)),
      if (is.finite(max_mcse)) format(max_mcse, digits = 8) else NA_character_,
      format(beta_summary$effective_sample_size, digits = 8),
      as.character(fit$iter)
    ),
    threshold = c("all finite", as.character(expected_basis),
                  as.character(expected_basis), "recorded; no exclusion cutoff",
                  paste0("<= ", tol), "reported; no universal cutoff",
                  paste0(minit, " <= iter <= ", maxit)),
    required = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE),
    passed = c(
      all(is.finite(beta_summary$draws)),
      isTRUE(basis_dimension == expected_basis),
      isTRUE(reduced_rank == expected_basis),
      TRUE,
      is.finite(max_mcse) && max_mcse <= tol,
      is.finite(beta_summary$effective_sample_size) &&
        beta_summary$effective_sample_size > 0,
      is.numeric(fit$iter) && length(fit$iter) == 1L &&
        fit$iter >= minit && fit$iter <= maxit
    ),
    detail = c(
      "All retained target-coefficient draws must be finite.",
      "Returned Moran basis columns must match attractive plus repulsive dimensions.",
      paste(
        "The selected-basis precision M' Q M must be full rank. This is the",
        "relevant check when the full graph Laplacian is singular because the",
        "graph is disconnected or contains islands."
      ),
      paste(
        "Graph islands are retained and reported. ngspatial 1.2.2 accepts",
        "symmetric binary adjacency matrices with islands; islands alone do",
        "not make HH or BSF ineligible."
      ),
      paste(
        "Advisory package-wide stopping check: ngspatial requires every",
        "reported batch-means MCSE, including scale-dependent nuisance",
        "parameters, to meet tol. Exceeding it does not discard finite",
        "target-coefficient draws."
      ),
      "Single-chain coda ESS is descriptive; ngspatial does not provide multi-chain R-hat.",
      "A completed iteration count alone is not evidence of convergence."
    ),
    stringsAsFactors = FALSE
  )
  if (length(acceptance)) {
    diagnostics <- rbind(
      diagnostics,
      data.frame(
        diagnostic = paste0("acceptance_", names(acceptance)),
        value = format(as.numeric(acceptance), digits = 8),
        threshold = "reported; no package-defined convergence cutoff",
        required = FALSE,
        passed = is.finite(acceptance) & acceptance >= 0 & acceptance <= 1,
        detail = "Proposal acceptance is reported as a sampler diagnostic, not a convergence proof.",
        stringsAsFactors = FALSE
      )
    )
  }
  list(
    table = diagnostics,
    mcse = mcse,
    target_mcse = target_mcse,
    acceptance = acceptance,
    stopping_reason = if (is.finite(max_mcse) && max_mcse <= tol) {
      "mcse_tolerance_met"
    } else if (identical(as.numeric(fit$iter), as.numeric(maxit))) {
      "maximum_iterations_reached_before_mcse_tolerance"
    } else {
      "undetermined"
    }
  )
}

.fit_ngspatial_grid <- function(df_data, E, W, method, method_id, method_name,
                                attractive_grid, outcome = "Y",
                                covariate = "X", repulsive = 0L,
                                alpha = 0.05, tol = 0.01,
                                minit = 2000L, maxit = 10000L,
                                tune = list(sigma.s = 0.01),
                                hyper = list(a.h = 0.01, b.h = 100,
                                             sigma.b = 100),
                                seed = 2602001L, verbose = FALSE,
                                parallel = FALSE, .fit_fun = NULL) {
  if (!requireNamespace("ngspatial", quietly = TRUE)) {
    stop("Package 'ngspatial' is required for HH/BSF models.", call. = FALSE)
  }
  .validate_ngspatial_poisson_inputs(df_data, E, W, outcome, covariate)
  method <- match.arg(method, c("RSR", "BSF"))
  basis_capacity <- .ngspatial_basis_capacity(
    df_data, E, W, outcome, covariate, method
  )
  grid <- .validate_ngspatial_grid(attractive_grid, repulsive,
                                   basis_capacity)
  minit <- .ngspatial_assert_whole(minit, "minit", minimum = 1L)
  maxit <- .ngspatial_assert_whole(maxit, "maxit", minimum = minit)
  seed <- .ngspatial_assert_whole(seed, "seed", minimum = 1L)
  if (length(minit) != 1L || length(maxit) != 1L || length(seed) != 1L) {
    stop("'minit', 'maxit', and 'seed' must each be scalar.", call. = FALSE)
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) ||
      tol <= 0 || tol >= 1) {
    stop("'tol' must be one finite value strictly between zero and one.",
         call. = FALSE)
  }
  if (is.null(.fit_fun)) .fit_fun <- ngspatial::sparse.sglmm
  formula <- stats::as.formula(
    sprintf("%s ~ %s + offset(log(E))", outcome, covariate)
  )

  results <- vector("list", length(grid$attractive))
  tuning_rows <- vector("list", length(grid$attractive))
  for (index in seq_along(grid$attractive)) {
    attractive <- grid$attractive[index]
    tuning_id <- sprintf("attractive_%04d_repulsive_%04d",
                         attractive, grid$repulsive)
    fit_seed <- as.integer((as.double(seed) + index - 2) %%
                             (.Machine$integer.max - 1) + 1)
    warnings <- character()
    set.seed(fit_seed)
    started <- proc.time()[["elapsed"]]
    fit <- tryCatch(
      withCallingHandlers(
        .fit_fun(
          formula, data = df_data, family = "poisson", A = W,
          attractive = attractive, repulsive = grid$repulsive,
          method = method, verbose = verbose, minit = minit, maxit = maxit,
          tol = tol, tune = tune, hyper = hyper, parallel = parallel,
          x = TRUE, y = TRUE
        ),
        warning = function(condition) {
          warnings <<- c(warnings, conditionMessage(condition))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(condition) condition
    )
    runtime_seconds <- unname(proc.time()[["elapsed"]] - started)
    if (length(warnings)) {
      warning(sprintf(
        "%s %s stored warning(s): %s",
        method_name, tuning_id, paste(unique(warnings), collapse = "; ")
      ), call. = FALSE)
    }

    if (inherits(fit, "error")) {
      failure_diagnostic <- data.frame(
        diagnostic = "fit_execution",
        value = NA_character_,
        threshold = "package call returns a sparse.sglmm fit",
        required = TRUE,
        passed = FALSE,
        detail = conditionMessage(fit),
        stringsAsFactors = FALSE
      )
      results[[index]] <- list(
        name = method_name, method_id = method_id, tuning_id = tuning_id,
        attractive = attractive, repulsive = grid$repulsive,
        status = "failed", error = conditionMessage(fit), warnings = warnings,
        fit = NULL, draws = NULL, basis = NULL,
        basis_metadata = basis_capacity,
        mcmc = list(
          seed = fit_seed, minit = minit, maxit = maxit, tol = tol,
          tune = tune, hyper = hyper, runtime_seconds = runtime_seconds
        ),
        diagnostics = failure_diagnostic,
        interval_type = "credible_hpd",
        interval_method = sprintf("coda::HPDinterval on ngspatial %s posterior draws",
                                  as.character(utils::packageVersion("ngspatial")))
      )
    } else {
      beta_summary <- .extract_ngspatial_beta(fit, covariate, alpha)
      diagnostic <- .ngspatial_fit_diagnostics(
        fit, W, covariate, attractive, grid$repulsive, tol, minit, maxit,
        beta_summary
      )
      required_failed <- diagnostic$table$required & !diagnostic$table$passed
      advisory_failed <- !diagnostic$table$required & !diagnostic$table$passed
      if (any(advisory_failed)) {
        warnings <- unique(c(
          warnings,
          sprintf(
            "Advisory ngspatial diagnostic(s) not met: %s.",
            paste(diagnostic$table$diagnostic[advisory_failed], collapse = ", ")
          )
        ))
      }
      status <- if (any(required_failed)) {
        "failed"
      } else if (length(warnings)) "warning" else "ok"
      design <- stats::model.matrix(stats::terms(fit$model), fit$model)
      basis_overlap <- if (is.matrix(fit$M) && ncol(fit$M)) {
        max(abs(crossprod(qr.Q(qr(design)), fit$M)))
      } else NA_real_
      results[[index]] <- list(
        name = method_name,
        method_id = method_id,
        target = "delta",
        tuning_id = tuning_id,
        attractive = attractive,
        repulsive = grid$repulsive,
        status = status,
        fit = fit,
        beta = beta_summary$estimate,
        posterior_sd = beta_summary$posterior_sd,
        q025 = beta_summary$lower,
        q975 = beta_summary$upper,
        interval_level = beta_summary$interval_level,
        interval_type = beta_summary$interval_type,
        interval_method = beta_summary$interval_method,
        estimate_type = beta_summary$estimate_type,
        draws = list(beta = fit$beta.sample, gamma = fit$gamma.sample,
                     delta = fit$delta.sample, tau_s = fit$tau.s.sample,
                     tau_h = fit$tau.h.sample),
        basis = fit$M,
        basis_metadata = c(
          basis_capacity,
          list(
            attractive = attractive,
            repulsive = grid$repulsive,
            returned_basis_dimension = ncol(fit$M),
            max_abs_fixed_effect_basis_overlap = basis_overlap
          )
        ),
        mcmc = list(
          seed = fit_seed, minit = minit, maxit = maxit, tol = tol,
          iterations = fit$iter, tune = fit$tune, hyper = fit$hyper,
          runtime_seconds = runtime_seconds,
          stopping_reason = diagnostic$stopping_reason,
          mcse = diagnostic$mcse,
          target_mcse = diagnostic$target_mcse,
          acceptance = diagnostic$acceptance,
          effective_sample_size = beta_summary$effective_sample_size,
          chains = 1L,
          rhat = NA_real_,
          rhat_note = "ngspatial 1.2.2 returns one chain; R-hat is unavailable."
        ),
        diagnostics = diagnostic$table,
        warnings = warnings
      )
    }
    tuning_rows[[index]] <- data.frame(
      tuning_id = tuning_id,
      attractive = attractive,
      repulsive = grid$repulsive,
      fit_seed = fit_seed,
      runtime_seconds = runtime_seconds,
      status = results[[index]]$status,
      stringsAsFactors = FALSE
    )
    names(results)[index] <- tuning_id
  }

  list(
    name = method_name,
    method_id = method_id,
    target = "delta",
    tuning_rule = paste(
      "Prespecified attractive-eigenvector sensitivity grid;",
      "all fits retained and no outcome-based selection performed."
    ),
    selected_tuning_id = NULL,
    grid = do.call(rbind, tuning_rows),
    basis_capacity = basis_capacity,
    package = list(name = "ngspatial",
                   version = as.character(utils::packageVersion("ngspatial")),
                   function_name = "sparse.sglmm"),
    results = results
  )
}

fit_model_ns_poisson <- function(df_data, E, outcome = "Y", covariate = "X") {
  f <- stats::as.formula(sprintf("%s ~ %s", outcome, covariate))
  model <- stats::glm(f, data = df_data, family = stats::poisson(),
                      offset = log(E))
  list(
    name = "NS", fit = model, beta = stats::coef(model)[covariate],
    q025 = stats::confint(model)[covariate, 1],
    q975 = stats::confint(model)[covariate, 2]
  )
}

fit_model_hh <- function(df_data, E, W, attractive_grid, outcome = "Y",
                         covariate = "X", ...) {
  .fit_ngspatial_grid(
    df_data, E, W, method = "RSR", method_id = "hh", method_name = "HH",
    attractive_grid = attractive_grid, outcome = outcome,
    covariate = covariate, ...
  )
}

fit_model_bsf <- function(df_data, E, W, attractive_grid, outcome = "Y",
                          covariate = "X", ...) {
  .fit_ngspatial_grid(
    df_data, E, W, method = "BSF", method_id = "bsf", method_name = "BSF",
    attractive_grid = attractive_grid, outcome = outcome,
    covariate = covariate, ...
  )
}
