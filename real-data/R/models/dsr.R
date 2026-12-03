# Cross-fitted Double Spatial Regression for point-referenced Gaussian data.
#
# This implements the practical DSR score in Wiecha, Hoppin, and Reich
# (Biometrics 81(3), 2025, ujaf093), using fold-specific GpGp Matérn nuisance
# fits. The returned beta_pl coefficient is associational unless a separate
# causal identification argument is supplied.

spconf_spatial_folds <- function(coords, ids, k = 5L, seed = 2602001L,
                                 type = c("blocked", "random")) {
  type <- match.arg(type)
  coords <- as.matrix(coords)
  k <- as.integer(k)
  stopifnot(
    is.numeric(coords), ncol(coords) == 2L, all(is.finite(coords)),
    length(ids) == nrow(coords), !anyNA(ids), !anyDuplicated(ids),
    k >= 2L, k <= nrow(coords)
  )

  old_seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (old_seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (old_seed_exists) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)

  if (type == "random") {
    fold <- sample(rep(seq_len(k), length.out = nrow(coords)))
  } else {
    centered <- scale(coords, center = TRUE, scale = FALSE)
    direction <- stats::prcomp(centered, center = FALSE, scale. = FALSE)$x[, 1L]
    tie_breaker <- stats::runif(nrow(coords), -1e-10, 1e-10)
    order_index <- order(direction + tie_breaker, as.character(ids))
    fold <- integer(nrow(coords))
    fold[order_index] <- pmin(
      k,
      ceiling(seq_len(nrow(coords)) * k / nrow(coords))
    )
  }

  data.frame(
    observation_id = as.character(ids),
    fold = fold,
    fold_type = type,
    split_seed = as.integer(seed),
    stringsAsFactors = FALSE
  )
}

spconf_dsr_score <- function(y, exposure, y_hat, exposure_hat,
                             condition_limit = 1e10) {
  exposure <- as.matrix(exposure)
  exposure_hat <- as.matrix(exposure_hat)
  stopifnot(
    is.numeric(y), is.numeric(y_hat), length(y) == nrow(exposure),
    length(y_hat) == length(y), identical(dim(exposure), dim(exposure_hat)),
    all(is.finite(y)), all(is.finite(y_hat)),
    all(is.finite(exposure)), all(is.finite(exposure_hat))
  )

  v_hat <- exposure - exposure_hat
  moment <- crossprod(v_hat, exposure)
  moment_condition <- kappa(moment, exact = TRUE)
  if (!is.finite(moment_condition) || moment_condition > condition_limit) {
    stop("The DSR residual-exposure moment is singular or ill-conditioned.",
         call. = FALSE)
  }

  inverse_moment <- solve(moment)
  beta_hat <- inverse_moment %*% crossprod(v_hat, y - y_hat)
  u_hat <- as.numeric(y - y_hat - exposure %*% beta_hat)
  scores <- v_hat * u_hat
  variance <- inverse_moment %*% crossprod(scores) %*% t(inverse_moment)
  dimnames(beta_hat) <- list(colnames(exposure), "estimate")
  dimnames(variance) <- list(colnames(exposure), colnames(exposure))

  list(
    estimate = beta_hat,
    variance = variance,
    std_error = sqrt(diag(variance)),
    residual_exposure = v_hat,
    outcome_residual = u_hat,
    score = scores,
    moment = moment,
    moment_condition = moment_condition
  )
}

spconf_gpgp_nuisance_predictions <- function(train_y, train_exposure,
                                              train_coords, train_covariates,
                                              test_coords, test_covariates,
                                              covfun_name = "matern_isotropic",
                                              m_seq = c(10L, 30L),
                                              max_iter = 40L,
                                              silent = TRUE) {
  if (!requireNamespace("GpGp", quietly = TRUE)) {
    stop("Package 'GpGp' is required for practical DSR nuisance fits.",
         call. = FALSE)
  }
  train_exposure <- as.matrix(train_exposure)
  train_covariates <- as.matrix(train_covariates)
  test_covariates <- as.matrix(test_covariates)
  n_test <- nrow(test_coords)
  p <- ncol(train_exposure)

  outcome_design <- cbind(intercept = 1, train_exposure, train_covariates)
  outcome_prediction_design <- cbind(
    intercept = 1,
    matrix(0, nrow = n_test, ncol = p,
           dimnames = list(NULL, colnames(train_exposure))),
    test_covariates
  )
  outcome_fit <- GpGp::fit_model(
    y = train_y,
    locs = train_coords,
    X = outcome_design,
    covfun_name = covfun_name,
    m_seq = m_seq,
    max_iter = max_iter,
    silent = silent
  )
  y_hat <- as.numeric(GpGp::predictions(
    outcome_fit,
    locs_pred = test_coords,
    X_pred = outcome_prediction_design
  ))

  exposure_hat <- matrix(
    NA_real_, nrow = n_test, ncol = p,
    dimnames = list(NULL, colnames(train_exposure))
  )
  exposure_fits <- vector("list", p)
  names(exposure_fits) <- colnames(train_exposure)
  exposure_design <- cbind(intercept = 1, train_covariates)
  exposure_prediction_design <- cbind(intercept = 1, test_covariates)
  for (j in seq_len(p)) {
    exposure_fits[[j]] <- GpGp::fit_model(
      y = train_exposure[, j],
      locs = train_coords,
      X = exposure_design,
      covfun_name = covfun_name,
      m_seq = m_seq,
      max_iter = max_iter,
      silent = silent
    )
    exposure_hat[, j] <- as.numeric(GpGp::predictions(
      exposure_fits[[j]],
      locs_pred = test_coords,
      X_pred = exposure_prediction_design
    ))
  }

  list(
    y_hat = y_hat,
    exposure_hat = exposure_hat,
    diagnostics = list(
      outcome_covparms = outcome_fit$covparms,
      exposure_covparms = lapply(exposure_fits, `[[`, "covparms"),
      covfun_name = covfun_name,
      m_seq = m_seq,
      max_iter = max_iter
    ),
    fits = list(outcome = outcome_fit, exposure = exposure_fits)
  )
}

fit_model_dsr <- function(dat, response, exposures, coords,
                          covariates = character(),
                          observation_ids = row.names(dat),
                          k_folds = 5L,
                          fold_type = c("blocked", "random"),
                          split_seed = 2602001L,
                          standardize_exposures = TRUE,
                          nuisance_predictor = spconf_gpgp_nuisance_predictions,
                          nuisance_control = list(),
                          retain_nuisance_fits = FALSE) {
  fold_type <- match.arg(fold_type)
  required <- c(response, exposures, coords, covariates)
  stopifnot(
    is.data.frame(dat), all(required %in% names(dat)),
    length(exposures) >= 1L, length(coords) == 2L,
    length(observation_ids) == nrow(dat), !anyNA(observation_ids),
    !anyDuplicated(observation_ids), all(stats::complete.cases(dat[required]))
  )

  y <- as.numeric(dat[[response]])
  spatial_coords <- as.matrix(dat[coords])
  exposure <- as.matrix(dat[exposures])
  storage.mode(exposure) <- "double"
  exposure_center <- rep(0, ncol(exposure))
  exposure_scale <- rep(1, ncol(exposure))
  if (standardize_exposures) {
    exposure_center <- colMeans(exposure)
    exposure_scale <- apply(exposure, 2L, stats::sd)
    if (any(!is.finite(exposure_scale)) || any(exposure_scale <= 0)) {
      stop("Every DSR exposure must have positive finite sample SD.", call. = FALSE)
    }
    exposure <- sweep(exposure, 2L, exposure_center, "-")
    exposure <- sweep(exposure, 2L, exposure_scale, "/")
  }
  colnames(exposure) <- exposures
  measured <- if (length(covariates)) {
    stats::model.matrix(
      stats::reformulate(covariates, intercept = FALSE),
      data = dat
    )
  } else {
    matrix(numeric(), nrow = nrow(dat), ncol = 0L)
  }

  fold_table <- spconf_spatial_folds(
    spatial_coords, observation_ids, k_folds, split_seed, fold_type
  )
  if (!identical(fold_table$observation_id, as.character(observation_ids))) {
    stop("Fold assignments are not aligned to the canonical observation IDs.",
         call. = FALSE)
  }

  y_hat <- rep(NA_real_, nrow(dat))
  exposure_hat <- matrix(
    NA_real_, nrow = nrow(dat), ncol = ncol(exposure),
    dimnames = list(as.character(observation_ids), exposures)
  )
  fold_diagnostics <- vector("list", k_folds)
  nuisance_fits <- if (retain_nuisance_fits) vector("list", k_folds) else NULL

  for (fold in seq_len(k_folds)) {
    test <- fold_table$fold == fold
    train <- !test
    arguments <- c(list(
      train_y = y[train],
      train_exposure = exposure[train, , drop = FALSE],
      train_coords = spatial_coords[train, , drop = FALSE],
      train_covariates = measured[train, , drop = FALSE],
      test_coords = spatial_coords[test, , drop = FALSE],
      test_covariates = measured[test, , drop = FALSE]
    ), nuisance_control)
    prediction <- do.call(nuisance_predictor, arguments)
    if (length(prediction$y_hat) != sum(test) ||
        !identical(dim(as.matrix(prediction$exposure_hat)),
                   c(sum(test), ncol(exposure)))) {
      stop("A DSR nuisance predictor returned misaligned fold predictions.",
           call. = FALSE)
    }
    y_hat[test] <- prediction$y_hat
    exposure_hat[test, ] <- prediction$exposure_hat
    fold_diagnostics[[fold]] <- prediction$diagnostics
    if (retain_nuisance_fits) nuisance_fits[[fold]] <- prediction$fits
  }
  if (any(!is.finite(y_hat)) || any(!is.finite(exposure_hat))) {
    stop("DSR out-of-fold predictions are incomplete or non-finite.",
         call. = FALSE)
  }

  score <- spconf_dsr_score(y, exposure, y_hat, exposure_hat)
  z <- stats::qnorm(0.975)
  estimates <- data.frame(
    method = "DSR",
    target = "beta_pl",
    term = exposures,
    effect_scale = if (standardize_exposures) "per_exposure_sd" else "original_unit",
    estimate = as.numeric(score$estimate),
    std_error = as.numeric(score$std_error),
    lower = as.numeric(score$estimate) - z * score$std_error,
    upper = as.numeric(score$estimate) + z * score$std_error,
    interval_level = 0.95,
    interval_type = "confidence",
    interval_method = "cross-fitted DSR robust sandwich",
    stringsAsFactors = FALSE
  )
  out_of_fold <- data.frame(
    observation_id = as.character(observation_ids),
    fold = fold_table$fold,
    y = y,
    y_hat = y_hat,
    score$outcome_residual,
    stringsAsFactors = FALSE
  )
  names(out_of_fold)[5L] <- "outcome_residual"
  for (j in seq_along(exposures)) {
    out_of_fold[[paste0(exposures[j], "_standardized")]] <- exposure[, j]
    out_of_fold[[paste0(exposures[j], "_hat")]] <- exposure_hat[, j]
    out_of_fold[[paste0(exposures[j], "_residual")]] <- score$residual_exposure[, j]
  }

  list(
    name = "DSR",
    target = "beta_pl",
    estimates = estimates,
    variance = score$variance,
    fold_assignments = fold_table,
    out_of_fold = out_of_fold,
    diagnostics = list(
      moment_condition = score$moment_condition,
      residual_exposure_sd = apply(score$residual_exposure, 2L, stats::sd),
      residual_exposure_fraction = colSums(score$residual_exposure^2) /
        colSums(exposure^2),
      fold_n = table(fold_table$fold),
      nuisance = fold_diagnostics
    ),
    metadata = list(
      estimator = "practical cross-fitted Double Spatial Regression",
      authority = "Wiecha, Hoppin, and Reich (2025), equations 10--11 and Algorithm S3",
      implementation_reference = "nbwiecha/Double-Spatial-Regression@45df139",
      fold_type = fold_type,
      split_seed = as.integer(split_seed),
      standardize_exposures = standardize_exposures,
      exposure_center = stats::setNames(exposure_center, exposures),
      exposure_scale = stats::setNames(exposure_scale, exposures),
      interpretation = "partially linear association; not automatically causal"
    ),
    fits = nuisance_fits
  )
}

# Return the deterministic split seeds used by the repeated DSR estimator.
# The stride is deliberately fixed and is recorded in the returned metadata so
# that the sequence can be regenerated without relying on the caller's RNG
# state.  Seeds are kept in R's positive integer range.
spconf_dsr_repeat_seeds <- function(seed = 2602001L, repetitions = 11L,
                                    stride = 104729L) {
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 1 || seed >= .Machine$integer.max || seed != as.integer(seed)) {
    stop("'seed' must be one positive R integer.", call. = FALSE)
  }
  if (!is.numeric(repetitions) || length(repetitions) != 1L ||
      !is.finite(repetitions) || repetitions < 1 ||
      repetitions != as.integer(repetitions)) {
    stop("'repetitions' must be one positive integer.", call. = FALSE)
  }
  if (!is.numeric(stride) || length(stride) != 1L || !is.finite(stride) ||
      stride < 1 || stride != as.integer(stride)) {
    stop("'stride' must be one positive integer.", call. = FALSE)
  }
  # Avoid integer overflow before converting back to the positive integer
  # seed accepted by set.seed().
  modulus <- as.double(.Machine$integer.max - 1L)
  as.integer(((as.double(seed) - 1 +
    (seq_len(as.integer(repetitions)) - 1) * as.double(stride)) %% modulus) + 1)
}

.spconf_dsr_repeat_summary <- function(fits, exposures,
                                       interval_level = 0.95) {
  if (!length(fits)) stop("No successful DSR repetitions to summarize.",
                          call. = FALSE)
  if (!all(vapply(fits, function(fit) {
    is.list(fit) && is.data.frame(fit$estimates) &&
      all(exposures %in% fit$estimates$term) &&
      is.matrix(fit$variance) && all(dim(fit$variance) == c(length(exposures),
                                                            length(exposures)))
  }, logical(1L)))) {
    stop("Successful DSR repetitions have incompatible estimate dimensions.",
         call. = FALSE)
  }
  estimates <- do.call(rbind, lapply(fits, function(fit) {
    fit$estimates[match(exposures, fit$estimates$term), , drop = FALSE]
  }))
  n_repetitions <- length(fits)
  point <- vapply(seq_along(exposures), function(j) {
    stats::median(estimates$estimate[seq(j, by = length(exposures),
                                         length.out = n_repetitions)], na.rm = TRUE)
  }, numeric(1L))
  variance_array <- array(
    unlist(lapply(fits, function(fit) fit$variance), use.names = FALSE),
    dim = c(length(exposures), length(exposures), n_repetitions)
  )
  # This is a marginal aggregation: each coefficient's point estimate and
  # corresponding sandwich variance are summarized across split repetitions.
  variance <- apply(variance_array, c(1L, 2L), stats::median, na.rm = TRUE)
  variance <- matrix(variance, nrow = length(exposures),
                     ncol = length(exposures),
                     dimnames = list(exposures, exposures))
  variance <- (variance + t(variance)) / 2
  standard_error <- sqrt(pmax(diag(variance), 0))
  z <- stats::qnorm(1 - (1 - interval_level) / 2)
  first <- fits[[1L]]$estimates[match(exposures, fits[[1L]]$estimates$term), ,
                                drop = FALSE]
  summary <- data.frame(
    method = "DSR",
    target = "beta_pl",
    term = exposures,
    effect_scale = first$effect_scale,
    estimate = point,
    std_error = standard_error,
    lower = point - z * standard_error,
    upper = point + z * standard_error,
    interval_level = interval_level,
    interval_type = "confidence",
    interval_method = paste0(
      "cross-fitted DSR marginal median across ", n_repetitions,
      " split repetitions; marginal median robust-sandwich variance"
    ),
    stringsAsFactors = FALSE
  )
  list(estimates = summary, variance = variance,
       repeat_estimates = estimates, variance_array = variance_array)
}

# Repeated cross-fitted DSR.  The primary estimator uses completely random
# K-fold assignments (random K = 5 and 11 repetitions by default); a blocked
# split is retained as an explicitly labelled sensitivity when requested.
# fit_model_dsr() remains the single-split compatibility API.
fit_model_dsr_repeated <- function(
    dat, response, exposures, coords, covariates = character(),
    observation_ids = row.names(dat), k_folds = 5L,
    primary_fold_type = c("random", "blocked"), repetitions = 11L,
    split_seeds = NULL, seed = 2602001L, seed_stride = 104729L,
    include_blocked_sensitivity = TRUE, sensitivity_fold_type = "blocked",
    sensitivity_seed = NULL, sensitivity_repetitions = 1L,
    standardize_exposures = TRUE,
    nuisance_predictor = spconf_gpgp_nuisance_predictions,
    nuisance_control = list(), retain_nuisance_fits = FALSE,
    parallel_repetitions = 1L) {
  primary_fold_type <- match.arg(primary_fold_type)
  if (!is.numeric(k_folds) || length(k_folds) != 1L || !is.finite(k_folds) ||
      k_folds < 2 || k_folds != as.integer(k_folds)) {
    stop("'k_folds' must be an integer of at least two.", call. = FALSE)
  }
  if (!primary_fold_type %in% c("random", "blocked")) {
    stop("'primary_fold_type' must be 'random' or 'blocked'.", call. = FALSE)
  }
  if (!sensitivity_fold_type %in% c("random", "blocked")) {
    stop("'sensitivity_fold_type' must be 'random' or 'blocked'.", call. = FALSE)
  }
  if (is.null(split_seeds)) {
    split_seeds <- spconf_dsr_repeat_seeds(seed, repetitions, seed_stride)
  } else {
    if (!is.numeric(split_seeds) || length(split_seeds) != repetitions ||
        any(!is.finite(split_seeds)) || any(split_seeds < 1) ||
        any(split_seeds >= .Machine$integer.max) ||
        any(split_seeds != as.integer(split_seeds)) ||
        anyDuplicated(split_seeds)) {
      stop("'split_seeds' must contain unique positive R integer seeds, one per repetition.",
           call. = FALSE)
    }
    split_seeds <- as.integer(split_seeds)
  }
  if (isTRUE(include_blocked_sensitivity) &&
      identical(primary_fold_type, sensitivity_fold_type)) {
    stop("The blocked sensitivity must use a distinct fold type from the primary.",
         call. = FALSE)
  }
  if (is.null(sensitivity_seed)) {
    sensitivity_seed <- spconf_dsr_repeat_seeds(seed, 1L,
                                                stride = seed_stride * 2)
  }
  sensitivity_seed <- as.integer(sensitivity_seed[[1L]])
  if (!is.numeric(parallel_repetitions) || length(parallel_repetitions) != 1L ||
      !is.finite(parallel_repetitions) || parallel_repetitions < 1L ||
      parallel_repetitions != as.integer(parallel_repetitions)) {
    stop("'parallel_repetitions' must be one positive integer.", call. = FALSE)
  }
  parallel_repetitions <- as.integer(parallel_repetitions)

  run_one <- function(repetition, split_seed, fold_type, retain_fits) {
    captured_warnings <- character()
    # GpGp's Vecchia ordering uses the RNG. Seed each split explicitly so
    # numerical results are invariant to worker count and scheduling.
    set.seed(as.integer(split_seed))
    result <- tryCatch(
      withCallingHandlers(
        fit_model_dsr(
          dat = dat, response = response, exposures = exposures,
          coords = coords, covariates = covariates,
          observation_ids = observation_ids, k_folds = as.integer(k_folds),
          fold_type = fold_type, split_seed = as.integer(split_seed),
          standardize_exposures = standardize_exposures,
          nuisance_predictor = nuisance_predictor,
          nuisance_control = nuisance_control,
          retain_nuisance_fits = retain_fits
        ),
        warning = function(condition) {
          captured_warnings <<- c(captured_warnings, conditionMessage(condition))
          invokeRestart("muffleWarning")
        }
      ),
      error = identity
    )
    if (inherits(result, "error")) {
      return(list(
        repetition = as.integer(repetition), fold_type = fold_type,
        k_folds = as.integer(k_folds), split_seed = as.integer(split_seed),
        status = "failed", warnings = captured_warnings,
        reason = conditionMessage(result), fit = NULL
      ))
    }
    result$metadata$repetition <- as.integer(repetition)
    result$metadata$fold_type <- fold_type
    result$metadata$split_seed <- as.integer(split_seed)
    list(
      repetition = as.integer(repetition), fold_type = fold_type,
      k_folds = as.integer(k_folds), split_seed = as.integer(split_seed),
      status = if (length(captured_warnings)) "warning" else "ok",
      warnings = captured_warnings, reason = NA_character_, fit = result
    )
  }

  primary_indices <- seq_along(split_seeds)
  jobs <- data.frame(
    repetition = c(primary_indices, if (isTRUE(include_blocked_sensitivity)) 1L else integer()),
    split_seed = c(split_seeds, if (isTRUE(include_blocked_sensitivity)) sensitivity_seed else integer()),
    fold_type = c(rep(primary_fold_type, length(primary_indices)),
                  if (isTRUE(include_blocked_sensitivity)) sensitivity_fold_type else character()),
    sensitivity = c(rep(FALSE, length(primary_indices)),
                    if (isTRUE(include_blocked_sensitivity)) TRUE else logical()),
    stringsAsFactors = FALSE
  )
  run_job <- function(index) {
    job <- jobs[index, , drop = FALSE]
    run_one(job$repetition[[1L]], job$split_seed[[1L]],
            job$fold_type[[1L]], retain_nuisance_fits)
  }
  if (parallel_repetitions > 1L && nrow(jobs) > 1L &&
      .Platform$OS.type != "windows") {
    job_runs <- parallel::mclapply(
      seq_len(nrow(jobs)), run_job,
      mc.preschedule = TRUE,
      mc.cores = min(parallel_repetitions, nrow(jobs))
    )
  } else {
    job_runs <- lapply(seq_len(nrow(jobs)), run_job)
  }
  primary_runs <- job_runs[seq_along(primary_indices)]
  primary_success <- vapply(primary_runs, function(run) !is.null(run$fit), logical(1L))
  if (!any(primary_success)) {
    reasons <- vapply(primary_runs, `[[`, character(1L), "reason")
    stop("All repeated DSR primary fits failed: ", paste(reasons, collapse = " | "),
         call. = FALSE)
  }
  primary_fits <- lapply(primary_runs[primary_success], `[[`, "fit")
  primary_summary <- .spconf_dsr_repeat_summary(primary_fits, exposures)
  primary_moment <- vapply(primary_fits, function(fit)
    fit$diagnostics$moment_condition, numeric(1L))
  primary_residual_fraction <- do.call(rbind, lapply(primary_fits,
    function(fit) fit$diagnostics$residual_exposure_fraction[exposures]))
  primary_residual_sd <- do.call(rbind, lapply(primary_fits,
    function(fit) fit$diagnostics$residual_exposure_sd[exposures]))
  colnames(primary_residual_fraction) <- exposures
  colnames(primary_residual_sd) <- exposures
  primary_repeat_table <- do.call(rbind, lapply(primary_runs, function(run) {
    data.frame(
      repetition = run$repetition, fold_type = run$fold_type,
      k_folds = run$k_folds, split_seed = run$split_seed,
      status = run$status, warning_count = length(run$warnings),
      warnings = if (length(run$warnings)) paste(unique(run$warnings), collapse = "; ") else NA_character_,
      reason = if (is.na(run$reason)) NA_character_ else run$reason,
      stringsAsFactors = FALSE
    )
  }))

  sensitivity <- NULL
  if (isTRUE(include_blocked_sensitivity)) {
    sensitivity_run <- job_runs[[length(job_runs)]]
    if (!is.null(sensitivity_run$fit)) {
      sensitivity_summary <- .spconf_dsr_repeat_summary(
        list(sensitivity_run$fit), exposures
      )
      sensitivity <- list(
        fit = sensitivity_run$fit, estimates = sensitivity_summary$estimates,
        variance = sensitivity_summary$variance,
        repeat_estimates = sensitivity_summary$repeat_estimates,
        repeat_table = data.frame(
          repetition = sensitivity_run$repetition,
          fold_type = sensitivity_run$fold_type,
          k_folds = sensitivity_run$k_folds,
          split_seed = sensitivity_run$split_seed,
          status = sensitivity_run$status,
          warning_count = length(sensitivity_run$warnings),
          warnings = if (length(sensitivity_run$warnings)) paste(unique(sensitivity_run$warnings), collapse = "; ") else NA_character_,
          reason = if (is.na(sensitivity_run$reason)) NA_character_ else sensitivity_run$reason,
          stringsAsFactors = FALSE
        )
      )
    } else {
      sensitivity <- list(
        fit = NULL, estimates = NULL, variance = NULL,
        repeat_estimates = NULL,
        repeat_table = data.frame(
          repetition = sensitivity_run$repetition,
          fold_type = sensitivity_run$fold_type,
          k_folds = sensitivity_run$k_folds,
          split_seed = sensitivity_run$split_seed,
          status = sensitivity_run$status,
          warning_count = length(sensitivity_run$warnings),
          warnings = if (length(sensitivity_run$warnings)) paste(unique(sensitivity_run$warnings), collapse = "; ") else NA_character_,
          reason = sensitivity_run$reason,
          stringsAsFactors = FALSE
        )
      )
    }
  }

  nuisance_specification <- list(
    learner = "GpGp::fit_model plus GpGp::predictions",
    covfun_name = if (!is.null(nuisance_control$covfun_name))
      nuisance_control$covfun_name else "matern_isotropic",
    m_seq = if (!is.null(nuisance_control$m_seq)) nuisance_control$m_seq else c(10L, 30L),
    max_iter = if (!is.null(nuisance_control$max_iter)) nuisance_control$max_iter else 40L,
    hyperparameter_fitting = "fold-specific GpGp maximum-likelihood covariance fitting",
    parallel_repetitions = parallel_repetitions,
    parallel_backend = if (parallel_repetitions > 1L && .Platform$OS.type != "windows")
      "parallel::mclapply (deterministic seed-indexed results)" else "serial lapply"
  )
  list(
    name = "DSR",
    target = "beta_pl",
    estimates = primary_summary$estimates,
    variance = primary_summary$variance,
    fold_assignments = primary_fits[[1L]]$fold_assignments,
    out_of_fold = primary_fits[[1L]]$out_of_fold,
    repeat_estimates = primary_summary$repeat_estimates,
    diagnostics = list(
      # These first-split-compatible fields keep downstream result contracts
      # stable; repeated summaries are additionally retained below.
      moment_condition = stats::median(primary_moment),
      residual_exposure_fraction = stats::setNames(
        apply(primary_residual_fraction, 2L, stats::median), exposures
      ),
      residual_exposure_sd = stats::setNames(
        apply(primary_residual_sd, 2L, stats::median), exposures
      ),
      fold_n = primary_fits[[1L]]$diagnostics$fold_n,
      repeat_table = primary_repeat_table,
      repeat_diagnostics = lapply(primary_fits, `[[`, "diagnostics"),
      successful_repetitions = sum(primary_success),
      attempted_repetitions = length(primary_runs),
      failed_repetitions = sum(!primary_success),
      warning_repetitions = sum(vapply(primary_runs,
        function(run) identical(run$status, "warning"), logical(1L))),
      nuisance = nuisance_specification,
      sensitivity = if (is.null(sensitivity)) NULL else sensitivity$repeat_table
    ),
    metadata = list(
      estimator = "practical repeated cross-fitted Double Spatial Regression",
      authority = "Wiecha, Hoppin, and Reich (2025), equations 10--11 and Algorithm S3",
      implementation_reference = "nbwiecha/Double-Spatial-Regression@45df139",
      primary_fold_type = primary_fold_type,
      fold_type = primary_fold_type,
      k_folds = as.integer(k_folds),
      repetitions = as.integer(repetitions),
      split_seeds = as.integer(split_seeds),
      seed_scheme = paste0("seed + (repetition - 1) * ", as.integer(seed_stride),
                           " modulo .Machine$integer.max"),
      aggregation = "marginal median point and marginal median sandwich variance",
      sensitivity_fold_type = if (is.null(sensitivity)) NA_character_ else sensitivity_fold_type,
      sensitivity_seed = if (is.null(sensitivity)) NA_integer_ else sensitivity_seed,
      sensitivity_repetitions = if (is.null(sensitivity)) 0L else 1L,
      standardize_exposures = standardize_exposures,
      exposure_center = primary_fits[[1L]]$metadata$exposure_center,
      exposure_scale = primary_fits[[1L]]$metadata$exposure_scale,
      nuisance = nuisance_specification,
      interpretation = "partially linear association; not automatically causal"
    ),
    fits = list(primary = primary_fits,
                sensitivity = if (is.null(sensitivity)) NULL else sensitivity$fit),
    sensitivity = sensitivity
  )
}
