# discrete_models.R ---------------------------------------------------------
# High-level wrapper for areal Poisson models:
#   NS, BYM, HH, BSF, SPOCK, SpatPlus, ME, Spectral(25/50/75/100)
#
# Returns a data.frame (for plotting) with attributes(models) containing
# the fitted model objects.
# --------------------------------------------------------------------------- #


source("R/models/discrete_glm_ngspatial.R")
source("R/models/discrete_inla_models.R")
source("R/models/discrete_spectral_models.R")


validate_areal_inputs <- function(df_data, E, W, area_id = NULL) {
  n <- nrow(df_data)
  if (!all(c(n, length(E), nrow(W), ncol(W)) == n)) {
    stop("Outcome data, offset, and both adjacency dimensions are not conformable.")
  }
  if (!all(c("Y", "X") %in% names(df_data))) {
    stop("Canonical areal outcome Y and exposure X must both be present.")
  }
  if (any(!is.finite(df_data$Y)) || any(df_data$Y < 0) ||
      any(abs(df_data$Y - round(df_data$Y)) > 1e-8)) {
    stop("Areal Poisson outcomes must be finite non-negative integers.")
  }
  if (any(!is.finite(df_data$X))) stop("Areal exposure values must be finite.")
  if (any(!is.finite(E)) || any(E <= 0)) stop("All Poisson offsets E must be finite and positive.")
  if (!isTRUE(all.equal(unname(W), t(unname(W))))) stop("Adjacency matrix must be symmetric.")
  if (any(diag(W) != 0) || any(!(W %in% c(0, 1)))) {
    stop("Adjacency matrix must be binary with a zero diagonal.")
  }
  if (is.null(area_id)) {
    area_id <- if ("area_id" %in% names(df_data)) df_data$area_id else rownames(df_data)
  }
  area_id <- as.character(area_id)
  if (length(area_id) != n || anyNA(area_id) || anyDuplicated(area_id)) {
    stop("A unique canonical area_id is required in data row order.")
  }
  if ("area_id" %in% names(df_data) &&
      !identical(as.character(df_data$area_id), area_id)) {
    stop("Geometry/data rows do not match canonical area_id order.")
  }
  if (inherits(df_data, "sf")) {
    if (!requireNamespace("sf", quietly = TRUE)) {
      stop("Package 'sf' is required to validate areal geometry.")
    }
    if (length(sf::st_geometry(df_data)) != n || any(sf::st_is_empty(df_data))) {
      stop("Areal geometry must contain one non-empty feature per ordered data row.")
    }
  }
  rn <- rownames(W)
  cn <- colnames(W)
  if (!is.null(rn) && !identical(as.character(rn), area_id)) {
    stop("Adjacency row names do not match canonical area_id order.")
  }
  if (!is.null(cn) && !identical(as.character(cn), area_id)) {
    stop("Adjacency column names do not match canonical area_id order.")
  }
  dimnames(W) <- list(area_id, area_id)
  list(df_data = df_data, E = E, W = W, area_id = area_id)
}


fit_model_spatial_plus_poisson <- function(df_data,
                                           E,
                                           coords,
                                           outcome   = "Y",
                                           covariate = "X",
                                           k_sp      = NULL,
                                           method_gam = "GCV.Cp",
                                           error_criterion = c("AIC", "BIC", "RMSE", "MAE", "deviance")) {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required for Spatial+ Poisson.")
  }
  if (!exists("choose_spatial_plus_df")) {
    source("R/models/spatial_plus_utils.R")
  }

  error_criterion <- match.arg(error_criterion)
  if (is.null(k_sp)) {
    df_candidates <- choose_spatial_plus_df(nrow(df_data))
    selection_rule <- paste0("minimum_", error_criterion)
  } else if (length(k_sp) == 1L) {
    stopifnot(is.finite(k_sp), k_sp >= 3L, k_sp < nrow(df_data))
    df_candidates <- as.integer(k_sp)
    selection_rule <- "fixed_k"
  } else {
    df_candidates <- unique(pmin(as.integer(k_sp), nrow(df_data) - 1L))
    selection_rule <- paste0("minimum_", error_criterion, "_over_supplied_grid")
  }
  best_metric <- Inf
  best_model <- NULL
  best_data <- NULL
  best_k <- NULL

  for (k_df in df_candidates) {
    # Spatial model for X
    f_x <- stats::as.formula(
      sprintf("%s ~ s(%s, %s, k = %d, bs = 'tp')",
              covariate, coords[1], coords[2], k_df)
    )

    mod_X   <- mgcv::gam(f_x, data = df_data, method = method_gam)
    X_resid <- stats::residuals(mod_X)

    df_tmp <- df_data
    df_tmp$E <- E
    df_tmp$X_resid <- X_resid

    f_y <- stats::as.formula(
      sprintf("%s ~ offset(log(E)) + X_resid + s(%s, %s, k = %d, bs = 'tp')",
              outcome, coords[1], coords[2], k_df)
    )

    model <- mgcv::gam(
      f_y,
      family = stats::poisson(),
      data   = df_tmp,
      method = method_gam
    )

    metric <- select_spatial_plus_metric(
      model = model,
      data = df_tmp,
      response = outcome,
      criterion = error_criterion
    )

    if (metric < best_metric) {
      best_metric <- metric
      best_model <- model
      best_data <- df_tmp
      best_k <- k_df
      best_exposure_fit <- mod_X
    }
  }

  if (is.null(best_model)) {
    stop("Spatial+ Poisson model fitting failed for all candidate degrees of freedom.")
  }

  coefs <- stats::coef(best_model)
  se    <- sqrt(diag(stats::vcov(best_model)))
  z_crit <- stats::qnorm(1 - 0.05 / 2)

  list(
    name = "SpatPlus",
    fit  = best_model,
    beta = coefs["X_resid"],
    q025 = coefs["X_resid"] - z_crit * se["X_resid"],
    q975 = coefs["X_resid"] + z_crit * se["X_resid"],
    k_sp = best_k,
    error_metric = best_metric,
    error_criterion = error_criterion,
    selection_rule = selection_rule,
    method_gam = method_gam,
    data = best_data,
    exposure_fit = best_exposure_fit,
    basis_rank = best_model$rank,
    residual_exposure_fraction = sum(best_data$X_resid^2) /
      sum((df_data[[covariate]] - mean(df_data[[covariate]]))^2)
  )
}

run_poisson_models <- function(df_data,
                               E,
                               W,
                               coords,
                               outcome   = "Y",
                               covariate = "X",
                               area_id = NULL,
                               error_criterion = c("AIC", "BIC", "RMSE", "MAE", "deviance")) {
  if (!all(c(outcome, covariate) %in% names(df_data))) stop("Outcome or covariate missing.")
  check_data <- df_data
  names(check_data)[match(outcome, names(check_data))] <- "Y"
  names(check_data)[match(covariate, names(check_data))] <- "X"
  checked <- validate_areal_inputs(check_data, E, W, area_id)
  W <- checked$W

  # Fit each model -----------------------------------------------------------

  ns_res   <- fit_model_ns_poisson(df_data, E, outcome, covariate)
  bym_res  <- fit_model_bym(df_data, E, W, outcome, covariate)
  hh_res   <- fit_model_hh(df_data, E, W, outcome, covariate)
  bsf_res  <- fit_model_bsf(df_data, E, W, outcome, covariate)
  spock_res <- fit_model_spock(df_data, E, W, coords, outcome, covariate)
  splus_res <- fit_model_spatial_plus_poisson(
    df_data,
    E,
    coords,
    outcome,
    covariate,
    error_criterion = error_criterion
  )
  me_res    <- fit_model_me(df_data, E, W, outcome, covariate)
  spec_res  <- fit_model_spectral(df_data, E, W, outcome, covariate)
  spec_df   <- spec_res$selected

  # Collect estimates --------------------------------------------------------

  row_df <- function(res) {
    data.frame(
      model = res$name,
      beta  = res$beta,
      q025  = res$q025,
      q975  = res$q975,
      stringsAsFactors = FALSE
    )
  }

  est_list <- list(
    row_df(ns_res),
    row_df(bym_res),
    row_df(me_res),
    row_df(hh_res),
    row_df(bsf_res),
    row_df(spock_res),
    row_df(splus_res),
    spec_df
  )

  estimates <- do.call(rbind, est_list)

  estimates$beta  <- as.numeric(estimates$beta)
  estimates$q025  <- as.numeric(estimates$q025)
  estimates$q975  <- as.numeric(estimates$q975)
  estimates$model <- factor(estimates$model, levels = estimates$model)

  # store fitted model objects as an attribute for advanced use
  models <- list(
    NS        = ns_res$fit,
    BYM       = bym_res$fit,
    ME        = me_res$fit,
    HH        = hh_res$fit,
    BSF       = bsf_res$fit,
    SPOCK     = spock_res$fit,
    SpatPlus  = splus_res$fit,
    eCAR      = spec_res$fit
  )

  attr(estimates, "models") <- models

  estimates
}
