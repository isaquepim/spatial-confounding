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


fit_model_spatial_plus_poisson <- function(df_data,
                                           E,
                                           coords,
                                           outcome   = "Y",
                                           covariate = "X",
                                           k_sp      = 100,
                                           error_criterion = c("AIC", "BIC", "RMSE", "MAE", "deviance")) {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required for Spatial+ Poisson.")
  }
  if (!exists("choose_spatial_plus_df")) {
    source("R/models/spatial_plus_utils.R")
  }
  
  error_criterion <- match.arg(error_criterion)
  if (!missing(k_sp) && length(k_sp) > 1L) {
    df_candidates <- unique(pmin(as.integer(k_sp), floor(nrow(df_data) / 2), 100L))
  } else {
    df_candidates <- choose_spatial_plus_df(nrow(df_data))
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
    
    mod_X   <- mgcv::gam(f_x, data = df_data)
    X_resid <- stats::residuals(mod_X)
    
    df_tmp <- df_data
    df_tmp$X_resid <- X_resid
    
    f_y <- stats::as.formula(
      sprintf("%s ~ offset(log(E)) + X_resid + s(%s, %s, k = %d, bs = 'tp')",
              outcome, coords[1], coords[2], k_df)
    )
    
    model <- mgcv::gam(
      f_y,
      family = stats::poisson(),
      data   = df_tmp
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
    data = best_data
  )
}

run_poisson_models <- function(df_data,
                               E,
                               W,
                               coords,
                               outcome   = "Y",
                               covariate = "X",
                               error_criterion = c("AIC", "BIC", "RMSE", "MAE", "deviance")) {
  
  stopifnot(
    all(c(outcome, covariate) %in% names(df_data)),
    length(E) == nrow(df_data),
    nrow(W) == nrow(df_data),
    ncol(W) == nrow(df_data)
  )
  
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
  spec_df   <- fit_model_spectral(df_data, E, W, outcome, covariate)
  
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
    SpatPlus  = splus_res$fit
    # spectral models are summarised in spec_df; the full object is inside eCAR fit
  )
  
  attr(estimates, "models") <- models
  
  estimates
}
