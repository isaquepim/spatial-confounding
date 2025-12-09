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
                                           k_sp      = 100) {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required for Spatial+ Poisson.")
  }
  
  # Spatial model for X
  f_x <- stats::as.formula(
    sprintf("%s ~ s(%s, %s, bs = 'tp')",
            covariate, coords[1], coords[2])
  )
  
  mod_X   <- mgcv::gam(f_x, data = df_data)
  X_resid <- stats::residuals(mod_X)
  
  df_data$X_resid <- X_resid
  
  f_y <- stats::as.formula(
    sprintf("%s ~ offset(log(E)) + X_resid + s(%s, %s, bs = 'tp')",
            outcome, coords[1], coords[2])
  )
  
  model <- mgcv::gam(
    f_y,
    family = stats::poisson(),
    data   = df_data
  )
  
  coefs <- stats::coef(model)
  se    <- sqrt(diag(stats::vcov(model)))
  z_crit <- stats::qnorm(1 - 0.05 / 2)
  
  list(
    name = "SpatPlus",
    fit  = model,
    beta = coefs["X_resid"],
    q025 = coefs["X_resid"] - z_crit * se["X_resid"],
    q975 = coefs["X_resid"] + z_crit * se["X_resid"]
  )
}

run_poisson_models <- function(df_data,
                               E,
                               W,
                               coords,
                               outcome   = "Y",
                               covariate = "X") {
  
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
  splus_res <- fit_model_spatial_plus_poisson(df_data, E, coords, outcome, covariate)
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
