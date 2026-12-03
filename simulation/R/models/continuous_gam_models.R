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
                                           method_gam = "GCV.Cp") {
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
    smooth_term = smooth_term,
    k_sp        = k_sp,
    exposure_fits = exposure_fits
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

fit_model_spatial_plus <- function(dat,
                                   response,
                                   covariates,
                                   coords,
                                   family,
                                   k_sp       = NULL,
                                   method_gam = "GCV.Cp",
                                   weights    = NULL,
                                   error_criterion = c("AIC", "BIC", "RMSE", "MAE", "deviance")) {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required for Spatial+.")
  }

  if (!exists("choose_spatial_plus_df")) {
    source("R/models/spatial_plus_utils.R")
  }

  error_criterion <- match.arg(error_criterion)

  if (is.null(k_sp)) {
    df_candidates <- choose_spatial_plus_df(nrow(dat))
    selection_rule <- paste0("minimum_", error_criterion)
  } else {
    stopifnot(length(k_sp) == 1L, is.finite(k_sp), k_sp >= 3L, k_sp < nrow(dat))
    df_candidates <- as.integer(k_sp)
    selection_rule <- "fixed_k"
  }
  best_metric <- Inf
  best_fit <- NULL
  best_resid_info <- NULL

  for (k_df in df_candidates) {
    resid_tmp <- compute_spatial_plus_residuals(
      dat        = dat,
      covariates = covariates,
      coords     = coords,
      k_sp       = k_df,
      method_gam = method_gam
    )

    smooth_term <- resid_tmp$smooth_term
    resid_names <- resid_tmp$resid_names
    dat_resid   <- resid_tmp$dat_resid

    f_spplus <- stats::reformulate(c(resid_names, smooth_term), response)

    m_spplus <- mgcv::gam(
      f_spplus,
      data   = dat_resid,
      family = family,
      method = method_gam,
      weights = weights
    )

    metric <- select_spatial_plus_metric(
      model = m_spplus,
      data = dat_resid,
      response = response,
      criterion = error_criterion
    )

    if (metric < best_metric) {
      best_metric <- metric
      best_fit <- m_spplus
      best_resid_info <- resid_tmp
    }
  }

  if (is.null(best_fit)) {
    stop("Spatial+ model fitting failed for all candidate degrees of freedom.")
  }

  smooth_term <- best_resid_info$smooth_term
  resid_names <- best_resid_info$resid_names
  dat_resid   <- best_resid_info$dat_resid

  list(
    name        = "SP+",
    fit         = best_fit,
    resid_names = resid_names,
    dat_resid   = dat_resid,
    smooth_term = smooth_term,
    k_sp        = best_resid_info$k_sp,
    error_metric = best_metric,
    error_criterion = error_criterion,
    selection_rule = selection_rule,
    exposure_fits = best_resid_info$exposure_fits,
    basis_rank = best_fit$rank
  )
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

  X <- gam_setup$X[, 1:(1 + length(covariates)), drop = FALSE]

  smooth_info <- gam_setup$smooth[[1]]
  spline_cols <- smooth_info$first.para:smooth_info$last.para
  B_sp       <- gam_setup$X[, spline_cols, drop = FALSE]

  qr_X <- qr(X)
  if (qr_X$rank != ncol(X)) {
    stop("The fixed-effect design is rank deficient in RSR-GAM.")
  }
  B_t <- B_sp - qr.fitted(qr_X, B_sp)

  gam_setup$X[, spline_cols] <- B_t

  fit <- mgcv::gam(G = gam_setup, family = family, method = method, weights = weights)
  attr(fit, "rsr_fixed_design") <- X
  attr(fit, "rsr_basis") <- B_t
  attr(fit, "rsr_basis_rank") <- qr(B_t)$rank
  fit
}
