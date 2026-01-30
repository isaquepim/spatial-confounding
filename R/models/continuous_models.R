# continuous_models.R -------------------------------------------------------
# High-level wrapper to fit all continuous models:
#   NS, SP, SP+, SPDE, GSEM, RSR (Stan or GAM)
# Returns:
#   - models:    list of fitted model objects
#   - estimates: named list of tibble/data.frame, one per covariate
# --------------------------------------------------------------------------- #

fit_spatial_models <- function(dat,
                               response,               # character
                               covariates,            # character vector
                               coords        = c("x", "y"),
                               family        = gaussian(),
                               k_sp          = 100,
                               method_gam    = "GCV.Cp",
                               rsr_engine    = c("stan", "gam"),
                               weights.trial = NULL,
                               stan_file     = "stan/rsr_gp_glmm_opt.stan") {
  
  rsr_engine <- match.arg(rsr_engine)
  
  stopifnot(
    "all covariates and response must be in the data" =
      all(c(response, covariates, coords) %in% names(dat)),
    "at least one covariate is required" = length(covariates) >= 1L
  )
  
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required.")
  }
  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("Package 'INLA' is required.")
  }
  if (!requireNamespace("tibble", quietly = TRUE)) {
    stop("Package 'tibble' is required.")
  }
  if (rsr_engine == "stan") {
    if (!requireNamespace("cmdstanr", quietly = TRUE)) {
      stop("Package 'cmdstanr' is required for RSR with Stan.")
    }
    if (!requireNamespace("posterior", quietly = TRUE)) {
      stop("Package 'posterior' is required for RSR with Stan.")
    }
  }
  
  # Make sure helper model definitions are available --------------------------
  
  if (!exists("fit_model_ns_glm")) {
    source("R/models/continuous_gam_models.R")
  }
  if (!exists("fit_model_spde")) {
    source("R/models/continuous_spde_inla.R")
  }
  if (rsr_engine == "stan" && !exists("fit_model_rsr")) {
    source("R/models/continuous_rsr_stan.R")
  }
  # For RSR-GAM we assume fit_rsr_gam() is defined in continuous_gam_models.R
  if (rsr_engine == "gam" && !exists("fit_rsr_gam")) {
    source("R/models/continuous_gam_models.R")
  }
  
  message("Fitting continuous spatial models ...")
  
  # 1) Null GLM --------------------------------------------------------------
  message("  - NS (non-spatial GLM)")
  ns_res <- fit_model_ns_glm(
    dat        = dat,
    response   = response,
    covariates = covariates,
    family     = family,
    weights    = weights.trial
  )
  m_null <- ns_res$fit
  
  # 2) Spatial GAM -----------------------------------------------------------
  message("  - SP (spatial GAM)")
  sp_res <- fit_model_spatial_gam(
    dat        = dat,
    response   = response,
    covariates = covariates,
    coords     = coords,
    family     = family,
    k_sp       = k_sp,
    method_gam = method_gam,
    weights    = weights.trial
  )
  m_sp <- sp_res$fit
  
  # 3) Spatial+ residuals ----------------------------------------------------
  message("  - Computing Spatial+ residuals")
  resid_info <- compute_spatial_plus_residuals(
    dat        = dat,
    covariates = covariates,
    coords     = coords,
    k_sp       = k_sp,
    method_gam = method_gam
  )
  
  # 4) Spatial+ model --------------------------------------------------------
  message("  - SP+ (Spatial+)")
  spplus_res <- fit_model_spatial_plus(
    dat        = dat,
    response   = response,
    covariates = covariates,
    coords     = coords,
    family     = family,
    k_sp       = k_sp,
    method_gam = method_gam,
    weights    = weights.trial,
    resid_info = resid_info
  )
  m_spplus    <- spplus_res$fit
  resid_names <- spplus_res$resid_names
  
  # 5) SPDE / INLA -----------------------------------------------------------
  message("  - SPDE (INLA)")
  spde_res <- fit_model_spde(
    dat           = dat,
    response      = response,
    covariates    = covariates,
    coords        = coords,
    family        = family,
    weights.trial = weights.trial
  )
  m_spde <- spde_res$fit
  
  # 6) GSEM (Gaussian only) --------------------------------------------------
  message("  - GSEM (if Gaussian)")
  gsem_res <- fit_model_gsem(
    dat        = dat,
    response   = response,
    family     = family,
    method_gam = method_gam,
    resid_info = resid_info
  )
  m_gsem <- gsem_res$fit
  
  # 7) RSR (Stan or GAM) -----------------------------------------------------
  if (rsr_engine == "stan") {
    message("  - RSR (Stan GP–GLMM)")
    rsr_res <- fit_model_rsr(
      dat           = dat,
      response      = response,
      covariates    = covariates,
      coords        = coords,
      family        = family,
      weights.trial = weights.trial,
      m_null        = m_null,
      stan_file     = stan_file
    )
    m_rsr          <- rsr_res$fit
    beta_draws_rsr <- rsr_res$beta_draws
    X_rsr_names    <- rsr_res$X_rsr_names
  } else {
    message("  - RSR (GAM-based RSR)")
    m_rsr <- fit_rsr_gam(
      dat        = dat,
      response   = response,
      covariates = covariates,
      coords     = coords,
      k_sp       = k_sp,
      family     = family,
      weights    = weights.trial,
      method     = method_gam
    )
    beta_draws_rsr <- NULL
    X_rsr_names    <- NULL
  }
  
  # --- Assemble estimates per covariate ------------------------------------
  
  get_ci_glm <- function(model, term) {
    ci <- tryCatch(stats::confint(model, parm = term), error = function(e) NULL)
    if (!is.null(ci)) {
      return(as.numeric(ci))
    }
    summ <- summary(model)$coefficients
    est  <- stats::coef(model)[term]
    se   <- summ[term, "Std. Error"]
    z    <- stats::qnorm(0.975)
    c(est - z * se, est + z * se)
  }
  
  get_ci_lm <- function(model, term) {
    ci <- tryCatch(stats::confint(model, parm = term), error = function(e) NULL)
    if (!is.null(ci)) {
      return(as.numeric(ci))
    }
    summ <- summary(model)$coefficients
    est  <- stats::coef(model)[term]
    se   <- summ[term, "Std. Error"]
    tval <- stats::qt(0.975, df = model$df.residual)
    c(est - tval * se, est + tval * se)
  }
  
  get_ci_gam <- function(model, term) {
    ci <- tryCatch(
      mgcv::confint.gam(model, parm = term, level = 0.95),
      error = function(e) NULL
    )
    if (!is.null(ci)) {
      if (is.matrix(ci)) {
        if (term %in% rownames(ci)) {
          return(as.numeric(ci[term, ]))
        }
        return(as.numeric(ci[1, ]))
      }
      return(as.numeric(ci))
    }
    summ <- summary(model)$p.table
    est  <- stats::coef(model)[term]
    se   <- summ[term, "Std. Error"]
    tval <- stats::qt(0.975, df = model$df.residual)
    c(est - tval * se, est + tval * se)
  }
  rsr_label <- if (rsr_engine == "stan") "RSR (Stan)" else "RSR (GAM)"
  
  estimates_list <- lapply(seq_along(covariates), function(i) {
    cov_name   <- covariates[i]
    resid_name <- resid_names[i]
    
    # 1. NS
    beta_null <- stats::coef(m_null)[cov_name]
    ci_null   <- get_ci_glm(m_null, cov_name)
    
    # 2. SP
    beta_sp <- stats::coef(m_sp)[cov_name]
    ci_sp   <- get_ci_gam(m_sp, cov_name)
    
    # 3. SPDE
    if (!is.null(m_spde)) {
      fixed <- m_spde$summary.fixed
      if (cov_name %in% rownames(fixed)) {
        beta_spde <- fixed[cov_name, "mean"]
        ci_spde   <- c(fixed[cov_name, "0.025quant"],
                       fixed[cov_name, "0.975quant"])
      } else {
        warning("Covariate '", cov_name, "' not found in SPDE fixed effects summary")
        beta_spde <- NA_real_
        ci_spde   <- c(NA_real_, NA_real_)
      }
    } else {
      beta_spde <- NA_real_
      ci_spde   <- c(NA_real_, NA_real_)
    }
    
    # 4. SP+
    beta_spplus <- stats::coef(m_spplus)[resid_name]
    ci_spplus   <- get_ci_gam(m_spplus, resid_name)
    
    # 5. GSEM
    if (!is.null(m_gsem)) {
      beta_gsem <- stats::coef(m_gsem)[resid_name]
      ci_gsem   <- get_ci_lm(m_gsem, resid_name)
    } else {
      beta_gsem <- NA_real_
      ci_gsem   <- c(NA_real_, NA_real_)
    }
    
    # 6. RSR
    if (rsr_engine == "stan") {
      idx <- match(cov_name, X_rsr_names)
      if (is.na(idx)) {
        stop("Covariate name '", cov_name, "' not found in Stan design matrix.")
      }
      post     <- beta_draws_rsr[, idx]
      beta_rsr <- mean(post)
      ci_rsr   <- as.numeric(stats::quantile(post, probs = c(0.025, 0.975)))
    } else {  # RSR-GAM
      beta_rsr <- stats::coef(m_rsr)[cov_name]
      ci_rsr   <- get_ci_gam(m_rsr, cov_name)
    }
    
    tibble::tibble(
      model = c("NS", "SP", "SPDE", "SP+", "GSEM", rsr_label),
      beta  = c(beta_null, beta_sp, beta_spde,
                beta_spplus, beta_gsem, beta_rsr),
      q025  = c(ci_null[1], ci_sp[1], ci_spde[1],
                ci_spplus[1], ci_gsem[1], ci_rsr[1]),
      q975  = c(ci_null[2], ci_sp[2], ci_spde[2],
                ci_spplus[2], ci_gsem[2], ci_rsr[2])
    )
  })
  names(estimates_list) <- covariates
  
  message("Done.")
  
  invisible(list(
    models = list(
      null         = m_null,
      spatial      = m_sp,
      spatial_plus = m_spplus,
      spde         = m_spde,
      gsem         = m_gsem,
      rsr          = m_rsr
    ),
    estimates = estimates_list
  ))
}
