# discrete_glm_ngspatial.R --------------------------------------------------
# Non-spatial GLM and ngspatial-based models (HH, BSF) for areal Poisson data.
# --------------------------------------------------------------------------- #

# Helper to extract beta and credible interval from ngspatial model fit
.extract_ngspatial_beta_interval <- function(fit, covariate, alpha = 0.05) {
  # 1) Try to get HPD interval from summary() output (if it returns a table)
  s <- try(suppressWarnings(summary(fit, alpha = alpha)), silent = TRUE)

  tab <- NULL
  if (!inherits(s, "try-error")) {
    if (is.list(s) && !is.null(s$coefficients)) tab <- s$coefficients
    if (is.null(tab) && (is.matrix(s) || is.data.frame(s))) tab <- as.matrix(s)
  }

  if (!is.null(tab) && all(c("Lower", "Upper") %in% colnames(tab))) {
    if (!(covariate %in% rownames(tab))) stop("Covariate not found in summary table.")
    return(list(
      beta = stats::coef(fit)[covariate],
      q025 = unname(tab[covariate, "Lower"]),
      q975 = unname(tab[covariate, "Upper"])
    ))
  }

  # 2) Fallback: compute HPD from posterior draws returned by ngspatial
  if (is.null(fit$beta.sample)) stop("No beta.sample found; cannot compute posterior interval.")
  if (!requireNamespace("coda", quietly = TRUE)) {
    stop("Package 'coda' is required to compute HPD intervals from posterior samples.")
  }

  samp <- fit$beta.sample
  cn <- colnames(samp)
  if (is.null(cn)) cn <- names(stats::coef(fit))
  j <- match(covariate, cn)
  if (is.na(j)) stop("Covariate not found in beta.sample columns.")

  hpd <- coda::HPDinterval(coda::as.mcmc(samp[, j]), prob = 1 - alpha)

  list(
    beta = stats::coef(fit)[covariate],
    q025 = unname(hpd[1, "lower"]),
    q975 = unname(hpd[1, "upper"])
  )
}



fit_model_ns_poisson <- function(df_data,
                                 E,
                                 outcome   = "Y",
                                 covariate = "X") {
  
  f <- stats::as.formula(sprintf("%s ~ %s", outcome, covariate))
  
  model <- stats::glm(
    f,
    data   = df_data,
    family = stats::poisson(),
    offset = log(E)
  )
  
  list(
    name = "NS",
    fit  = model,
    beta = stats::coef(model)[covariate],
    q025 = stats::confint(model)[covariate, 1],
    q975 = stats::confint(model)[covariate, 2]
  )
}

fit_model_hh <- function(df_data,
                         E,
                         W,
                         outcome   = "Y",
                         covariate = "X",
                         attractive = 10,
                         minit      = 2000,
                         maxit      = 10000) {
  
  if (!requireNamespace("ngspatial", quietly = TRUE)) {
    stop("Package 'ngspatial' is required for the HH model.")
  }
  
  f <- stats::as.formula(sprintf("%s ~ %s + offset(log(E))", outcome, covariate))
  
  model <- ngspatial::sparse.sglmm(
    f,
    data      = df_data,
    family    = "poisson",
    A         = W,
    attractive = attractive,
    method    = "RSR",
    verbose   = TRUE,
    minit     = minit,
    maxit     = maxit,
    hyper     = list(a.h = 0.01, b.h = 100, sigma.b = 100)
  )
  
  ci <- .extract_ngspatial_beta_interval(model, covariate)
  list(
    name = "HH",
    fit  = model,
    beta = ci$beta,
    q025 = ci$q025,
    q975 = ci$q975
  )
}

fit_model_bsf <- function(df_data,
                          E,
                          W,
                          outcome   = "Y",
                          covariate = "X",
                          attractive = 10,
                          minit      = 2000,
                          maxit      = 10000) {
  
  if (!requireNamespace("ngspatial", quietly = TRUE)) {
    stop("Package 'ngspatial' is required for the BSF model.")
  }
  
  f <- stats::as.formula(sprintf("%s ~ %s + offset(log(E))", outcome, covariate))
  
  model <- ngspatial::sparse.sglmm(
    f,
    data      = df_data,
    family    = "poisson",
    A         = W,
    attractive = attractive,
    method    = "BSF",
    verbose   = TRUE,
    minit     = minit,
    maxit     = maxit,
    hyper     = list(a.h = 0.01, b.h = 100, sigma.b = 100)
  )
  
  ci <- .extract_ngspatial_beta_interval(model, covariate)
  list(
    name = "BSF",
    fit  = model,
    beta = ci$beta,
    q025 = ci$q025,
    q975 = ci$q975
  )
}
