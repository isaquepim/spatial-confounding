# discrete_glm_ngspatial.R --------------------------------------------------
# Non-spatial GLM and ngspatial-based models (HH, BSF) for areal Poisson data.
# --------------------------------------------------------------------------- #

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
  
  list(
    name = "HH",
    fit  = model,
    beta = stats::coef(model)[covariate],
    q025 = stats::confint(model)[covariate, 1],
    q975 = stats::confint(model)[covariate, 2]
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
  
  list(
    name = "BSF",
    fit  = model,
    beta = stats::coef(model)[covariate],
    q025 = stats::confint(model)[covariate, 1],
    q975 = stats::confint(model)[covariate, 2]
  )
}
