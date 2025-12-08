# discrete_spectral_models.R ------------------------------------------------
# Moran eigenvector filtering + spectral eCAR models.
# --------------------------------------------------------------------------- #

fit_model_me <- function(df_data,
                         E,
                         W,
                         outcome   = "Y",
                         covariate = "X") {
  
  if (!requireNamespace("spdep", quietly = TRUE)) {
    stop("Package 'spdep' is required for Moran eigenvector filtering.")
  }
  
  f_gauss <- stats::as.formula(sprintf("%s ~ %s", outcome, covariate))
  
  catch <- try(
    spdep::ME(
      f_gauss,
      data   = df_data,
      family = "gaussian",
      listw  = spdep::mat2listw(W, style = "B", zero.policy = TRUE),
      alpha  = 0.05,
      stdev  = TRUE,
      verbose = TRUE
    ),
    silent = TRUE
  )
  
  if (inherits(catch, "try-error")) {
    model <- stats::glm(
      stats::as.formula(sprintf("%s ~ %s", outcome, covariate)),
      data   = df_data,
      family = stats::poisson(),
      offset = log(E)
    )
  } else {
    model <- stats::glm(
      stats::as.formula(sprintf("%s ~ %s + fitted(catch)", outcome, covariate)),
      data   = df_data,
      family = stats::poisson(),
      offset = log(E)
    )
  }
  
  list(
    name = "ME",
    fit  = model,
    beta = stats::coef(model)[covariate],
    q025 = stats::confint(model)[covariate, 1],
    q975 = stats::confint(model)[covariate, 2]
  )
}

fit_model_spectral <- function(df_data,
                               E,
                               W,
                               outcome   = "Y",
                               covariate = "X") {
  
  if (!requireNamespace("eCAR", quietly = TRUE)) {
    stop("Package 'eCAR' is required for spectral eCAR models.")
  }
  
  sm <- eCAR::semipar.eCAR.Leroux(
    y     = df_data[[outcome]],
    x     = df_data[[covariate]],
    W     = W,
    E     = E,
    model = "Poisson",
    verbose = FALSE
  )
  
  # keep your original log transform
  sm$beta_omega <- log(sm$beta_omega)
  
  idx    <- c(250, 500, 750, 1000)
  labels <- c("Spectral25", "Spectral50", "Spectral75", "Spectral100")
  
  rows <- lapply(seq_along(idx), function(i) {
    k <- idx[i]
    data.frame(
      model = labels[i],
      beta  = sm$beta_omega$beta.mn[k],
      q025  = sm$beta_omega$beta.q025[k],
      q975  = sm$beta_omega$beta.q975[k],
      stringsAsFactors = FALSE
    )
  })
  
  do.call(rbind, rows)
}
