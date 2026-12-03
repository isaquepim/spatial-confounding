# discrete_glm_ngspatial.R --------------------------------------------------
# Non-spatial GLM and ngspatial-based models (HH, BSF) for areal Poisson data.
# --------------------------------------------------------------------------- #

# Helper to extract beta and HPD interval from ngspatial posterior draws
.extract_ngspatial_beta_interval <- function(fit, covariate, alpha = 0.05) {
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
    se = stats::sd(samp[, j]),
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
    se   = summary(model)$coefficients[covariate, "Std. Error"],
    q025 = stats::confint(model)[covariate, 1],
    q975 = stats::confint(model)[covariate, 2],
    interval_type = "CI"
  )
}

fit_model_hh <- function(df_data,
                         E,
                         W,
                         outcome   = "Y",
                         covariate = "X",
                         attractive = 10,
                         repulsive  = 0,
                         minit      = 2000,
                         maxit      = 10000,
                         tol        = 0.01,
                         sigma_s    = 0.04,
                         seed       = 1L,
                         verbose    = FALSE,
                         enforce_beta_diagnostic = TRUE) {

  if (!requireNamespace("ngspatial", quietly = TRUE)) {
    stop("Package 'ngspatial' is required for the HH model.")
  }

  f <- stats::as.formula(sprintf("%s ~ %s + offset(log(E))", outcome, covariate))

  set.seed(seed)
  timing <- system.time({
    model <- ngspatial::sparse.sglmm(
      f,
      data      = df_data,
      family    = "poisson",
      A         = W,
      attractive = attractive,
      repulsive = repulsive,
      method    = "RSR",
      verbose   = verbose,
      minit     = minit,
      maxit     = maxit,
      tol       = tol,
      tune      = list(sigma.s = sigma_s),
      x         = TRUE,
      hyper     = list(a.h = 0.01, b.h = 100, sigma.b = 100)
    )
  })
  beta_j <- match(covariate, names(model$beta.mcse))
  beta_mcse <- model$beta.mcse[beta_j]
  beta_sd <- stats::sd(model$beta.sample[, beta_j])
  if (enforce_beta_diagnostic && (!is.finite(beta_mcse) || !is.finite(beta_sd) ||
      beta_mcse > max(tol, 0.1 * beta_sd))) {
    stop(sprintf(
      "HH ngspatial sampler did not yield an adequate covariate draw by %d iterations; beta MCSE %.6g and posterior SD %.6g.",
      model$iter, beta_mcse, beta_sd
    ))
  }
  mcse <- c(model$beta.mcse, model$gamma.mcse, model$tau.s.mcse)
  Q <- crossprod(model$M, (diag(rowSums(W)) - W) %*% model$M)

  ci <- .extract_ngspatial_beta_interval(model, covariate)
  list(
    name = "HH",
    fit  = model,
    beta = ci$beta,
    se   = ci$se,
    q025 = ci$q025,
    q975 = ci$q975,
    interval_type = "CrI",
    basis = model$M,
    basis_rank = qr(model$M)$rank,
    basis_precision = Q,
    tau = model$tau.s.est,
    method_argument = "RSR",
    attractive = attractive,
    repulsive = repulsive,
    heterogeneity_effects = !is.null(model$delta.sample),
    sigma_s = model$tune$sigma.s,
    sigma_h = if (is.null(model$tune$sigma.h)) NA_real_ else model$tune$sigma.h,
    minit = minit,
    maxit = maxit,
    tol = tol,
    iterations = model$iter,
    beta_acceptance = model$beta.accept,
    gamma_acceptance = model$gamma.accept,
    beta_mcse = beta_mcse,
    max_mcse = max(mcse, na.rm = TRUE),
    all_mcse_met = all(is.finite(mcse)) && all(mcse <= tol),
    elapsed_seconds = unname(timing[["elapsed"]]),
    cpu_seconds = unname(timing[["user.self"]] + timing[["sys.self"]]),
    seed = seed
  )
}

fit_model_bsf <- function(df_data,
                          E,
                          W,
                          outcome   = "Y",
                          covariate = "X",
                          attractive = 10,
                          repulsive  = 0,
                          minit      = 2000,
                          maxit      = 10000,
                          tol        = 0.01,
                          sigma_s    = 0.04,
                          seed       = 1L,
                          verbose    = FALSE,
                          enforce_beta_diagnostic = TRUE) {

  if (!requireNamespace("ngspatial", quietly = TRUE)) {
    stop("Package 'ngspatial' is required for the BSF model.")
  }

  f <- stats::as.formula(sprintf("%s ~ %s + offset(log(E))", outcome, covariate))

  set.seed(seed)
  timing <- system.time({
    model <- ngspatial::sparse.sglmm(
      f,
      data      = df_data,
      family    = "poisson",
      A         = W,
      attractive = attractive,
      repulsive = repulsive,
      method    = "BSF",
      verbose   = verbose,
      minit     = minit,
      maxit     = maxit,
      tol       = tol,
      tune      = list(sigma.s = sigma_s),
      x         = TRUE,
      hyper     = list(a.h = 0.01, b.h = 100, sigma.b = 100)
    )
  })
  beta_j <- match(covariate, names(model$beta.mcse))
  beta_mcse <- model$beta.mcse[beta_j]
  beta_sd <- stats::sd(model$beta.sample[, beta_j])
  if (enforce_beta_diagnostic && (!is.finite(beta_mcse) || !is.finite(beta_sd) ||
      beta_mcse > max(tol, 0.1 * beta_sd))) {
    stop(sprintf(
      "BSF ngspatial sampler did not yield an adequate covariate draw by %d iterations; beta MCSE %.6g and posterior SD %.6g.",
      model$iter, beta_mcse, beta_sd
    ))
  }
  mcse <- c(model$beta.mcse, model$gamma.mcse, model$tau.s.mcse)
  Q <- crossprod(model$M, (diag(rowSums(W)) - W) %*% model$M)

  ci <- .extract_ngspatial_beta_interval(model, covariate)
  list(
    name = "BSF",
    fit  = model,
    beta = ci$beta,
    se   = ci$se,
    q025 = ci$q025,
    q975 = ci$q975,
    interval_type = "CrI",
    basis = model$M,
    basis_rank = qr(model$M)$rank,
    basis_precision = Q,
    tau = model$tau.s.est,
    method_argument = "BSF",
    attractive = attractive,
    repulsive = repulsive,
    heterogeneity_effects = !is.null(model$delta.sample),
    sigma_s = model$tune$sigma.s,
    sigma_h = if (is.null(model$tune$sigma.h)) NA_real_ else model$tune$sigma.h,
    minit = minit,
    maxit = maxit,
    tol = tol,
    iterations = model$iter,
    beta_acceptance = model$beta.accept,
    gamma_acceptance = model$gamma.accept,
    beta_mcse = beta_mcse,
    max_mcse = max(mcse, na.rm = TRUE),
    all_mcse_met = all(is.finite(mcse)) && all(mcse <= tol),
    elapsed_seconds = unname(timing[["elapsed"]]),
    cpu_seconds = unname(timing[["user.self"]] + timing[["sys.self"]]),
    seed = seed
  )
}
