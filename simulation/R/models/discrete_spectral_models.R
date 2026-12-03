# discrete_spectral_models.R ------------------------------------------------
# Moran eigenvector filtering + spectral eCAR models.
# --------------------------------------------------------------------------- #

.me_base_residual_moran <- function(df_data,
                                    E,
                                    W,
                                    outcome,
                                    covariate,
                                    nsim = 99L,
                                    stdev = TRUE) {
  if (!requireNamespace("boot", quietly = TRUE)) {
    stop("Package 'boot' is required for the MEF permutation test.")
  }
  listw <- spdep::mat2listw(W, style = "B", zero.policy = TRUE)
  listw <- spdep::listw2U(listw)
  sW <- methods::as(listw, "CsparseMatrix")
  n <- nrow(df_data)
  S0 <- spdep::Szero(listw)
  X <- stats::model.matrix(stats::reformulate(covariate), data = df_data)
  fit <- stats::glm.fit(
    x = X, y = df_data[[outcome]], family = stats::poisson(), offset = log(E)
  )
  residual <- fit$y - fit$fitted.values
  cpvar <- drop(crossprod(residual))
  statistic <- function(values, indices, sW, n, S0, cpvar) {
    values <- values[indices]
    as.numeric((n / S0) * crossprod(sW %*% values, values) / cpvar)
  }
  permutation <- boot::boot(
    residual, statistic = statistic, R = nsim, sim = "permutation",
    sW = sW, n = n, S0 = S0, cpvar = cpvar
  )
  estimate <- as.numeric(permutation$t0)
  if (stdev) {
    z_value <- as.numeric(
      (estimate - mean(permutation$t)) / sqrt(stats::var(permutation$t))
    )
    p_value <- as.numeric(stats::pnorm(abs(z_value), lower.tail = FALSE))
  } else {
    z_value <- NA_real_
    p_value <- as.numeric((sum(permutation$t >= estimate) + 1) / (nsim + 1))
  }
  list(estimate = estimate, statistic = z_value, p.value = p_value, fit = fit)
}

fit_model_me <- function(df_data,
                         E,
                         W,
                         outcome   = "Y",
                         covariate = "X",
                         seed = 1L,
                         alpha = 0.05,
                         nsim = 99L,
                         stdev = TRUE) {

  if (!requireNamespace("spatialreg", quietly = TRUE)) {
    stop("Package 'spatialreg' is required for Moran eigenvector filtering.")
  }
  if (!requireNamespace("spdep", quietly = TRUE)) {
    stop("Package 'spdep' is required for Moran eigenvector filtering.")
  }

  f_gauss <- stats::as.formula(sprintf("%s ~ %s", outcome, covariate))
  base_model <- stats::glm(
    f_gauss, data = df_data, family = stats::poisson(), offset = log(E)
  )

  set.seed(seed)
  base_moran <- .me_base_residual_moran(
    df_data, E, W, outcome, covariate, nsim = nsim, stdev = stdev
  )
  set.seed(seed)
  me_result <- tryCatch(
    spatialreg::ME(
      f_gauss,
      data   = df_data,
      family = stats::poisson(),
      offset = log(E),
      listw  = spdep::mat2listw(W, style = "B", zero.policy = TRUE),
      alpha  = alpha,
      nsim   = nsim,
      stdev  = stdev,
      verbose = FALSE,
      zero.policy = TRUE
    ),
    error = identity
  )
  if (inherits(me_result, "error")) {
    exact_no_selection <- identical(
      conditionMessage(me_result), "base correlation larger than alpha"
    )
    if (!exact_no_selection || !is.finite(base_moran$p.value) ||
        base_moran$p.value <= alpha) {
      stop("Moran eigenvector selection failed: ",
           conditionMessage(me_result), call. = FALSE)
    }
    ci <- stats::confint(base_model, parm = covariate)
    return(list(
      name = "MEF",
      method = "MEF",
      success = TRUE,
      fit = base_model,
      beta = stats::coef(base_model)[covariate],
      se = summary(base_model)$coefficients[covariate, "Std. Error"],
      q025 = ci[1],
      q975 = ci[2],
      interval_type = "CI",
      selection = NULL,
      selection_status = "no_eigenvectors_required",
      base_residual_moran_p = base_moran$p.value,
      basis = matrix(numeric(0), nrow = nrow(df_data), ncol = 0L),
      basis_rank = 0L,
      alpha = alpha,
      nsim = nsim,
      stdev = stdev,
      seed = seed
    ))
  }
  catch <- me_result
  package_base_p <- as.numeric(catch$selection[1, "pr(ZI)"])
  if (!isTRUE(all.equal(package_base_p, base_moran$p.value, tolerance = 1e-12))) {
    stop("MEF base residual Moran p-value did not reproduce the package result.")
  }
  basis <- as.matrix(catch$vectors)
  basis_names <- paste0(".ME", seq_len(ncol(basis)))
  colnames(basis) <- basis_names
  df_fit <- as.data.frame(df_data)
  df_fit[basis_names] <- basis
  f_fit <- stats::reformulate(c(covariate, basis_names), outcome)
  model <- stats::glm(
    f_fit, data = df_fit, family = stats::poisson(), offset = log(E)
  )
  ci <- stats::confint(model, parm = covariate)

  list(
    name = "MEF",
    method = "MEF",
    success = TRUE,
    fit  = model,
    beta = stats::coef(model)[covariate],
    se   = summary(model)$coefficients[covariate, "Std. Error"],
    q025 = ci[1],
    q975 = ci[2],
    interval_type = "CI",
    selection = catch,
    selection_status = "eigenvectors_selected",
    base_residual_moran_p = base_moran$p.value,
    basis = basis,
    basis_rank = qr(basis)$rank,
    alpha = alpha,
    nsim = nsim,
    stdev = stdev,
    seed = seed
  )
}

fit_model_spectral <- function(df_data,
                               E,
                               W,
                               outcome   = "Y",
                               covariate = "X",
                               seed = 1L,
                               frequencies = c(low = 0.10, mid = 0.50, high = 0.90)) {

  if (!requireNamespace("eCAR", quietly = TRUE)) {
    stop("Package 'eCAR' is required for spectral eCAR models.")
  }

  set.seed(seed)
  sm <- eCAR::semipar.eCAR.Leroux(
    y     = df_data[[outcome]],
    x     = df_data[[covariate]],
    W     = W,
    E     = E,
    model = "Poisson",
    verbose = FALSE
  )

  path <- as.data.frame(sm$beta_omega)
  required <- c("beta.mn", "beta.q025", "beta.q975", "omega")
  if (!all(required %in% names(path))) {
    stop("Unexpected eCAR beta_omega schema: ", paste(names(path), collapse = ", "))
  }
  if (any(path[, required[1:3]] <= 0, na.rm = TRUE)) {
    stop("eCAR returned non-positive exponentiated coefficient summaries.")
  }
  path$estimate <- log(path$beta.mn)
  path$lower <- log(path$beta.q025)
  path$upper <- log(path$beta.q975)
  path$spectral_index <- seq_len(nrow(path))
  path$eigenvalue <- path$omega
  zero_tol <- sqrt(.Machine$double.eps) * max(1, max(abs(path$eigenvalue)))
  path <- path[abs(path$eigenvalue) > zero_tol, , drop = FALSE]
  path <- path[order(path$eigenvalue, path$spectral_index), , drop = FALSE]
  path$normalized_frequency <- if (nrow(path) == 1L) 0 else
    (seq_len(nrow(path)) - 1) / (nrow(path) - 1)
  rownames(path) <- NULL

  chosen <- lapply(seq_along(frequencies), function(i) {
    j <- which.min(abs(path$normalized_frequency - frequencies[i]))
    data.frame(
      model = paste0("eCAR_", names(frequencies)[i]),
      beta = path$estimate[j],
      q025 = path$lower[j],
      q975 = path$upper[j],
      normalized_frequency = path$normalized_frequency[j],
      spectral_index = path$spectral_index[j],
      eigenvalue = path$eigenvalue[j],
      stringsAsFactors = FALSE
    )
  })

  list(
    name = "eCAR",
    fit = sm,
    path = path[, c("spectral_index", "eigenvalue", "normalized_frequency",
                    "estimate", "lower", "upper")],
    selected = do.call(rbind, chosen),
    effect_scale = "log_rate_coefficient",
    interval_type = "CrI",
    seed = seed,
    path_definition = "eCAR 1000-point omega interpolation grid with null endpoint removed"
  )
}
