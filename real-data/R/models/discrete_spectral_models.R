# discrete_spectral_models.R ------------------------------------------------
# Moran eigenvector filtering + spectral eCAR models.
# --------------------------------------------------------------------------- #

fit_model_me <- function(df_data,
                         E,
                         W,
                         outcome   = "Y",
                         covariate = "X",
                         alpha = 0.05,
                         nsim = 99L,
                         selection_seed = 2602001L,
                         verbose = FALSE) {

  if (!requireNamespace("spdep", quietly = TRUE) ||
      !requireNamespace("spatialreg", quietly = TRUE)) {
    stop("Packages 'spdep' and 'spatialreg' are required for Moran eigenvector filtering.")
  }

  stopifnot(
    all(c(outcome, covariate) %in% names(df_data)),
    length(E) == nrow(df_data),
    is.matrix(W),
    nrow(W) == nrow(df_data),
    ncol(W) == nrow(df_data),
    all(is.finite(E)),
    all(E > 0),
    all(is.finite(df_data[[outcome]])),
    all(df_data[[outcome]] >= 0),
    all(abs(df_data[[outcome]] - round(df_data[[outcome]])) < 1e-8)
  )

  formula <- stats::reformulate(covariate, response = outcome)
  listw <- spdep::mat2listw(W, style = "B", zero.policy = TRUE)

  old_seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (old_seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (old_seed_exists) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(selection_seed)

  selection_error <- NULL
  selection <- tryCatch(
    spatialreg::ME(
      formula,
      data = df_data,
      family = stats::poisson(),
      offset = log(E),
      listw = listw,
      alpha = alpha,
      nsim = nsim,
      stdev = TRUE,
      zero.policy = TRUE,
      verbose = verbose
    ),
    error = function(error) {
      selection_error <<- conditionMessage(error)
      NULL
    }
  )

  no_basis_required <- identical(selection_error, "base correlation larger than alpha")
  if (is.null(selection) && !no_basis_required) {
    stop("Moran eigenvector selection failed: ", selection_error, call. = FALSE)
  }

  analysis_data <- df_data
  selected_terms <- character()
  if (!is.null(selection)) {
    selected_terms <- colnames(selection$vectors)
    analysis_data[selected_terms] <- selection$vectors
  }
  outcome_formula <- stats::reformulate(
    c(covariate, selected_terms),
    response = outcome
  )
  model <- stats::glm(
    outcome_formula,
    data = analysis_data,
    family = stats::poisson(),
    offset = log(E)
  )

  coefficient_table <- summary(model)$coefficients
  estimate <- stats::coef(model)[covariate]
  standard_error <- coefficient_table[covariate, "Std. Error"]
  z <- stats::qnorm(0.975)

  list(
    name = "ME",
    fit = model,
    selection = selection,
    selection_status = if (no_basis_required) "no_basis_required" else "selected",
    selection_family = "poisson",
    selection_offset = "log(E)",
    selection_seed = as.integer(selection_seed),
    selected_eigenvectors = selected_terms,
    beta = estimate,
    q025 = estimate - z * standard_error,
    q975 = estimate + z * standard_error
  )
}

fit_model_spectral <- function(df_data,
                               E,
                               W,
                               outcome   = "Y",
                               covariate = "X",
                               num_threads_inla = "1:1") {

  if (!requireNamespace("eCAR", quietly = TRUE)) {
    stop("Package 'eCAR' is required for spectral eCAR models.")
  }

  sm <- eCAR::semipar.eCAR.Leroux(
    y     = df_data[[outcome]],
    x     = df_data[[covariate]],
    W     = W,
    E     = E,
    model = "Poisson",
    num.threads.inla = num_threads_inla,
    verbose = FALSE
  )

  list(
    name = "Spectral",
    fit = sm,
    estimates = extract_ecar_spectral_path(sm, effect_scale = "link")
  )
}


extract_ecar_spectral_path <- function(fit,
                                       effect_scale = c("link", "rate_ratio"),
                                       interval_level = 0.95) {
  effect_scale <- match.arg(effect_scale)
  required_path <- c("beta.mn", "beta.q025", "beta.q975", "omega")

  if (!is.list(fit) || !is.data.frame(fit$beta_omega) ||
      !all(required_path %in% names(fit$beta_omega))) {
    stop("The eCAR fit does not contain the documented beta_omega path schema.")
  }

  path <- fit$beta_omega
  n_path <- nrow(path)
  if (n_path < 2L || any(!is.finite(path$omega))) {
    stop("The eCAR beta_omega path must contain at least two finite omega values.")
  }
  if (is.unsorted(path$omega, strictly = FALSE)) {
    stop("The eCAR omega grid must be nondecreasing.")
  }

  if (effect_scale == "link") {
    draws <- fit$posterior_draws
    if (!is.list(draws) || is.null(draws$B.pred) ||
        is.null(draws$postsample.beta)) {
      stop("Link-scale extraction requires eCAR spline bases and coefficient draws.")
    }

    basis <- as.matrix(draws$B.pred)
    coef_draws <- as.matrix(draws$postsample.beta)
    supported <- which(colSums(abs(basis)) > 0)
    if (nrow(basis) != n_path || length(supported) != nrow(coef_draws)) {
      stop("The eCAR spline basis and posterior coefficient draws are misaligned.")
    }

    path_draws <- basis[, supported, drop = FALSE] %*% coef_draws
    estimate <- rowMeans(path_draws)
    std_error <- apply(path_draws, 1L, stats::sd)
    alpha <- (1 - interval_level) / 2
    interval <- t(apply(
      path_draws,
      1L,
      stats::quantile,
      probs = c(alpha, 1 - alpha),
      names = FALSE
    ))
  } else {
    estimate <- path$beta.mn
    std_error <- rep(NA_real_, n_path)
    interval <- cbind(path$beta.q025, path$beta.q975)
  }

  data.frame(
    model = "Spectral",
    target = "beta_omega",
    term = "X",
    effect_scale = effect_scale,
    estimate = as.numeric(estimate),
    std_error = as.numeric(std_error),
    lower = as.numeric(interval[, 1L]),
    upper = as.numeric(interval[, 2L]),
    interval_level = interval_level,
    interval_type = "credible_equal_tail",
    interval_method = "eCAR posterior spline draws",
    omega = as.numeric(path$omega),
    frequency_fraction = (seq_len(n_path) - 1) / (n_path - 1),
    stringsAsFactors = FALSE
  )
}
