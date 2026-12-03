# Double spatial regression (Wiecha, Hoppin, and Reich).
# Refit each Gaussian-process nuisance model on the training folds before
# regressing the held-out outcome residuals on the exposure residuals.

fit_model_dsr <- function(dat,
                          response,
                          exposures,
                          coords = c("x", "y"),
                          adjustment = character(),
                          folds = NULL,
                          K = 5L,
                          seed = 1L,
                          covfun_name = "matern_isotropic") {
  if (!requireNamespace("GpGp", quietly = TRUE)) {
    stop("Package 'GpGp' is required for DSR.")
  }
  required <- c(response, exposures, coords, adjustment)
  if (!all(required %in% names(dat))) {
    stop("DSR variables missing from data: ",
         paste(setdiff(required, names(dat)), collapse = ", "))
  }

  y <- as.numeric(dat[[response]])
  D <- as.matrix(dat[, exposures, drop = FALSE])
  S <- as.matrix(dat[, coords, drop = FALSE])
  C <- if (length(adjustment)) {
    as.matrix(dat[, adjustment, drop = FALSE])
  } else {
    matrix(numeric(0), nrow(dat), 0L)
  }
  storage.mode(D) <- storage.mode(S) <- storage.mode(C) <- "double"
  n <- length(y)
  p <- ncol(D)
  if (n < 2L * K || K < 2L) stop("DSR requires at least two observations per fold.")
  if (any(!is.finite(c(y, D, S, C)))) stop("DSR inputs must all be finite.")

  if (is.null(folds)) {
    set.seed(seed)
    folds <- sample(rep(seq_len(K), length.out = n))
  }
  if (length(folds) != n || !setequal(unique(folds), seq_len(K))) {
    stop("DSR folds must assign every row to each integer fold from 1 through K.")
  }

  y_hat <- rep(NA_real_, n)
  d_hat <- matrix(NA_real_, n, p, dimnames = list(NULL, exposures))

  for (k in seq_len(K)) {
    train <- folds != k
    test <- !train
    C_train <- C[train, , drop = FALSE]
    C_test <- C[test, , drop = FALSE]

    X_y_train <- cbind(intercept = 1, D[train, , drop = FALSE], C_train)
    X_y_test <- cbind(intercept = 1,
                      matrix(0, sum(test), p, dimnames = list(NULL, exposures)),
                      C_test)
    fit_y <- GpGp::fit_model(
      y = y[train], locs = S[train, , drop = FALSE], X = X_y_train,
      covfun_name = covfun_name, silent = TRUE
    )
    y_hat[test] <- GpGp::predictions(
      fit_y, locs_pred = S[test, , drop = FALSE], X_pred = X_y_test
    )

    X_d_train <- cbind(intercept = 1, C_train)
    X_d_test <- cbind(intercept = 1, C_test)
    for (j in seq_len(p)) {
      fit_d <- GpGp::fit_model(
        y = D[train, j], locs = S[train, , drop = FALSE], X = X_d_train,
        covfun_name = covfun_name, silent = TRUE
      )
      d_hat[test, j] <- GpGp::predictions(
        fit_d, locs_pred = S[test, , drop = FALSE], X_pred = X_d_test
      )
    }
  }

  if (any(!is.finite(c(y_hat, d_hat)))) stop("DSR produced non-finite nuisance predictions.")
  v_hat <- D - d_hat
  r_hat <- y - y_hat
  cross_vd <- crossprod(v_hat, D)
  if (qr(cross_vd)$rank != p) stop("DSR score denominator is rank deficient.")
  beta <- as.numeric(solve(cross_vd, crossprod(v_hat, r_hat)))
  names(beta) <- exposures

  score <- v_hat * as.numeric(r_hat - D %*% beta)
  J <- -cross_vd / n
  B <- crossprod(score) / n
  J_inv <- solve(J)
  variance <- J_inv %*% B %*% t(J_inv) / n
  dimnames(variance) <- list(exposures, exposures)
  se <- sqrt(diag(variance))
  residual_fraction <- colSums(v_hat^2) /
    colSums(sweep(D, 2L, colMeans(D), "-")^2)

  list(
    name = "DSR",
    estimate = beta,
    se = se,
    lower = beta - stats::qnorm(0.975) * se,
    upper = beta + stats::qnorm(0.975) * se,
    interval_type = "CI",
    variance = variance,
    folds = as.integer(folds),
    y_hat = y_hat,
    d_hat = d_hat,
    y_residual = r_hat,
    exposure_residual = v_hat,
    residual_exposure_fraction = residual_fraction,
    nuisance_rmse_y = sqrt(mean(r_hat^2)),
    nuisance_rmse_x = sqrt(colMeans(v_hat^2)),
    score_denominator = cross_vd,
    covfun_name = covfun_name,
    seed = seed,
    departure = paste(
      "Matches the cited primary dml_fit estimating equation and sandwich variance;",
      "uses its refit=TRUE route so GP nuisance models are trained within each fold."
    )
  )
}
