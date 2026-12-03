# Statistical simulation helpers -------------------------------------------
# The estimator is fitted to the simulated response. The known conditional
# mean is saved separately for the comparison references in the supplement.

simulation_scenarios <- function() {
  data.frame(
    scenario = c("no_confounding", "matched_scales", "exposure_finer",
                 "confounder_finer", "orthogonal_residual"),
    a = c(0, 0.7, 0.7, 0.7, NA_real_),
    point_r_u = c(0.20, 0.20, 0.40, 0.08, 0.20),
    point_r_v = c(0.20, 0.20, 0.08, 0.40, 0.20),
    areal_rho_u = c(0.80, 0.80, 0.95, 0.20, 0.80),
    areal_rho_v = c(0.80, 0.80, 0.20, 0.95, 0.80),
    stringsAsFactors = FALSE
  )
}

simulation_seed <- function(support, scenario, replication,
                            master_seed = 20260904L) {
  support_index <- match(support, c("point", "areal"))
  scenario_index <- match(scenario, simulation_scenarios()$scenario)
  if (is.na(support_index) || is.na(scenario_index) || replication < 1L) {
    stop("Invalid support, scenario, or replication for deterministic seed.")
  }
  as.integer(master_seed + support_index * 100000L + scenario_index * 1000L + replication)
}

standardize_sim <- function(z) {
  s <- stats::sd(z)
  if (!is.finite(s) || s <= 0) stop("Cannot standardize a constant or non-finite vector.")
  (z - mean(z)) / s
}

matern32_covariance <- function(coords, range) {
  if (!is.finite(range) || range <= 0) stop("Matérn range must be positive.")
  d <- as.matrix(stats::dist(as.matrix(coords)))
  z <- sqrt(3) * d / range
  Sigma <- (1 + z) * exp(-z)
  diag(Sigma) <- 1
  Sigma
}

draw_gaussian_field <- function(Sigma) {
  R <- chol(Sigma)
  as.numeric(crossprod(R, stats::rnorm(nrow(Sigma))))
}

orthogonal_spatial_effect <- function(Sigma, X, tolerance = 1e-8) {
  Z <- cbind(intercept = 1, X = X)
  w0 <- draw_gaussian_field(Sigma)
  middle <- crossprod(Z, Sigma %*% Z)
  correction <- Sigma %*% Z %*% solve(middle, crossprod(Z, w0))
  w_perp <- standardize_sim(as.numeric(w0 - correction))
  err <- max(abs(crossprod(Z, w_perp)))
  if (!is.finite(err) || err >= tolerance) {
    stop(sprintf("Orthogonal residual check failed: %.12g >= %.12g.", err, tolerance))
  }
  list(effect = w_perp, error = err)
}

generate_point_dataset <- function(scenario, replication, n = 200L,
                                   beta = 0.5, master_seed = 20260904L) {
  spec <- simulation_scenarios()
  row <- spec[match(scenario, spec$scenario), , drop = FALSE]
  if (!nrow(row)) stop("Unknown point scenario: ", scenario)
  seed <- simulation_seed("point", scenario, replication, master_seed)
  set.seed(seed)
  coords <- cbind(coord_x = stats::runif(n), coord_y = stats::runif(n))
  Sigma_u <- matern32_covariance(coords, row$point_r_u)

  if (scenario == "orthogonal_residual") {
    h <- standardize_sim(draw_gaussian_field(Sigma_u))
    xi <- stats::rnorm(n)
    X <- sqrt(0.5) * h + sqrt(0.5) * xi
    ortho <- orthogonal_spatial_effect(Sigma_u, X)
    u <- ortho$effect
    orthogonality_error <- ortho$error
  } else {
    Sigma_v <- matern32_covariance(coords, row$point_r_v)
    u <- standardize_sim(draw_gaussian_field(Sigma_u))
    v <- standardize_sim(draw_gaussian_field(Sigma_v))
    h <- standardize_sim(row$a * u + sqrt(1 - row$a^2) * v)
    X <- sqrt(0.5) * h + sqrt(0.5) * stats::rnorm(n)
    orthogonality_error <- NA_real_
  }

  mu <- beta * X + u
  Y <- mu + stats::rnorm(n)
  dataset_id <- sprintf("point_%s_%04d", scenario, replication)
  list(
    data = data.frame(row_id = seq_len(n), coord_x = coords[, 1],
                      coord_y = coords[, 2], X = X, Y = Y),
    u = u, mu = mu, Sigma = Sigma_u, seed = seed,
    dataset_id = dataset_id, scenario = scenario, support = "point",
    orthogonality_error = orthogonality_error
  )
}

rook_lattice <- function(n_row = 10L, n_col = 20L) {
  n <- n_row * n_col
  W <- matrix(0, n, n)
  index <- matrix(seq_len(n), nrow = n_row, ncol = n_col, byrow = TRUE)
  for (r in seq_len(n_row)) for (cc in seq_len(n_col)) {
    i <- index[r, cc]
    if (r > 1L) W[i, index[r - 1L, cc]] <- 1
    if (r < n_row) W[i, index[r + 1L, cc]] <- 1
    if (cc > 1L) W[i, index[r, cc - 1L]] <- 1
    if (cc < n_col) W[i, index[r, cc + 1L]] <- 1
  }
  area_id <- sprintf("cell_%03d", seq_len(n))
  dimnames(W) <- list(area_id, area_id)
  list(
    W = W,
    area_id = area_id,
    coords = cbind(coord_x = rep(seq_len(n_col), times = n_row),
                   coord_y = rep(seq_len(n_row), each = n_col))
  )
}

scaled_car_covariance <- function(W, rho) {
  Q0 <- diag(rowSums(W)) - rho * unname(W)
  Sigma0 <- solve(Q0)
  scale_factor <- exp(mean(log(diag(Sigma0))))
  Q <- scale_factor * Q0
  list(Q = Q, Sigma = solve(Q), scale_factor = scale_factor)
}

make_lattice_sf <- function(values, lattice) {
  if (!requireNamespace("sf", quietly = TRUE)) stop("Package 'sf' is required for SPOCK simulations.")
  nr <- length(unique(lattice$coords[, "coord_y"]))
  nc <- length(unique(lattice$coords[, "coord_x"]))
  geometry <- sf::st_make_grid(
    sf::st_bbox(c(xmin = 0, ymin = 0, xmax = nc, ymax = nr)),
    n = c(nc, nr), what = "polygons"
  )
  if (length(geometry) != nrow(values)) stop("Lattice geometry construction failed.")
  sf::st_sf(values, geometry = geometry)
}

generate_areal_dataset <- function(scenario, replication, beta = 0.5,
                                   master_seed = 20260904L) {
  spec <- simulation_scenarios()
  row <- spec[match(scenario, spec$scenario), , drop = FALSE]
  if (!nrow(row)) stop("Unknown areal scenario: ", scenario)
  lattice <- rook_lattice(10L, 20L)
  W <- lattice$W
  seed <- simulation_seed("areal", scenario, replication, master_seed)
  set.seed(seed)
  car_u <- scaled_car_covariance(W, row$areal_rho_u)

  if (scenario == "orthogonal_residual") {
    h <- standardize_sim(draw_gaussian_field(car_u$Sigma))
    X <- sqrt(0.5) * h + sqrt(0.5) * stats::rnorm(nrow(W))
    ortho <- orthogonal_spatial_effect(car_u$Sigma, X)
    u <- ortho$effect
    orthogonality_error <- ortho$error
  } else {
    car_v <- scaled_car_covariance(W, row$areal_rho_v)
    u <- standardize_sim(draw_gaussian_field(car_u$Sigma))
    v <- standardize_sim(draw_gaussian_field(car_v$Sigma))
    h <- standardize_sim(row$a * u + sqrt(1 - row$a^2) * v)
    X <- sqrt(0.5) * h + sqrt(0.5) * stats::rnorm(nrow(W))
    orthogonality_error <- NA_real_
  }

  L <- stats::rnorm(nrow(W))
  E <- pmax(1, round(exp(log(20) + 0.5 * L)))
  mu <- E * exp(-0.5 + beta * X + u)
  Y <- stats::rpois(nrow(W), mu)
  values <- data.frame(
    area_id = lattice$area_id, Y = Y, E = E, X = X,
    coord_x = lattice$coords[, 1], coord_y = lattice$coords[, 2]
  )
  dat <- make_lattice_sf(values, lattice)
  rownames(dat) <- lattice$area_id
  dataset_id <- sprintf("areal_%s_%04d", scenario, replication)
  list(
    data = dat, W = W, area_id = lattice$area_id,
    u = u, mu = mu, Sigma = car_u$Sigma, seed = seed,
    dataset_id = dataset_id, scenario = scenario, support = "areal",
    orthogonality_error = orthogonality_error
  )
}

gaussian_projection_oracle <- function(mu, data, covariate = "X") {
  X <- stats::model.matrix(stats::reformulate(covariate), data = data)
  unname(stats::lm.fit(X, mu)$coefficients[covariate])
}

poisson_projection_oracle <- function(mu, data, E, covariate = "X",
                                      extra_basis = NULL) {
  X <- stats::model.matrix(stats::reformulate(covariate), data = data)
  if (!is.null(extra_basis)) X <- cbind(X, as.matrix(extra_basis))
  fit <- stats::glm.fit(X, mu, family = stats::quasipoisson(), offset = log(E))
  if (!isTRUE(fit$converged)) stop("Expected-score Poisson projection did not converge.")
  unname(fit$coefficients[match(covariate, colnames(X))])
}

# Evaluate the expected fitting criterion at the known conditional mean.
# Keep the fitted smoothing penalty, exposure residuals, and spatial basis.
# This reference describes the fitted specification on this realization.
gam_fixed_smoothing_oracle <- function(fit, data, mu, term,
                                       family = stats::gaussian()) {
  response <- all.vars(stats::formula(fit))[1]
  data[[response]] <- mu
  oracle_fit <- mgcv::gam(
    stats::formula(fit), data = data, family = family,
    method = "REML", sp = fit$sp
  )
  value <- stats::coef(oracle_fit)[term]
  if (!is.finite(value)) stop("Fixed-smoothing oracle coefficient is non-finite.")
  unname(value)
}

rsr_gam_oracle <- function(fit, mu, covariate = "X") {
  X <- attr(fit, "rsr_fixed_design")
  B <- attr(fit, "rsr_basis")
  if (is.null(X) || is.null(B)) stop("RSR-GAM fit did not retain its exact design.")
  design <- cbind(X, B)
  value <- stats::lm.fit(design, mu)$coefficients[match(covariate, colnames(X))]
  if (!is.finite(value)) stop("RSR-GAM oracle coefficient is non-finite.")
  unname(value)
}

penalized_poisson_oracle <- function(mu, E, X, basis, Q_basis, tau,
                                     beta_precision = 0, start = NULL,
                                     covariate = "X") {
  X <- as.matrix(X)
  basis <- as.matrix(basis)
  q <- ncol(basis)
  p <- ncol(X)
  if (is.null(start)) start <- numeric(p + q)
  objective <- function(theta) {
    b <- theta[seq_len(p)]
    g <- theta[p + seq_len(q)]
    eta <- log(E) + as.numeric(X %*% b + basis %*% g)
    if (any(eta > 700)) return(.Machine$double.xmax)
    sum(exp(eta) - mu * eta) + 0.5 * beta_precision * sum(b^2) +
      0.5 * tau * drop(crossprod(g, Q_basis %*% g))
  }
  gradient <- function(theta) {
    b <- theta[seq_len(p)]
    g <- theta[p + seq_len(q)]
    eta <- log(E) + as.numeric(X %*% b + basis %*% g)
    residual <- exp(eta) - mu
    c(crossprod(X, residual) + beta_precision * b,
      crossprod(basis, residual) + tau * Q_basis %*% g)
  }
  opt <- stats::optim(start, objective, gradient, method = "BFGS",
                      control = list(maxit = 2000, reltol = 1e-10))
  if (opt$convergence != 0L || any(!is.finite(opt$par))) {
    stop("Penalized expected-score oracle optimization failed: ", opt$message)
  }
  j <- match(covariate, colnames(X))
  if (is.na(j)) stop("Oracle covariate not present in fixed design.")
  unname(opt$par[j])
}

ngspatial_oracle <- function(result, mu, E, covariate = "X") {
  fit <- result$fit
  start <- c(stats::coef(fit), fit$gamma.est)
  penalized_poisson_oracle(
    mu, E, fit$X, result$basis, result$basis_precision, result$tau,
    beta_precision = 1 / fit$hyper$sigma.b^2, start = start,
    covariate = covariate
  )
}

spock_oracle <- function(result, mu, E, covariate = "X") {
  W <- result$graph
  Q <- diag(rowSums(W)) - W
  eig <- eigen(Q, symmetric = TRUE)
  keep <- eig$values > sqrt(.Machine$double.eps) * max(eig$values)
  basis <- eig$vectors[, keep, drop = FALSE]
  Q_basis <- diag(eig$values[keep], nrow = sum(keep))
  X <- result$fixed_design
  precision_row <- grep("Precision", rownames(result$hyperparameters), value = TRUE)[1]
  tau <- result$hyperparameters[precision_row, "0.5quant"]
  penalized_poisson_oracle(mu, E, X, basis, Q_basis, tau,
                           start = numeric(ncol(X) + ncol(basis)), covariate = covariate)
}

rw1_scaled_precision <- function(n) {
  D <- matrix(0, n - 1L, n)
  D[cbind(seq_len(n - 1L), seq_len(n - 1L))] <- -1
  D[cbind(seq_len(n - 1L), 2:n)] <- 1
  Q <- crossprod(D)
  eig <- eigen(Q, symmetric = TRUE)
  keep <- eig$values > sqrt(.Machine$double.eps) * max(eig$values)
  Qinv <- eig$vectors[, keep, drop = FALSE] %*%
    diag(1 / eig$values[keep], nrow = sum(keep)) %*%
    t(eig$vectors[, keep, drop = FALSE])
  scale_factor <- exp(mean(log(diag(Qinv))))
  scale_factor * Q
}

ecar_path_oracle <- function(result, data, W, mu, E, covariate = "X") {
  draws <- result$fit$posterior_draws
  B_pred <- draws$B.pred
  beta_draws <- draws$postsample.beta
  if (is.null(B_pred) || is.null(beta_draws)) stop("eCAR fit did not retain spectral basis draws.")
  L <- nrow(beta_draws)

  R <- diag(rowSums(W)) - unname(W)
  eig <- eigen(R, symmetric = TRUE)
  G <- eig$vectors
  omega <- eig$values
  bspline <- function(x, xl = min(x), xr = max(x), ndx, bdeg) {
    dx <- (xr - xl) / ndx
    knots <- seq(xl - bdeg * dx, xr + bdeg * dx, by = dx)
    splines::spline.des(knots, x, bdeg + 1, 0 * x, outer.ok = TRUE)$design
  }
  B <- bspline(omega, ndx = nrow(beta_draws) - 3L, bdeg = 3L)
  supported <- which(colSums(B) != 0)
  B <- B[, supported, drop = FALSE]
  if (ncol(B) != L) stop("Reconstructed eCAR basis does not match posterior draws.")
  gx <- as.numeric(crossprod(G, data[[covariate]]))
  Z <- vapply(seq_len(L), function(j) as.numeric(G %*% (B[, j] * gx)), numeric(nrow(W)))

  precision_beta <- mean(draws$postsample.prec.beta)
  precision_z <- mean(draws$postsample.prec.z)
  lambda_z <- mean(draws$postsample.lambda.z)
  if (any(!is.finite(c(precision_beta, precision_z, lambda_z)))) {
    stop("eCAR posterior penalty summaries are non-finite.")
  }
  Cmat <- diag(nrow(W)) - R
  lambda_max <- max(eigen(Cmat, symmetric = TRUE, only.values = TRUE)$values)
  Qz <- precision_z * (diag(nrow(W)) - lambda_z * Cmat / lambda_max)
  Qbeta <- precision_beta * rw1_scaled_precision(L)
  intercept <- as.numeric(result$fit$regrcoef[1, 1])
  if (!is.finite(intercept)) stop("eCAR intercept summary is non-finite.")
  start <- c(intercept, rowMeans(beta_draws), rep(0, nrow(W)))
  objective <- function(theta) {
    b0 <- theta[1]
    b <- theta[1 + seq_len(L)]
    z <- theta[1 + L + seq_len(nrow(W))]
    eta <- log(E) + b0 + as.numeric(Z %*% b) + z
    if (any(!is.finite(eta)) || max(eta) > 700) return(.Machine$double.xmax)
    sum(exp(eta) - mu * eta) + 0.0005 * b0^2 +
      0.5 * drop(crossprod(b, Qbeta %*% b)) +
      0.5 * drop(crossprod(z, Qz %*% z))
  }
  gradient <- function(theta) {
    b0 <- theta[1]
    b <- theta[1 + seq_len(L)]
    z <- theta[1 + L + seq_len(nrow(W))]
    eta <- log(E) + b0 + as.numeric(Z %*% b) + z
    if (any(!is.finite(eta)) || max(eta) > 700) {
      return(rep(.Machine$double.xmax ^ 0.25, length(theta)))
    }
    residual <- exp(eta) - mu
    c(sum(residual) + 0.001 * b0,
      crossprod(Z, residual) + Qbeta %*% b,
      residual + Qz %*% z)
  }
  opt <- stats::optim(start, objective, gradient, method = "BFGS",
                      control = list(maxit = 3000, reltol = 1e-10))
  if (opt$convergence != 0L || any(!is.finite(opt$par))) {
    stop("eCAR expected-score oracle optimization failed: ", opt$message)
  }
  beta_oracle <- opt$par[1 + seq_len(L)]
  path_oracle <- as.numeric(B_pred[, seq_len(L), drop = FALSE] %*% beta_oracle)
  selected <- result$selected$spectral_index
  list(path = path_oracle, selected = path_oracle[selected], intercept = opt$par[1],
       penalty = c(precision_beta = precision_beta, precision_z = precision_z,
                   lambda_z = lambda_z))
}

capture_conditions <- function(expr) {
  warnings <- character()
  value <- tryCatch(
    withCallingHandlers(
      expr,
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )
  list(value = value, warnings = unique(warnings), error = inherits(value, "error"))
}
