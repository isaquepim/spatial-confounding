# continuous_spde_inla.R ----------------------------------------------------
# SPDE / INLA model for continuous responses (Lindgren et al., 2011).
# --------------------------------------------------------------------------- #

fit_model_spde <- function(dat,
                           response,
                           covariates,
                           coords,
                           family,
                           weights.trial = NULL,
                           max_edge_fraction = c(0.1, 0.2),
                           cutoff_fraction = 1 / 30,
                           prior_range_fraction = 0.2,
                           prior_range_probability = 0.5,
                           prior_sigma = 1,
                           prior_sigma_probability = 0.01,
                           num_threads = "1:1") {

  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("Package 'INLA' is required for the SPDE model.")
  }

  if (!is.data.frame(dat) || !all(c(response, covariates, coords) %in% names(dat)) ||
      length(coords) != 2L || !length(covariates)) {
    stop("SPDE response, covariates, and two coordinate columns must be present.")
  }
  if (!family$family %in% c("gaussian", "binomial")) {
    stop("The SPDE wrapper supports Gaussian and binomial likelihoods only.")
  }
  loc <- as.matrix(dat[, coords, drop = FALSE])
  if (!is.numeric(loc) || any(!is.finite(loc)) || nrow(unique(loc)) < 3L ||
      qr(cbind(1, loc))$rank < 3L) {
    stop("SPDE coordinates must contain at least three non-collinear distinct finite locations.")
  }
  if (qr(cbind(1, as.matrix(dat[, covariates, drop = FALSE])))$rank !=
      length(covariates) + 1L) {
    stop("The SPDE fixed-effect design matrix is rank deficient.")
  }
  range_x  <- diff(range(loc[, 1]))
  range_y  <- diff(range(loc[, 2]))
  max_range <- max(range_x, range_y)
  if (!is.finite(max_range) || max_range <= 0 ||
      length(max_edge_fraction) != 2L || any(!is.finite(max_edge_fraction)) ||
      any(max_edge_fraction <= 0) || max_edge_fraction[1L] > max_edge_fraction[2L] ||
      !is.finite(cutoff_fraction) || cutoff_fraction <= 0 ||
      !is.finite(prior_range_fraction) || prior_range_fraction <= 0 ||
      !is.finite(prior_range_probability) || prior_range_probability <= 0 ||
      prior_range_probability >= 1 || !is.finite(prior_sigma) || prior_sigma <= 0 ||
      !is.finite(prior_sigma_probability) || prior_sigma_probability <= 0 ||
      prior_sigma_probability >= 1) {
    stop("SPDE mesh or PC-prior controls are invalid.")
  }

  mesh <- INLA::inla.mesh.2d(
    loc      = loc,
    max.edge = max_range * max_edge_fraction,
    cutoff   = max_range * cutoff_fraction
  )

  spde <- INLA::inla.spde2.pcmatern(
    mesh        = mesh,
    prior.range = c(max_range * prior_range_fraction, prior_range_probability),
    prior.sigma = c(prior_sigma, prior_sigma_probability)
  )

  A <- INLA::inla.spde.make.A(mesh = mesh, loc = loc)

  data_list   <- list(y = dat[[response]])
  inla_family <- family$family
  inla_link   <- family$link

  if (inla_family == "binomial") {
    if (is.null(weights.trial)) {
      stop("Binomial SPDE fitting requires an explicit trial count per location.")
    }
    successes <- data_list$y * weights.trial
    if (!is.numeric(weights.trial) || length(weights.trial) != nrow(dat) ||
        any(!is.finite(weights.trial)) || any(weights.trial <= 0) ||
        any(abs(weights.trial - round(weights.trial)) > sqrt(.Machine$double.eps)) ||
        any(!is.finite(successes)) || any(successes < 0) ||
        any(successes > weights.trial) ||
        any(abs(successes - round(successes)) > 1e-7)) {
      stop("Binomial SPDE data must encode integer successes and positive integer trials.")
    }
    data_list$Ntrials <- as.integer(round(weights.trial))
    data_list$y       <- as.integer(round(successes))
  } else {
    if (any(!is.finite(data_list$y))) stop("Gaussian SPDE outcomes must be finite.")
    data_list$Ntrials <- NULL
  }

  stk <- INLA::inla.stack(
    data = data_list,
    A    = list(A, 1),
    effects = list(
      s = 1:spde$n.spde,
      data.frame(
        intercept = rep(1, nrow(dat)),
        dat[, covariates, drop = FALSE]
      )
    ),
    tag = "est"
  )

  formula <- stats::as.formula(paste(
    "y ~ -1 + intercept +",
    paste(covariates, collapse = " + "),
    "+ f(s, model = spde)"
  ))

  started <- proc.time()[["elapsed"]]
  m_spde <- INLA::inla(
    formula,
    data = INLA::inla.stack.data(stk),
    control.predictor = list(A = INLA::inla.stack.A(stk), compute = TRUE),
    control.family    = list(link = inla_link),
    family            = inla_family,
    Ntrials           = data_list$Ntrials,
    control.compute   = list(config = TRUE, dic = TRUE, waic = TRUE, cpo = TRUE),
    num.threads       = num_threads
  )
  runtime_seconds <- proc.time()[["elapsed"]] - started
  if (!isTRUE(m_spde$ok)) stop("INLA reported an unsuccessful SPDE fit.")
  missing_fixed <- setdiff(covariates, rownames(m_spde$summary.fixed))
  if (length(missing_fixed)) {
    stop("INLA SPDE output omitted fixed effects: ", paste(missing_fixed, collapse = ", "))
  }
  fixed <- m_spde$summary.fixed[covariates, , drop = FALSE]
  if (any(!is.finite(as.matrix(fixed[, c("mean", "sd", "0.025quant", "0.975quant")]))) ) {
    stop("INLA SPDE returned non-finite fixed-effect summaries.")
  }

  list(
    name = "SPDE",
    fit  = m_spde,
    mesh = mesh,
    spde = spde,
    fixed_effects = fixed,
    status = "ok",
    diagnostics = list(
      inla_ok = m_spde$ok,
      mode_status = m_spde$mode$status,
      cpo_failures = if (is.null(m_spde$cpo$failure)) NA_integer_ else
        sum(m_spde$cpo$failure != 0, na.rm = TRUE),
      runtime_seconds = runtime_seconds,
      mesh_vertices = mesh$n
    ),
    specification = list(
      coordinate_columns = coords,
      coordinate_scale = "caller-supplied coordinate units",
      mesh = list(max_edge_fraction = max_edge_fraction,
                  cutoff_fraction = cutoff_fraction),
      priors = list(
        range = list(r0 = max_range * prior_range_fraction,
                     probability_below_r0 = prior_range_probability),
        sigma = list(sigma0 = prior_sigma,
                     probability_above_sigma0 = prior_sigma_probability)
      ),
      likelihood = inla_family,
      link = inla_link,
      num_threads = num_threads,
      package_version = as.character(utils::packageVersion("INLA"))
    )
  )
}
