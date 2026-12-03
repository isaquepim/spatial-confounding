# continuous_spde_inla.R ----------------------------------------------------
# SPDE / INLA model for continuous responses (Lindgren et al., 2011).
# --------------------------------------------------------------------------- #

fit_model_spde <- function(dat,
                           response,
                           covariates,
                           coords,
                           family,
                           weights.trial = NULL) {

  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("Package 'INLA' is required for the SPDE model.")
  }

  loc <- as.matrix(dat[, coords])
  range_x  <- diff(range(loc[, 1]))
  range_y  <- diff(range(loc[, 2]))
  max_range <- max(range_x, range_y)

  mesh <- INLA::inla.mesh.2d(
    loc      = loc,
    max.edge = c(max_range / 10, max_range / 5),
    cutoff   = max_range / 30
  )

  spde <- INLA::inla.spde2.pcmatern(
    mesh        = mesh,
    prior.range = c(max_range * 0.2, 0.5),
    prior.sigma = c(1, 0.01)
  )

  A <- INLA::inla.spde.make.A(mesh = mesh, loc = loc)

  data_list   <- list(y = dat[[response]])
  inla_family <- family$family
  inla_link   <- family$link

  if (inla_family == "binomial") {
    if (is.null(weights.trial)) {
      weights.trial <- rep(1, nrow(dat))
    }
    data_list$Ntrials <- weights.trial
    data_list$y       <- data_list$y * data_list$Ntrials
  } else {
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

  m_spde <- INLA::inla(
    formula,
    data = INLA::inla.stack.data(stk),
    control.predictor = list(A = INLA::inla.stack.A(stk), compute = TRUE),
    control.family    = list(link = inla_link),
    family            = inla_family,
    Ntrials           = data_list$Ntrials,
    control.compute   = list(config = TRUE)
  )
  if (!isTRUE(m_spde$ok) || any(!is.finite(as.matrix(m_spde$summary.fixed)))) {
    stop("INLA SPDE returned an unsuccessful or non-finite fit.")
  }

  list(
    name = "SPDE",
    fit  = m_spde,
    mesh = mesh,
    spde = spde,
    stack = stk,
    projector = A,
    mesh_nodes = mesh$n,
    prior_range = c(max_range * 0.2, 0.5),
    prior_sigma = c(1, 0.01)
  )
}
