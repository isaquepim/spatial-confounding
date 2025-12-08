# continuous_rsr_stan.R -----------------------------------------------------
# RSR model fitted via CmdStanR (GP–GLMM with Matérn 3/2).
# --------------------------------------------------------------------------- #

scale_coords_rsr <- function(C) {
  C <- as.matrix(C)
  C <- scale(C, center = TRUE, scale = TRUE)
  attr(C, "scaled:center") <- NULL
  attr(C, "scaled:scale")  <- NULL
  C
}

build_rsr_design <- function(dat, covariates) {
  X <- stats::model.matrix(stats::reformulate(covariates), data = dat)
  list(
    X     = X,
    names = colnames(X)
  )
}

build_rsr_beta_init <- function(m_null, X_names) {
  b_null <- stats::coef(m_null)
  beta_init <- numeric(length(X_names))
  names(beta_init) <- X_names
  
  overlap <- intersect(names(b_null), X_names)
  beta_init[overlap] <- b_null[overlap]
  beta_init[is.na(beta_init)] <- 0
  
  as.numeric(beta_init)
}

family_to_stan_code <- function(family) {
  switch(
    family$family,
    "gaussian" = 1L,
    "binomial" = 2L,
    "poisson"  = 3L,
    stop("family must be gaussian/binomial/poisson for Stan RSR")
  )
}

build_rsr_stan_data <- function(dat,
                                response,
                                covariates,
                                coords,
                                family,
                                weights.trial,
                                X,
                                loc_rsr) {
  
  stan_family <- family_to_stan_code(family)
  
  y_vec   <- as.numeric(dat[[response]])
  y_int   <- integer(nrow(dat))
  trialsN <- integer(nrow(dat))
  
  if (stan_family == 1L) {
    # Gaussian
    y_vec <- as.numeric(y_vec)
  } else if (stan_family == 2L) {
    # Binomial
    if (is.null(weights.trial)) {
      y_int   <- as.integer(round(y_vec))
      trialsN <- rep.int(1L, length(y_int))
    } else {
      if (all(y_vec <= 1) && all(y_vec >= 0)) {
        y_int   <- as.integer(round(y_vec * weights.trial))
        trialsN <- as.integer(weights.trial)
      } else {
        y_int   <- as.integer(round(y_vec))
        trialsN <- as.integer(weights.trial)
      }
    }
  } else if (stan_family == 3L) {
    y_int <- as.integer(round(y_vec))
  }
  
  list(
    N      = nrow(X),
    p      = ncol(X),
    X      = X,
    y      = as.vector(y_vec),
    y_int  = as.array(y_int),
    family = stan_family,
    trials = as.array(trialsN),
    coords = loc_rsr,
    nu     = 3L  # Matérn 3/2
  )
}

fit_model_rsr <- function(dat,
                          response,
                          covariates,
                          coords,
                          family,
                          weights.trial = NULL,
                          m_null,
                          stan_file     = "stan/rsr_gp_glmm_opt.stan",
                          chains        = 4,
                          parallel_chains = 4,
                          iter_warmup   = 30,
                          iter_sampling = 100,
                          adapt_delta   = 0.95,
                          max_treedepth = 12,
                          seed          = 123) {
  
  if (!requireNamespace("cmdstanr", quietly = TRUE)) {
    stop("Package 'cmdstanr' is required for the RSR model.")
  }
  if (!requireNamespace("posterior", quietly = TRUE)) {
    stop("Package 'posterior' is required to extract Stan draws.")
  }
  
  design <- build_rsr_design(dat, covariates)
  X      <- design$X
  Xnames <- design$names
  
  beta_init_vec <- build_rsr_beta_init(m_null, Xnames)
  loc_rsr       <- scale_coords_rsr(as.matrix(dat[, coords]))
  
  stan_data <- build_rsr_stan_data(
    dat          = dat,
    response     = response,
    covariates   = covariates,
    coords       = coords,
    family       = family,
    weights.trial = weights.trial,
    X            = X,
    loc_rsr      = loc_rsr
  )
  
  init_fun <- function() list(beta = beta_init_vec)
  
  mod_rsr <- cmdstanr::cmdstan_model(stan_file)
  
  fit <- mod_rsr$sample(
    data            = stan_data,
    chains          = chains,
    parallel_chains = parallel_chains,
    iter_warmup     = iter_warmup,
    iter_sampling   = iter_sampling,
    adapt_delta     = adapt_delta,
    max_treedepth   = max_treedepth,
    seed            = seed,
    init            = init_fun
  )
  
  beta_draws <- fit$draws(variables = "beta", format = "draws_matrix")
  
  list(
    name          = "RSR",
    fit           = fit,
    beta_draws    = beta_draws,
    X_rsr_names   = Xnames
  )
}
