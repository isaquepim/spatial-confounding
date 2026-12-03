#!/usr/bin/env Rscript

# Refit the Hughes–Haran (HH) and Bayesian spatial filtering (BSF) models.
# Run from real-data/. Chain files let interrupted runs resume.

fit_hh_bsf_chain <- function(fitter, prepared, spec, seed, mcmc,
                             warmup, n_basis, checkpoint, fit_key) {
  if (file.exists(checkpoint)) {
    previous <- readRDS(checkpoint)
    if (identical(previous$fit_key, fit_key) && identical(previous$seed, seed)) {
      return(previous)
    }
  }

  started <- proc.time()[["elapsed"]]
  result <- fitter(
    prepared$dat,
    prepared$dat[[spec$offset]],
    prepared$spatial$W,
    outcome = spec$response,
    covariate = spec$exposures,
    attractive_grid = n_basis,
    seed = seed,
    minit = mcmc$minit,
    maxit = mcmc$maxit,
    tune = mcmc$tune,
    verbose = mcmc$verbose,
    parallel = mcmc$parallel
  )$results[[1L]]
  fit <- result$fit
  if (is.null(fit)) {
    stop(result$error, call. = FALSE)
  }

  # ngspatial returns the initial draws too. Exclude warm-up before
  # calculating either the estimates or the convergence diagnostics.
  keep <- seq.int(warmup + 1L, mcmc$maxit)
  draws <- cbind(
    fit$beta.sample[keep, , drop = FALSE],
    tau_s = fit$tau.s.sample[keep],
    fit$gamma.sample[keep, , drop = FALSE]
  )
  colnames(draws) <- c(
    names(fit$coefficients), "tau_s", paste0("gamma_", seq_len(n_basis))
  )

  chain <- list(
    draws = draws,
    fit_key = fit_key,
    seed = seed,
    iterations = fit$iter,
    warmup = warmup,
    retained = length(keep),
    proposal_sd = mcmc$tune$sigma.s,
    acceptance = result$mcmc$acceptance,
    runtime_seconds = proc.time()[["elapsed"]] - started,
    structural_diagnostics = result$diagnostics[result$diagnostics$required, ],
    hyper = fit$hyper,
    tune = fit$tune,
    basis_metadata = result$basis_metadata
  )
  spconf_atomic_save_rds(chain, checkpoint, compress = "gzip")
  chain
}

summarize_hh_bsf_chains <- function(chains, term, method, n_retained) {
  draws <- array(
    NA_real_,
    dim = c(n_retained, length(chains), ncol(chains[[1L]]$draws)),
    dimnames = list(NULL, NULL, colnames(chains[[1L]]$draws))
  )
  for (i in seq_along(chains)) {
    draws[, i, ] <- chains[[i]]$draws
  }

  parameters <- as.data.frame(posterior::summarise_draws(
    posterior::as_draws_array(draws),
    "mean", "sd", "mcse_mean", "rhat", "ess_bulk", "ess_tail"
  ))
  parameters$mcse_sd_ratio <- parameters$mcse_mean / parameters$sd
  exposure <- parameters[parameters$variable == term, ]
  precision <- parameters[parameters$variable == "tau_s", ]

  # Check R-hat for every parameter. Apply the ESS and relative Monte Carlo
  # error thresholds to the exposure coefficient and spatial precision.
  structure_ok <- all(vapply(chains, function(chain) {
    all(chain$structural_diagnostics$passed)
  }, logical(1L)))
  finite_draws <- all(is.finite(draws))
  max_rhat <- max(parameters$rhat)
  exposure_ess <- min(exposure$ess_bulk, exposure$ess_tail)
  precision_ess <- min(precision$ess_bulk, precision$ess_tail)
  relative_mcse <- max(exposure$mcse_sd_ratio, precision$mcse_sd_ratio)
  min_ess <- 400
  max_relative_mcse <- 0.05

  diagnostics <- data.frame(
    method_id = method,
    diagnostic = c(
      "package_structure", "draws_finite", "all_parameter_rhat",
      "target_bulk_tail_ess", "precision_bulk_tail_ess",
      "target_precision_relative_mcse"
    ),
    value = c(
      structure_ok, finite_draws, max_rhat, exposure_ess, precision_ess,
      relative_mcse
    ),
    threshold = c("passed", "finite", "<=1.01", ">=400", ">=400", "<=.05"),
    required = TRUE,
    passed = c(
      structure_ok,
      finite_draws,
      all(is.finite(parameters$rhat) & parameters$rhat <= 1.01),
      exposure_ess >= min_ess,
      precision_ess >= min_ess,
      relative_mcse <= max_relative_mcse
    ),
    detail = "Four seeded package chains; first 20k of 120k states discarded per chain."
  )

  list(
    parameters = parameters,
    exposure = exposure,
    precision_ess = precision_ess,
    max_rhat = max_rhat,
    diagnostics = diagnostics,
    exposure_draws = as.vector(draws[, , term])
  )
}

fit_hh_bsf_case <- function(dataset, method, n_basis, output_dir) {
  root <- spconf_project_root()
  spec <- spconf_real_dataset_specs()[[dataset]]
  prefix <- file.path(output_dir, sprintf("%s-%s-k%02d", dataset, method, n_basis))
  path <- paste0(prefix, ".rds")

  n_chains <- 4L
  n_warmup <- 20000L
  n_retained <- 100000L
  n_iterations <- n_warmup + n_retained
  mcmc <- list(
    minit = n_iterations,
    maxit = n_iterations,
    tune = list(sigma.s = 0.04),
    parallel = FALSE,
    verbose = FALSE
  )

  object <- .spconf_real_load_dataset(dataset, root)
  chain_seeds <- vapply(seq_len(n_chains), function(i) {
    spconf_seed(sprintf("HHBSF-MIXING::%s::%s::%d::%d", dataset, method, n_basis, i))
  }, integer(1L))
  # Do not combine chains fitted to different data or with different settings.
  fit_key <- spconf_hash_object(list(
    object, method, n_basis, n_warmup, mcmc, chain_seeds,
    .spconf_real_package_versions("ngspatial|posterior|coda")
  ))
  if (file.exists(path) && identical(readRDS(path)$fit_key, fit_key)) {
    return(path)
  }

  prepared <- .spconf_real_prepare_data(dataset, object, spec)
  fitter <- switch(method, hh = fit_model_hh, bsf = fit_model_bsf)
  chains <- lapply(seq_len(n_chains), function(i) {
    checkpoint <- sprintf("%s-chain%d.rds", prefix, i)
    fit_hh_bsf_chain(fitter, prepared, spec, chain_seeds[[i]], mcmc, n_warmup,
                     n_basis, checkpoint, fit_key)
  })

  term <- spec$exposures
  summary <- summarize_hh_bsf_chains(chains, term, method, n_retained)
  diagnostics <- summary$diagnostics
  passed <- all(diagnostics$passed)
  exposure <- summary$exposure
  draws <- summary$exposure_draws
  interval <- coda::HPDinterval(coda::as.mcmc(draws), prob = 0.95)
  tuning_id <- sprintf("attractive_%04d_repulsive_0000", n_basis)
  attempt_id <- paste(dataset, method, "delta", term, tuning_id, sep = "::")

  estimates <- data.frame(
    dataset_id = dataset,
    method_id = method,
    target = "delta",
    term = term,
    effect_scale = "link_per_exposure_sd",
    estimate = mean(draws),
    std_error = sd(draws),
    lower = interval[1L, "lower"],
    upper = interval[1L, "upper"],
    interval_level = 0.95,
    interval_type = "credible_hpd",
    interval_method = "coda pooled HPD; four chains, 100k retained draws each, 20k warm-up each",
    eligible = TRUE,
    status = if (passed) "ok" else "failed",
    tuning_id = tuning_id,
    attractive = n_basis,
    repulsive = 0,
    ess_bulk = exposure$ess_bulk,
    ess_tail = exposure$ess_tail,
    rhat = exposure$rhat,
    max_rhat = summary$max_rhat,
    precision_ess = summary$precision_ess,
    mcse_sd_ratio = exposure$mcse_sd_ratio,
    proposal_sd = mcmc$tune$sigma.s,
    chains = n_chains,
    iterations_per_chain = n_iterations,
    retained_per_chain = n_retained,
    warmup_per_chain = n_warmup,
    reason = if (passed) NA_character_ else {
      paste(diagnostics$diagnostic[!diagnostics$passed], collapse = ";")
    },
    attempt_id = attempt_id
  )
  diagnostics$attempt_id <- attempt_id

  # Retain failed summaries for inspection. Only passing estimates are
  # available for the primary comparison.
  exploratory_estimates <- estimates
  if (!passed) {
    estimates[c("estimate", "std_error", "lower", "upper")] <- NA_real_
  }
  scale <- object$metadata$scaling[[term]]$scale
  for (name in c("estimate", "lower", "upper")) {
    estimates[[paste0("original_unit_", name)]] <- estimates[[name]] / scale
  }
  estimates$exposure_sd <- scale

  controls <- spconf_real_controls("production")
  controls$hh_bsf_grid <- n_basis
  controls$hh_bsf_mcmc <- mcmc
  details <- list(
    chains = n_chains,
    chain_seeds = vapply(chains, function(chain) chain$seed, integer(1L)),
    warmup = n_warmup,
    retained = n_retained,
    tune = mcmc$tune,
    priors = chains[[1L]]$hyper,
    tau_s_prior = list(shape = 0.5, scale = 2000),
    heterogeneity = FALSE,
    basis_metadata = chains[[1L]]$basis_metadata
  )
  metadata <- .spconf_real_metadata(
    dataset, resolve_spconf_method(dataset, method), object, prepared, spec,
    controls, chains[[1L]]$seed,
    sum(vapply(chains, function(chain) chain$runtime_seconds, numeric(1L))),
    if (passed) character() else estimates$reason,
    "Rscript --vanilla analysis/03_fit_hh_bsf.R", details, root
  )
  metadata$model$priors <- list(beta_sd = 100, tau_s_shape = 0.5, tau_s_scale = 2000)
  metadata$computation$chains <- n_chains
  metadata$implementation$departures <- "Four chains with explicit warm-up."
  chain_manifest <- lapply(chains, function(chain) {
    chain[names(chain) != "draws"]
  })

  spconf_atomic_save_rds(list(
    fit_key = fit_key,
    estimates = estimates,
    diagnostics = diagnostics,
    metadata = metadata,
    parameter_diagnostics = summary$parameters,
    exploratory_estimates = exploratory_estimates,
    chain_manifest = chain_manifest
  ), path, compress = "gzip")
  message(sprintf("%s %s %d: %s (max R-hat %.4f, exposure bulk ESS %.0f)",
                  dataset, method, n_basis, estimates$status,
                  summary$max_rhat, exposure$ess_bulk))
  path
}

hh_bsf_grid <- function() {
  # Compare three sizes of the positive Moran eigenvector basis on each map.
  expand.grid(
    dataset = c("scotland", "slovenia", "pennsylvania", "dowry"),
    method = c("hh", "bsf"),
    n_basis = c(5L, 10L, 20L),
    stringsAsFactors = FALSE
  )
}

refit_hh_bsf <- function(output_dir = "revision-artifacts/hh-bsf") {
  source("R/revision_config.R")
  source("R/real_data_orchestrator.R")
  spconf_load_real_analysis_code()
  spconf_apply_runtime(spconf_runtime(1L))
  if (!requireNamespace("posterior", quietly = TRUE)) {
    stop("Install posterior to calculate the HH and BSF convergence diagnostics.")
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  grid <- hh_bsf_grid()
  run_case <- function(i) {
    case <- grid[i, ]
    tryCatch(
      fit_hh_bsf_case(case$dataset, case$method, case$n_basis, output_dir),
      error = function(error) {
        message(case$dataset, " ", case$method, " ", case$n_basis, ": ",
                conditionMessage(error))
        structure(conditionMessage(error), class = "try-error")
      }
    )
  }
  # Parallelize across model configurations. Each ngspatial chain is serial.
  workers <- if (.Platform$OS.type == "windows") 1L else 4L
  results <- parallel::mclapply(
    seq_len(nrow(grid)), run_case, mc.cores = workers, mc.preschedule = FALSE,
    mc.set.seed = FALSE
  )
  if (any(vapply(results, inherits, logical(1L), "try-error"))) {
    stop("At least one HH/BSF fit failed. Completed fits can be reused.")
  }
  invisible(results)
}

if (sys.nframe() == 0L) {
  refit_hh_bsf()
}
