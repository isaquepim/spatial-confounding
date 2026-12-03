# Calibrate the ngspatial proposal scale and validate HH/BSF convergence.
# Run from the repository root after the 10-replication pilot.

source("R/models/discrete_models.R")
source("R/simulation_functions.R")

if (!requireNamespace("posterior", quietly = TRUE)) {
  stop("Package 'posterior' is required for HH/BSF tuning and convergence checks.")
}

output_dir <- "results/simulation"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
grid_file <- file.path(output_dir, "hh_bsf_tuning_grid.csv")
convergence_file <- file.path(output_dir, "hh_bsf_convergence_check.csv")
specification_file <- file.path(output_dir, "hh_bsf_model_specification.csv")
cost_file <- file.path(output_dir, "hh_bsf_production_cost.csv")

master_seed <- 20260904L
scenarios <- simulation_scenarios()$scenario
methods <- c("HH", "BSF")
sigma_grid <- c(0.0025, 0.005, 0.01, 0.02, 0.04)

# Original audited replicates, in the scenario order defined by the generator.
selected_cases <- data.frame(
  method = rep(methods, each = length(scenarios)),
  scenario = rep(scenarios, times = length(methods)),
  replication = c(10L, 5L, 8L, 1L, 2L, 3L, 5L, 6L, 1L, 8L)
)
stopifnot(
  nrow(selected_cases) == length(methods) * length(scenarios),
  !anyNA(selected_cases),
  identical(selected_cases$method, rep(methods, each = length(scenarios))),
  identical(selected_cases$scenario, rep(scenarios, times = length(methods)))
)

fit_hh_bsf <- function(method, dataset, sigma_s, minit, maxit, seed) {
  arguments <- list(
    df_data = dataset$data,
    E = dataset$data$E,
    W = dataset$W,
    attractive = 10L,
    repulsive = 0L,
    minit = as.integer(minit),
    maxit = as.integer(maxit),
    tol = 0.01,
    sigma_s = sigma_s,
    seed = as.integer(seed),
    verbose = FALSE,
    enforce_beta_diagnostic = FALSE
  )
  if (method == "HH") {
    do.call(fit_model_hh, arguments)
  } else if (method == "BSF") {
    do.call(fit_model_bsf, arguments)
  } else {
    stop("Unknown ngspatial method: ", method)
  }
}

single_chain_summary <- function(samples, variable) {
  values <- array(
    as.numeric(samples), dim = c(length(samples), 1L, 1L),
    dimnames = list(iteration = NULL, chain = NULL, variable = variable)
  )
  posterior::summarise_draws(
    posterior::as_draws_array(values),
    mean = mean, sd = sd, mcse_mean = posterior::mcse_mean,
    ess_bulk = posterior::ess_bulk
  )
}

multi_chain_summary <- function(samples, variable) {
  n_iterations <- unique(vapply(samples, length, integer(1)))
  if (length(n_iterations) != 1L) stop("MCMC chains have unequal lengths.")
  values <- array(
    NA_real_, dim = c(n_iterations, length(samples), 1L),
    dimnames = list(iteration = NULL, chain = NULL, variable = variable)
  )
  for (chain in seq_along(samples)) values[, chain, 1L] <- samples[[chain]]
  posterior::summarise_draws(
    posterior::as_draws_array(values),
    mean = mean, sd = sd, mcse_mean = posterior::mcse_mean,
    rhat = posterior::rhat, ess_bulk = posterior::ess_bulk,
    ess_tail = posterior::ess_tail
  )
}

latent_chain_summary <- function(fits) {
  n_iterations <- unique(vapply(fits, function(x) nrow(x$gamma.sample), integer(1)))
  q <- unique(vapply(fits, function(x) ncol(x$gamma.sample), integer(1)))
  if (length(n_iterations) != 1L || length(q) != 1L) {
    stop("MCMC latent chains have unequal dimensions.")
  }
  values <- array(
    NA_real_, dim = c(n_iterations, length(fits), q),
    dimnames = list(
      iteration = NULL, chain = NULL,
      variable = paste0("gamma_", seq_len(q))
    )
  )
  for (chain in seq_along(fits)) values[, chain, ] <- fits[[chain]]$gamma.sample
  posterior::summarise_draws(
    posterior::as_draws_array(values),
    mean = mean, sd = sd, mcse_mean = posterior::mcse_mean,
    rhat = posterior::rhat, ess_bulk = posterior::ess_bulk,
    ess_tail = posterior::ess_tail
  )
}

# Record the uncalibrated specification at commit 37c6f0a. The a.h and b.h
# values are supplied by the wrapper but are inactive because sigma.h is absent.
specification <- vector("list", nrow(selected_cases))
for (i in seq_len(nrow(selected_cases))) {
  case <- selected_cases[i, ]
  dataset <- generate_areal_dataset(
    case$scenario, case$replication, master_seed = master_seed
  )
  seed <- dataset$seed + if (case$method == "HH") 103L else 104L
  fit <- fit_hh_bsf(case$method, dataset, 0.01, 10000L, 10000L, seed)
  stopifnot(
    fit$basis_rank == ncol(fit$basis),
    fit$basis_rank == 10L,
    !fit$heterogeneity_effects,
    is.na(fit$sigma_h),
    identical(unname(fit$fit$hyper$sigma.b), 100)
  )
  specification[[i]] <- data.frame(
    method = case$method,
    scenario = case$scenario,
    replication = case$replication,
    method_argument = fit$method_argument,
    attractive_basis_count = fit$attractive,
    repulsive_basis_count = fit$repulsive,
    actual_basis_rank = fit$basis_rank,
    heterogeneity_effects = fit$heterogeneity_effects,
    beta_prior_mean = 0,
    sigma_b = fit$fit$hyper$sigma.b,
    tau_s_gamma_shape = 0.5,
    tau_s_gamma_scale = 2000,
    supplied_a_h = 0.01,
    supplied_b_h = 100,
    a_h_b_h_active = FALSE,
    sigma_s = fit$sigma_s,
    sigma_h = fit$sigma_h,
    minit = fit$minit,
    maxit = fit$maxit,
    tol = fit$tol,
    actual_iterations = fit$iterations,
    beta_accept = fit$beta_acceptance,
    gamma_accept = fit$gamma_acceptance,
    elapsed_seconds = fit$elapsed_seconds,
    cpu_seconds = fit$cpu_seconds,
    stringsAsFactors = FALSE
  )
  message(sprintf(
    "Baseline %s / %s: %d iterations in %.3f seconds",
    case$method, case$scenario, fit$iterations, fit$elapsed_seconds
  ))
}
specification <- do.call(rbind, specification)
utils::write.csv(specification, specification_file, row.names = FALSE)

# One fixed 20,000-iteration run per method, scenario, and proposal scale.
tuning_grid <- list()
position <- 1L
for (method_index in seq_along(methods)) {
  method <- methods[method_index]
  for (scenario_index in seq_along(scenarios)) {
    scenario <- scenarios[scenario_index]
    case <- selected_cases[
      selected_cases$method == method & selected_cases$scenario == scenario,
      , drop = FALSE
    ]
    dataset <- generate_areal_dataset(
      scenario, case$replication, master_seed = master_seed
    )
    for (sigma_index in seq_along(sigma_grid)) {
      sigma_s <- sigma_grid[sigma_index]
      seed <- master_seed + 800000L + method_index * 10000L +
        scenario_index * 100L + sigma_index
      fit <- fit_hh_bsf(method, dataset, sigma_s, 20000L, 20000L, seed)
      stopifnot(fit$iterations == 20000L, fit$basis_rank == 10L,
                !fit$heterogeneity_effects)
      beta_index <- match("X", names(stats::coef(fit$fit)))
      beta <- single_chain_summary(fit$fit$beta.sample[, beta_index], "beta")
      tau <- single_chain_summary(fit$fit$tau.s.sample, "tau")
      tuning_grid[[position]] <- data.frame(
        method = method,
        scenario = scenario,
        replication = case$replication,
        sigma_s = sigma_s,
        iterations = fit$iterations,
        beta_accept = fit$beta_acceptance,
        gamma_accept = fit$gamma_acceptance,
        beta_ess = beta$ess_bulk,
        tau_ess = tau$ess_bulk,
        beta_mcse = beta$mcse_mean,
        beta_relative_mcse = beta$mcse_mean / beta$sd,
        tau_mcse = tau$mcse_mean,
        tau_relative_mcse = tau$mcse_mean / tau$sd,
        elapsed_seconds = fit$elapsed_seconds,
        stringsAsFactors = FALSE
      )
      position <- position + 1L
      utils::write.csv(do.call(rbind, tuning_grid), grid_file, row.names = FALSE)
      message(sprintf(
        "Grid %s / %s / sigma.s=%.4g: beta ESS %.1f, tau ESS %.1f, gamma accept %.3f",
        method, scenario, sigma_s, beta$ess_bulk, tau$ess_bulk,
        fit$gamma_acceptance
      ))
    }
  }
}
tuning_grid <- do.call(rbind, tuning_grid)
stopifnot(
  nrow(tuning_grid) == length(methods) * length(scenarios) * length(sigma_grid),
  all(is.finite(as.matrix(tuning_grid[, 4:ncol(tuning_grid)])))
)

# Select exactly one proposal scale per method. No coefficient estimate, oracle,
# or bias enters this criterion.
selection <- vector("list", length(methods))
names(selection) <- methods
for (method in methods) {
  z <- tuning_grid[tuning_grid$method == method, ]
  summaries <- lapply(sigma_grid, function(sigma_s) {
    candidate <- z[z$sigma_s == sigma_s, ]
    acceptance_ok <- all(
      candidate$beta_accept > 0.01 & candidate$beta_accept < 0.99 &
        candidate$gamma_accept > 0.01 & candidate$gamma_accept < 0.99
    )
    data.frame(
      sigma_s = sigma_s,
      median_min_ess_per_second = stats::median(
        pmin(candidate$beta_ess, candidate$tau_ess) /
          candidate$elapsed_seconds
      ),
      acceptance_ok = acceptance_ok
    )
  })
  summaries <- do.call(rbind, summaries)
  eligible <- summaries[summaries$acceptance_ok, , drop = FALSE]
  if (!nrow(eligible)) stop("No proposal scale has non-degenerate acceptance for ", method, ".")
  chosen <- eligible[order(-eligible$median_min_ess_per_second,
                            eligible$sigma_s), , drop = FALSE][1, ]
  selection[[method]] <- chosen
  message(sprintf(
    "Selected %s sigma.s=%.4g (median minimum ESS/second %.4f)",
    method, chosen$sigma_s, chosen$median_min_ess_per_second
  ))
}

validate_case <- function(method, scenario, replication, sigma_s, n_iterations) {
  dataset <- generate_areal_dataset(
    scenario, replication, master_seed = master_seed
  )
  method_index <- match(method, methods)
  scenario_index <- match(scenario, scenarios)
  fits <- vector("list", 4L)
  errors <- character()
  for (chain in seq_len(4L)) {
    seed <- master_seed + 900000L + method_index * 10000L +
      scenario_index * 100L + chain
    fit <- tryCatch(
      fit_hh_bsf(method, dataset, sigma_s, n_iterations, n_iterations, seed),
      error = identity
    )
    if (inherits(fit, "error")) {
      errors <- c(errors, sprintf("chain %d: %s", chain, conditionMessage(fit)))
    } else {
      stopifnot(
        fit$iterations == n_iterations,
        fit$basis_rank == 10L,
        !fit$heterogeneity_effects,
        fit$sigma_s == sigma_s
      )
      fits[[chain]] <- fit
    }
  }
  if (length(errors)) {
    row <- data.frame(
      method = method, scenario = scenario, replication = replication,
      n_chains = 4L, n_iterations = n_iterations,
      beta_mean = NA_real_, beta_posterior_sd = NA_real_, beta_mcse = NA_real_,
      beta_relative_mcse = NA_real_, beta_rhat = NA_real_,
      beta_ess_bulk = NA_real_, beta_ess_tail = NA_real_,
      tau_mean = NA_real_, tau_posterior_sd = NA_real_, tau_mcse = NA_real_,
      tau_relative_mcse = NA_real_, tau_rhat = NA_real_,
      tau_ess_bulk = NA_real_, tau_ess_tail = NA_real_,
      latent_coordinates_checked = NA_integer_, latent_warning_count = NA_integer_,
      decision = paste0("fail: ", paste(errors, collapse = " | ")),
      stringsAsFactors = FALSE
    )
    return(list(row = row, timing = NULL))
  }
  raw_fits <- lapply(fits, `[[`, "fit")
  initial_gamma <- do.call(rbind, lapply(raw_fits, function(x) x$gamma.sample[1, ]))
  if (anyDuplicated(data.frame(initial_gamma))) {
    stop("The four chains did not receive distinct latent initial values.")
  }
  beta_draws <- lapply(raw_fits, function(x) {
    x$beta.sample[, match("X", names(stats::coef(x)))]
  })
  tau_draws <- lapply(raw_fits, `[[`, "tau.s.sample")
  beta <- multi_chain_summary(beta_draws, "beta")
  tau <- multi_chain_summary(tau_draws, "tau")
  latent <- latent_chain_summary(raw_fits)
  latent_relative_mcse <- latent$mcse_mean / latent$sd
  latent_warning <- !is.finite(latent$rhat) | latent$rhat > 1.01 |
    !is.finite(latent$ess_bulk) | latent$ess_bulk < 400 |
    !is.finite(latent$ess_tail) | latent$ess_tail < 400 |
    !is.finite(latent_relative_mcse) | latent_relative_mcse > 0.05
  beta_relative_mcse <- beta$mcse_mean / beta$sd
  tau_relative_mcse <- tau$mcse_mean / tau$sd
  failures <- c(
    if (!is.finite(beta$rhat) || beta$rhat > 1.01) "beta_rhat",
    if (!is.finite(beta$ess_bulk) || beta$ess_bulk < 400) "beta_ess_bulk",
    if (!is.finite(beta$ess_tail) || beta$ess_tail < 400) "beta_ess_tail",
    if (!is.finite(beta_relative_mcse) || beta_relative_mcse > 0.05) "beta_relative_mcse",
    if (!is.finite(tau$rhat) || tau$rhat > 1.01) "tau_rhat",
    if (!is.finite(tau$ess_bulk) || tau$ess_bulk < 400) "tau_ess_bulk"
  )
  row <- data.frame(
    method = method, scenario = scenario, replication = replication,
    n_chains = 4L, n_iterations = n_iterations,
    beta_mean = beta$mean,
    beta_posterior_sd = beta$sd,
    beta_mcse = beta$mcse_mean,
    beta_relative_mcse = beta_relative_mcse,
    beta_rhat = beta$rhat,
    beta_ess_bulk = beta$ess_bulk,
    beta_ess_tail = beta$ess_tail,
    tau_mean = tau$mean,
    tau_posterior_sd = tau$sd,
    tau_mcse = tau$mcse_mean,
    tau_relative_mcse = tau_relative_mcse,
    tau_rhat = tau$rhat,
    tau_ess_bulk = tau$ess_bulk,
    tau_ess_tail = tau$ess_tail,
    latent_coordinates_checked = nrow(latent),
    latent_warning_count = sum(latent_warning),
    decision = if (!length(failures)) "pass" else
      paste0("fail: ", paste(failures, collapse = ",")),
    stringsAsFactors = FALSE
  )
  timing <- data.frame(
    method = method, scenario = scenario, replication = replication,
    sigma_s = sigma_s, iterations = n_iterations, chain = seq_len(4L),
    elapsed_seconds = vapply(fits, `[[`, numeric(1), "elapsed_seconds"),
    cpu_seconds = vapply(fits, `[[`, numeric(1), "cpu_seconds"),
    stringsAsFactors = FALSE
  )
  list(row = row, timing = timing)
}

convergence <- vector("list", nrow(selected_cases))
validation_timing <- vector("list", nrow(selected_cases))
for (i in seq_len(nrow(selected_cases))) {
  case <- selected_cases[i, ]
  sigma_s <- selection[[case$method]]$sigma_s
  checked <- validate_case(
    case$method, case$scenario, case$replication, sigma_s, 100000L
  )
  convergence[[i]] <- checked$row
  validation_timing[[i]] <- checked$timing
  utils::write.csv(do.call(rbind, convergence), convergence_file, row.names = FALSE)
  message(sprintf(
    "100000-iteration audit %s / %s: %s",
    case$method, case$scenario, checked$row$decision
  ))
}

convergence <- do.call(rbind, convergence)
for (i in which(convergence$decision != "pass")) {
  case <- convergence[i, ]
  sigma_s <- selection[[case$method]]$sigma_s
  checked <- validate_case(
    case$method, case$scenario, case$replication, sigma_s, 250000L
  )
  convergence[i, ] <- checked$row
  validation_timing[[i]] <- checked$timing
  utils::write.csv(convergence, convergence_file, row.names = FALSE)
  message(sprintf(
    "250000-iteration audit %s / %s: %s",
    case$method, case$scenario, checked$row$decision
  ))
}

expected_columns <- c(
  "method", "scenario", "replication", "n_chains", "n_iterations",
  "beta_mean", "beta_posterior_sd", "beta_mcse", "beta_relative_mcse",
  "beta_rhat", "beta_ess_bulk", "beta_ess_tail",
  "tau_mean", "tau_posterior_sd", "tau_mcse", "tau_relative_mcse",
  "tau_rhat", "tau_ess_bulk", "tau_ess_tail",
  "latent_coordinates_checked", "latent_warning_count", "decision"
)
stopifnot(
  identical(names(convergence), expected_columns),
  isTRUE(all.equal(
    convergence$beta_relative_mcse,
    convergence$beta_mcse / convergence$beta_posterior_sd,
    tolerance = 1e-12
  )),
  isTRUE(all.equal(
    convergence$tau_relative_mcse,
    convergence$tau_mcse / convergence$tau_posterior_sd,
    tolerance = 1e-12
  ))
)
utils::write.csv(convergence, convergence_file, row.names = FALSE)

validation_timing <- do.call(rbind, validation_timing)
production_cost <- do.call(rbind, lapply(seq_len(nrow(convergence)), function(i) {
  case <- convergence[i, ]
  timing <- validation_timing[
    validation_timing$method == case$method &
      validation_timing$scenario == case$scenario &
      validation_timing$iterations == case$n_iterations,
    , drop = FALSE
  ]
  stopifnot(nrow(timing) == 4L)
  mean_elapsed <- mean(timing$elapsed_seconds)
  mean_cpu <- mean(timing$cpu_seconds)
  data.frame(
    method = case$method,
    scenario = case$scenario,
    replication = case$replication,
    sigma_s = unique(timing$sigma_s),
    iterations = case$n_iterations,
    validation_passed = case$decision == "pass",
    mean_elapsed_seconds_per_fit = mean_elapsed,
    mean_cpu_seconds_per_fit = mean_cpu,
    production_replications = 500L,
    projected_serial_wall_seconds = 500 * mean_elapsed,
    projected_cpu_seconds = 500 * mean_cpu,
    stringsAsFactors = FALSE
  )
}))
utils::write.csv(production_cost, cost_file, row.names = FALSE)

if (all(convergence$decision == "pass") &&
    all(convergence$n_iterations == 100000L)) {
  decision <- "A. HH and BSF both pass at 100,000 iterations."
} else if (all(convergence$decision == "pass")) {
  decision <- "B. One or both require 250,000 iterations."
} else {
  decision <- "C. One or both remain unconverged and should not enter the final simulation table."
}
message(decision)
message(sprintf(
  "Projected serial wall time %.2f hours; projected CPU time %.2f hours.",
  sum(production_cost$projected_serial_wall_seconds) / 3600,
  sum(production_cost$projected_cpu_seconds) / 3600
))
