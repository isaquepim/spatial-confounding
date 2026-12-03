# Run the statistical simulation study from simulation/.
# Usage: Rscript analysis/02_run_simulations.R pilot 10

source("R/models/continuous_gam_models.R")
source("R/models/continuous_spde_inla.R")
source("R/models/dsr.R")
source("R/models/discrete_models.R")
source("R/simulation_functions.R")

args <- commandArgs(trailingOnly = TRUE)
run_type <- if (length(args)) args[1] else "pilot"
n_rep <- if (length(args) >= 2L) as.integer(args[2]) else if (run_type == "pilot") 10L else 500L
if (!run_type %in% c("pilot", "final") || !is.finite(n_rep) || n_rep < 1L) {
  stop("Usage: Rscript analysis/02_run_simulations.R pilot 10 | final 500")
}

output_dir <- if (run_type == "pilot") "results/pilot" else "results/simulation"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
master_seed <- 20260904L
scenarios <- simulation_scenarios()$scenario
batch_size <- 25L

thread_variables <- c(
  "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
  "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"
)
if (run_type == "final" &&
    any(Sys.getenv(thread_variables, unset = "") != "1")) {
  stop(
    "Final simulation requires OMP, OPENBLAS, MKL, VECLIB, and NUMEXPR thread limits set to 1 before R starts."
  )
}

detect_physical_cores <- function() {
  if (.Platform$OS.type == "unix" && nzchar(Sys.which("lscpu"))) {
    topology <- tryCatch(
      system2("lscpu", "-p=CORE,SOCKET", stdout = TRUE, stderr = FALSE),
      error = function(e) character()
    )
    topology <- topology[nzchar(topology) & !startsWith(topology, "#")]
    if (length(topology)) return(length(unique(topology)))
  }
  detected <- parallel::detectCores(logical = FALSE)
  if (!is.finite(detected)) detected <- 1L
  as.integer(detected)
}

physical_cores <- detect_physical_cores()
workers <- if (run_type == "final") {
  max(1L, min(8L, physical_cores - 1L))
} else {
  1L
}
if (physical_cores < 2L) workers <- 1L

if (requireNamespace("INLA", quietly = TRUE)) {
  INLA::inla.setOption(num.threads = 1L)
}

if (run_type == "final") {
  convergence_file <- file.path(output_dir, "hh_bsf_convergence_check.csv")
  if (!file.exists(convergence_file)) {
    stop("Final simulations require a passing HH/BSF convergence check.")
  }
  convergence_gate <- utils::read.csv(convergence_file, stringsAsFactors = FALSE)
  if (nrow(convergence_gate) != 10L ||
      !all(convergence_gate$decision == "pass") ||
      !all(convergence_gate$n_chains == 4L) ||
      !all(convergence_gate$n_iterations == 100000L)) {
    stop("Final simulations are blocked by failed HH/BSF convergence checks.")
  }
}

row_result <- function(dataset, method, target, estimate, oracle,
                       variant = "primary", warning = "", k = NA_integer_,
                       basis_rank = NA_integer_, residual_fraction = NA_real_,
                       normalized_frequency = NA_real_, spectral_index = NA_integer_,
                       eigenvalue = NA_real_, selection_status = NA_character_,
                       base_residual_moran_p = NA_real_,
                       smoothing_method = NA_character_,
                       iterations_used = NA_integer_, beta_mcse = NA_real_,
                       beta_posterior_sd = NA_real_, beta_relative_mcse = NA_real_,
                       beta_rhat = NA_real_, beta_ess_bulk = NA_real_,
                       beta_ess_tail = NA_real_, tau_mcse = NA_real_,
                       tau_posterior_sd = NA_real_, tau_relative_mcse = NA_real_,
                       tau_rhat = NA_real_, tau_ess_bulk = NA_real_,
                       tau_ess_tail = NA_real_, beta_accept = NA_real_,
                       gamma_accept = NA_real_, latent_warning_count = NA_integer_,
                       ngspatial_method = NA_character_, sigma_s = NA_real_,
                       attractive = NA_integer_, repulsive = NA_integer_,
                       sigma_b = NA_real_, tau_s_prior_shape = NA_real_,
                       tau_s_prior_scale = NA_real_) {
  data.frame(
    support = dataset$support,
    scenario = dataset$scenario,
    replication = as.integer(sub(".*_", "", dataset$dataset_id)),
    dataset_id = dataset$dataset_id,
    method = method,
    variant = variant,
    target = target,
    estimate = as.numeric(estimate),
    oracle = as.numeric(oracle),
    success = TRUE,
    warning = paste(warning[nzchar(warning)], collapse = " | "),
    error_message = "",
    k = as.integer(k),
    basis_rank = as.integer(basis_rank),
    selection_status = as.character(selection_status),
    base_residual_moran_p = as.numeric(base_residual_moran_p),
    normalized_frequency = as.numeric(normalized_frequency),
    spectral_index = as.integer(spectral_index),
    eigenvalue = as.numeric(eigenvalue),
    residual_exposure_fraction = as.numeric(residual_fraction),
    smoothing_method = as.character(smoothing_method),
    iterations_used = as.integer(iterations_used),
    beta_mcse = as.numeric(beta_mcse),
    beta_posterior_sd = as.numeric(beta_posterior_sd),
    beta_relative_mcse = as.numeric(beta_relative_mcse),
    beta_rhat = as.numeric(beta_rhat),
    beta_ess_bulk = as.numeric(beta_ess_bulk),
    beta_ess_tail = as.numeric(beta_ess_tail),
    tau_mcse = as.numeric(tau_mcse),
    tau_posterior_sd = as.numeric(tau_posterior_sd),
    tau_relative_mcse = as.numeric(tau_relative_mcse),
    tau_rhat = as.numeric(tau_rhat),
    tau_ess_bulk = as.numeric(tau_ess_bulk),
    tau_ess_tail = as.numeric(tau_ess_tail),
    beta_accept = as.numeric(beta_accept),
    gamma_accept = as.numeric(gamma_accept),
    latent_warning_count = as.integer(latent_warning_count),
    ngspatial_method = as.character(ngspatial_method),
    sigma_s = as.numeric(sigma_s),
    attractive = as.integer(attractive),
    repulsive = as.integer(repulsive),
    sigma_b = as.numeric(sigma_b),
    tau_s_prior_shape = as.numeric(tau_s_prior_shape),
    tau_s_prior_scale = as.numeric(tau_s_prior_scale),
    stringsAsFactors = FALSE
  )
}

failure_result <- function(dataset, method, target, error_message,
                           variant = "primary", warning = "",
                           k = NA_integer_) {
  out <- row_result(dataset, method, target, NA_real_, NA_real_, variant,
                    warning, k = k)
  out$success <- FALSE
  out$error_message <- error_message
  out
}

run_captured <- function(dataset, method, target, expression, extractor,
                         variant = "primary", k = NA_integer_) {
  caught <- capture_conditions(force(expression))
  warning_text <- paste(caught$warnings, collapse = " | ")
  if (caught$error) {
    return(failure_result(dataset, method, target,
                          conditionMessage(caught$value), variant, warning_text, k))
  }
  extracted <- tryCatch(extractor(caught$value), error = function(e) e)
  if (inherits(extracted, "error")) {
    return(failure_result(dataset, method, target,
                          conditionMessage(extracted), variant, warning_text, k))
  }
  if (!all(is.finite(c(extracted$estimate, extracted$oracle)))) {
    return(failure_result(dataset, method, target,
                          "Successful extraction produced non-finite estimate or oracle.",
                          variant, warning_text, k))
  }
  value_or <- function(x, default) if (is.null(x) || !length(x)) default else x
  row_result(
    dataset, method, target, extracted$estimate, extracted$oracle,
    variant = variant,
    warning = c(warning_text, value_or(extracted$warning, "")),
    k = if (is.null(extracted$k)) k else extracted$k,
    basis_rank = value_or(extracted$basis_rank, NA_integer_),
    selection_status = value_or(extracted$selection_status, NA_character_),
    base_residual_moran_p = value_or(extracted$base_residual_moran_p, NA_real_),
    smoothing_method = value_or(extracted$smoothing_method, NA_character_),
    residual_fraction = value_or(extracted$residual_fraction, NA_real_),
    normalized_frequency = value_or(extracted$normalized_frequency, NA_real_),
    spectral_index = value_or(extracted$spectral_index, NA_integer_),
    eigenvalue = value_or(extracted$eigenvalue, NA_real_)
  )
}

parametric_summary <- function(fit, term) {
  table <- summary(fit)$coefficients
  if (is.null(table)) table <- summary(fit)$p.table
  list(estimate = stats::coef(fit)[term], se = table[term, "Std. Error"])
}

spatial_plus_checks <- function(dataset, primary_result) {
  set.seed(dataset$seed + 701L)
  checks100 <- c(
    exposure = mgcv::k.check(primary_result$exposure_fits[[1]])[1, "p-value"],
    outcome = mgcv::k.check(primary_result$fit)[1, "p-value"]
  )
  fit150 <- fit_model_spatial_plus(
    dataset$data, "Y", "X", c("coord_x", "coord_y"), gaussian(),
    k_sp = 150L, method_gam = "REML"
  )
  set.seed(dataset$seed + 702L)
  checks150 <- c(
    exposure = mgcv::k.check(fit150$exposure_fits[[1]])[1, "p-value"],
    outcome = mgcv::k.check(fit150$fit)[1, "p-value"]
  )
  beta100 <- stats::coef(primary_result$fit)["r_X"]
  beta150 <- stats::coef(fit150$fit)["r_X"]
  sprintf(
    "basis_check:k100_p_exposure=%.4g,k100_p_outcome=%.4g,k150_p_exposure=%.4g,k150_p_outcome=%.4g,beta150_minus_beta100=%.8g",
    checks100[1], checks100[2], checks150[1], checks150[2], beta150 - beta100
  )
}

summarise_production_chain <- function(samples, variable) {
  values <- array(
    as.numeric(samples), dim = c(length(samples), 1L, 1L),
    dimnames = list(iteration = NULL, chain = NULL, variable = variable)
  )
  posterior::summarise_draws(
    posterior::as_draws_array(values),
    mean = mean, sd = sd, mcse_mean = posterior::mcse_mean,
    ess_bulk = posterior::ess_bulk, ess_tail = posterior::ess_tail
  )
}

summarise_production_latent <- function(samples) {
  q <- ncol(samples)
  values <- array(
    as.numeric(samples), dim = c(nrow(samples), 1L, q),
    dimnames = list(
      iteration = NULL, chain = NULL,
      variable = paste0("gamma_", seq_len(q))
    )
  )
  posterior::summarise_draws(
    posterior::as_draws_array(values),
    mean = mean, sd = sd, mcse_mean = posterior::mcse_mean,
    ess_bulk = posterior::ess_bulk, ess_tail = posterior::ess_tail
  )
}

ngspatial_production_diagnostics <- function(result) {
  fit <- result$fit
  beta_index <- match("X", names(stats::coef(fit)))
  if (is.na(beta_index)) stop("ngspatial production fit has no X coefficient.")
  beta <- summarise_production_chain(fit$beta.sample[, beta_index], "beta")
  tau <- summarise_production_chain(fit$tau.s.sample, "tau")
  latent <- summarise_production_latent(fit$gamma.sample)
  latent_relative_mcse <- latent$mcse_mean / latent$sd
  latent_warning <- !is.finite(latent$ess_bulk) | latent$ess_bulk < 400 |
    !is.finite(latent$ess_tail) | latent$ess_tail < 400 |
    !is.finite(latent_relative_mcse) | latent_relative_mcse > 0.05
  list(
    iterations_used = fit$iter,
    beta_mcse = beta$mcse_mean,
    beta_posterior_sd = beta$sd,
    beta_relative_mcse = beta$mcse_mean / beta$sd,
    beta_rhat = NA_real_,
    beta_ess_bulk = beta$ess_bulk,
    beta_ess_tail = beta$ess_tail,
    tau_mcse = tau$mcse_mean,
    tau_posterior_sd = tau$sd,
    tau_relative_mcse = tau$mcse_mean / tau$sd,
    tau_rhat = NA_real_,
    tau_ess_bulk = tau$ess_bulk,
    tau_ess_tail = tau$ess_tail,
    beta_accept = fit$beta.accept,
    gamma_accept = fit$gamma.accept,
    latent_warning_count = sum(latent_warning)
  )
}

format_ngspatial_diagnostics <- function(diagnostics) {
  sprintf(
    paste0(
      "iterations=%d,beta_mcse=%.10g,beta_posterior_sd=%.10g,",
      "beta_relative_mcse=%.10g,beta_ess_bulk=%.10g,beta_ess_tail=%.10g,",
      "tau_mcse=%.10g,tau_posterior_sd=%.10g,tau_relative_mcse=%.10g,",
      "tau_ess_bulk=%.10g,tau_ess_tail=%.10g,beta_accept=%.10g,",
      "gamma_accept=%.10g,latent_warning_count=%d"
    ),
    diagnostics$iterations_used,
    diagnostics$beta_mcse,
    diagnostics$beta_posterior_sd,
    diagnostics$beta_relative_mcse,
    diagnostics$beta_ess_bulk,
    diagnostics$beta_ess_tail,
    diagnostics$tau_mcse,
    diagnostics$tau_posterior_sd,
    diagnostics$tau_relative_mcse,
    diagnostics$tau_ess_bulk,
    diagnostics$tau_ess_tail,
    diagnostics$beta_accept,
    diagnostics$gamma_accept,
    diagnostics$latent_warning_count
  )
}

failed_ngspatial_diagnostics <- function(estimate, oracle, diagnostics) {
  c(
    if (!is.finite(estimate)) sprintf("coefficient_nonfinite=%s", estimate),
    if (!is.finite(oracle)) sprintf("oracle_nonfinite=%s", oracle),
    if (!is.finite(diagnostics$beta_relative_mcse) ||
        diagnostics$beta_relative_mcse > 0.05) {
      sprintf("beta_relative_mcse=%.17g exceeds 0.05",
              diagnostics$beta_relative_mcse)
    },
    if (!is.finite(diagnostics$beta_ess_bulk) ||
        diagnostics$beta_ess_bulk < 400) {
      sprintf("beta_ess_bulk=%.17g is below 400", diagnostics$beta_ess_bulk)
    },
    if (!is.finite(diagnostics$beta_ess_tail) ||
        diagnostics$beta_ess_tail < 400) {
      sprintf("beta_ess_tail=%.17g is below 400", diagnostics$beta_ess_tail)
    },
    if (!is.finite(diagnostics$tau_relative_mcse) ||
        diagnostics$tau_relative_mcse > 0.05) {
      sprintf("tau_relative_mcse=%.17g exceeds 0.05",
              diagnostics$tau_relative_mcse)
    },
    if (!is.finite(diagnostics$tau_ess_bulk) ||
        diagnostics$tau_ess_bulk < 400) {
      sprintf("tau_ess_bulk=%.17g is below 400", diagnostics$tau_ess_bulk)
    }
  )
}

ngspatial_result_row <- function(dataset, method) {
  is_hh <- method == "HH"
  target <- if (is_hh) "delta_X" else "beta_BSF_q"
  method_argument <- if (is_hh) "RSR" else "BSF"
  base_seed <- dataset$seed + if (is_hh) 103L else 104L
  attempt <- function(iterations, seed) {
    caught <- capture_conditions(
      if (is_hh) {
        fit_model_hh(
          dataset$data, dataset$data$E, dataset$W,
          attractive = 10L, repulsive = 0L,
          minit = iterations, maxit = iterations, tol = 0.01,
          sigma_s = 0.04, seed = seed, enforce_beta_diagnostic = FALSE
        )
      } else {
        fit_model_bsf(
          dataset$data, dataset$data$E, dataset$W,
          attractive = 10L, repulsive = 0L,
          minit = iterations, maxit = iterations, tol = 0.01,
          sigma_s = 0.04, seed = seed, enforce_beta_diagnostic = FALSE
        )
      }
    )
    if (caught$error) return(list(error = caught$value, warnings = caught$warnings))
    extracted <- tryCatch({
      result <- caught$value
      diagnostics <- ngspatial_production_diagnostics(result)
      estimate <- result$beta
      oracle <- ngspatial_oracle(result, dataset$mu, dataset$data$E)
      list(
        result = result, diagnostics = diagnostics,
        estimate = estimate, oracle = oracle,
        failures = failed_ngspatial_diagnostics(estimate, oracle, diagnostics)
      )
    }, error = identity)
    if (inherits(extracted, "error")) {
      return(list(error = extracted, warnings = caught$warnings))
    }
    extracted$error <- NULL
    extracted$warnings <- caught$warnings
    extracted
  }

  fitted <- attempt(100000L, base_seed)
  if (!is.null(fitted$error)) {
    row <- failure_result(
      dataset, method, target,
      paste0("100000-iteration ngspatial fit failed: ", conditionMessage(fitted$error)),
      warning = paste(fitted$warnings, collapse = " | ")
    )
    row$basis_rank <- 10L
    row$ngspatial_method <- method_argument
    row$sigma_s <- 0.04
    row$attractive <- 10L
    row$repulsive <- 0L
    row$sigma_b <- 100
    row$tau_s_prior_shape <- 0.5
    row$tau_s_prior_scale <- 2000
    return(row)
  }
  retry_reason <- fitted$failures
  first_warnings <- fitted$warnings
  if (length(retry_reason)) {
    fitted <- attempt(200000L, base_seed + 1000000L)
    if (!is.null(fitted$error)) {
      row <- failure_result(
        dataset, method, target,
        paste0(
          "100000-iteration numerical criteria failed: ",
          paste(retry_reason, collapse = "; "),
          "; 200000-iteration retry failed: ", conditionMessage(fitted$error)
        ),
        warning = paste(fitted$warnings, collapse = " | ")
      )
      row$basis_rank <- 10L
      row$ngspatial_method <- method_argument
      row$sigma_s <- 0.04
      row$attractive <- 10L
      row$repulsive <- 0L
      row$sigma_b <- 100
      row$tau_s_prior_shape <- 0.5
      row$tau_s_prior_scale <- 2000
      return(row)
    }
  }

  result <- fitted$result
  diagnostics <- fitted$diagnostics
  warning_text <- unique(c(
    first_warnings,
    fitted$warnings,
    if (length(retry_reason)) paste0(
      "100000-iteration retry trigger: ", paste(retry_reason, collapse = "; ")
    ),
    format_ngspatial_diagnostics(diagnostics)
  ))
  row <- row_result(
    dataset, method, target,
    estimate = fitted$estimate,
    oracle = fitted$oracle,
    warning = paste(warning_text[nzchar(warning_text)], collapse = " | "),
    basis_rank = result$basis_rank,
    iterations_used = diagnostics$iterations_used,
    beta_mcse = diagnostics$beta_mcse,
    beta_posterior_sd = diagnostics$beta_posterior_sd,
    beta_relative_mcse = diagnostics$beta_relative_mcse,
    beta_rhat = diagnostics$beta_rhat,
    beta_ess_bulk = diagnostics$beta_ess_bulk,
    beta_ess_tail = diagnostics$beta_ess_tail,
    tau_mcse = diagnostics$tau_mcse,
    tau_posterior_sd = diagnostics$tau_posterior_sd,
    tau_relative_mcse = diagnostics$tau_relative_mcse,
    tau_rhat = diagnostics$tau_rhat,
    tau_ess_bulk = diagnostics$tau_ess_bulk,
    tau_ess_tail = diagnostics$tau_ess_tail,
    beta_accept = diagnostics$beta_accept,
    gamma_accept = diagnostics$gamma_accept,
    latent_warning_count = diagnostics$latent_warning_count,
    ngspatial_method = method_argument,
    sigma_s = result$sigma_s,
    attractive = result$attractive,
    repulsive = result$repulsive,
    sigma_b = result$fit$hyper$sigma.b,
    tau_s_prior_shape = 0.5,
    tau_s_prior_scale = 2000
  )
  if (length(fitted$failures)) {
    row$success <- FALSE
    row$estimate <- NA_real_
    row$oracle <- NA_real_
    row$error_message <- paste0(
      "200000-iteration numerical criteria failed: ",
      paste(fitted$failures, collapse = "; ")
    )
  }
  row
}

# Model fits receive only the observed data. The latent field and generating
# mean held in dataset are used to calculate comparison references separately.
fit_point_dataset <- function(dataset) {
  dat <- dataset$data
  rows <- list()
  rows[["NS"]] <- run_captured(
    dataset, "NS", "beta_NS_star",
    fit_model_ns_glm(dat, "Y", "X", gaussian()),
    function(res) list(
      estimate = stats::coef(res$fit)["X"],
      oracle = gaussian_projection_oracle(dataset$mu, dat),
      basis_rank = NA_integer_, residual_fraction = NA_real_, warning = ""
    )
  )
  rows[["SP"]] <- run_captured(
    dataset, "SP", "beta_X",
    fit_model_spatial_gam(dat, "Y", "X", c("coord_x", "coord_y"),
                          gaussian(), k_sp = 100L, method_gam = "REML"),
    function(res) list(
      estimate = stats::coef(res$fit)["X"], oracle = 0.5,
      basis_rank = res$fit$rank, residual_fraction = NA_real_, warning = ""
    )
  )
  rows[["SPDE"]] <- run_captured(
    dataset, "SPDE", "beta_X",
    fit_model_spde(dat, "Y", "X", c("coord_x", "coord_y"), gaussian()),
    function(res) list(
      estimate = res$fit$summary.fixed["X", "mean"], oracle = 0.5,
      basis_rank = res$mesh_nodes, residual_fraction = NA_real_, warning = ""
    )
  )
  rows[["SpatialPlus"]] <- run_captured(
    dataset, "SpatialPlus", "beta_Splus_k100",
    fit_model_spatial_plus(dat, "Y", "X", c("coord_x", "coord_y"), gaussian(),
                           k_sp = 100L, method_gam = "REML"),
    function(res) {
      check_text <- if (run_type == "pilot") spatial_plus_checks(dataset, res) else ""
      list(
        estimate = stats::coef(res$fit)["r_X"],
        oracle = gam_fixed_smoothing_oracle(res$fit, res$dat_resid,
                                             dataset$mu, "r_X", gaussian()),
        k = res$k_sp, basis_rank = res$basis_rank,
        smoothing_method = "REML",
        residual_fraction = sum(res$dat_resid$r_X^2) /
          sum((dat$X - mean(dat$X))^2), warning = check_text
      )
    }, k = 100L
  )
  rows[["RSR_GAM"]] <- run_captured(
    dataset, "RSR_GAM", "delta_X",
    fit_rsr_gam(dat, "Y", "X", c("coord_x", "coord_y"),
                k_sp = 100L, family = gaussian(), method = "REML"),
    function(fit) list(
      estimate = stats::coef(fit)["X"], oracle = rsr_gam_oracle(fit, dataset$mu),
      basis_rank = attr(fit, "rsr_basis_rank"),
      residual_fraction = NA_real_, warning = ""
    )
  )
  rows[["GSEM"]] <- run_captured(
    dataset, "GSEM", "beta_PL",
    {
      residuals <- compute_spatial_plus_residuals(
        dat, "X", c("coord_x", "coord_y"), 100L, "REML"
      )
      fit_model_gsem(dat, "Y", gaussian(), "REML", residuals)
    },
    function(res) list(
      estimate = stats::coef(res$fit)["r_X"], oracle = 0.5,
      basis_rank = res$fit$rank, residual_fraction = NA_real_, warning = ""
    )
  )
  set.seed(dataset$seed + 900L)
  folds <- sample(rep(seq_len(5L), length.out = nrow(dat)))
  rows[["DSR"]] <- run_captured(
    dataset, "DSR", "beta_PL",
    fit_model_dsr(dat, "Y", "X", c("coord_x", "coord_y"),
                  folds = folds, K = 5L, seed = dataset$seed + 900L),
    function(res) list(
      estimate = res$estimate["X"], oracle = 0.5,
      basis_rank = NA_integer_,
      residual_fraction = res$residual_exposure_fraction["X"],
      warning = res$departure
    )
  )
  do.call(rbind, rows)
}

# Use the same Poisson counts, offsets, and graph for every areal method
# within a replicate. Keep the whole eCAR curve as well as three summaries.
fit_areal_dataset <- function(dataset) {
  dat <- dataset$data
  W <- dataset$W
  E <- dat$E
  validate_areal_inputs(dat, E, W, dataset$area_id)
  rows <- list()
  paths <- list()

  rows[["NS"]] <- run_captured(
    dataset, "NS", "beta_NS_star", fit_model_ns_poisson(dat, E),
    function(res) list(
      estimate = res$beta, oracle = poisson_projection_oracle(dataset$mu, dat, E),
      basis_rank = NA_integer_, residual_fraction = NA_real_, warning = ""
    )
  )
  rows[["BYM"]] <- run_captured(
    dataset, "BYM", "beta_X", fit_model_bym(dat, E, W),
    function(res) list(
      estimate = res$beta, oracle = 0.5,
      basis_rank = nrow(W) - 1L, residual_fraction = NA_real_, warning = "legacy_bym"
    )
  )
  rows[["SpatialPlus"]] <- run_captured(
    dataset, "SpatialPlus", "beta_Splus_k100",
    fit_model_spatial_plus_poisson(dat, E, c("coord_x", "coord_y"),
                                   k_sp = 100L, method_gam = "REML"),
    function(res) list(
      estimate = res$beta,
      oracle = gam_fixed_smoothing_oracle(
        res$fit, res$data, dataset$mu, "X_resid", stats::quasipoisson()
      ),
      k = res$k_sp, basis_rank = res$basis_rank,
      smoothing_method = res$method_gam,
      residual_fraction = res$residual_exposure_fraction, warning = ""
    ), k = 100L
  )
  rows[["MEF"]] <- run_captured(
    dataset, "MEF", "beta_MEF_q",
    fit_model_me(dat, E, W, seed = dataset$seed + 101L),
    function(res) list(
      estimate = res$beta,
      oracle = poisson_projection_oracle(dataset$mu, dat, E,
                                          extra_basis = res$basis),
      basis_rank = res$basis_rank,
      selection_status = res$selection_status,
      base_residual_moran_p = res$base_residual_moran_p,
      residual_fraction = NA_real_, warning = ""
    )
  )
  rows[["SPOCK"]] <- run_captured(
    dataset, "SPOCK", "beta_SPOCK_G",
    fit_model_spock(dat, E, W, c("coord_x", "coord_y")),
    function(res) list(
      estimate = res$beta, oracle = spock_oracle(res, dataset$mu, E),
      basis_rank = qr(diag(rowSums(res$graph)) - res$graph)$rank,
      residual_fraction = NA_real_, warning = ""
    )
  )

  ecar_caught <- capture_conditions(
    fit_model_spectral(dat, E, W, seed = dataset$seed + 102L)
  )
  if (ecar_caught$error) {
    for (label in c("low", "mid", "high")) {
      rows[[paste0("eCAR_", label)]] <- failure_result(
        dataset, paste0("eCAR_", label), "beta_omega",
        conditionMessage(ecar_caught$value), warning = paste(ecar_caught$warnings, collapse = " | ")
      )
    }
    paths[[1]] <- data.frame(
      scenario = dataset$scenario, replication = as.integer(sub(".*_", "", dataset$dataset_id)),
      dataset_id = dataset$dataset_id, spectral_index = NA_integer_, eigenvalue = NA_real_,
      normalized_frequency = NA_real_, effect_scale = "log_rate_coefficient",
      estimate = NA_real_, oracle = NA_real_, success = FALSE,
      error_message = conditionMessage(ecar_caught$value), stringsAsFactors = FALSE
    )
  } else {
    ecar <- ecar_caught$value
    oracle_caught <- capture_conditions(ecar_path_oracle(ecar, dat, W, dataset$mu, E))
    if (oracle_caught$error) {
      for (label in c("low", "mid", "high")) {
        rows[[paste0("eCAR_", label)]] <- failure_result(
          dataset, paste0("eCAR_", label), "beta_omega",
          conditionMessage(oracle_caught$value),
          warning = paste(c(ecar_caught$warnings, oracle_caught$warnings), collapse = " | ")
        )
      }
    } else {
      for (i in seq_len(nrow(ecar$selected))) {
        selected <- ecar$selected[i, ]
        label <- as.character(selected$model)
        rows[[label]] <- row_result(
          dataset, label, "beta_omega", selected$beta,
          oracle_caught$value$selected[i],
          warning = paste(c(ecar_caught$warnings, oracle_caught$warnings), collapse = " | "),
          normalized_frequency = selected$normalized_frequency,
          spectral_index = selected$spectral_index,
          eigenvalue = selected$eigenvalue
        )
      }
    }
    path_index <- ecar$path$spectral_index
    paths[[1]] <- data.frame(
      scenario = dataset$scenario,
      replication = as.integer(sub(".*_", "", dataset$dataset_id)),
      dataset_id = dataset$dataset_id,
      spectral_index = path_index,
      eigenvalue = ecar$path$eigenvalue,
      normalized_frequency = ecar$path$normalized_frequency,
      effect_scale = ecar$effect_scale,
      estimate = ecar$path$estimate,
      oracle = if (oracle_caught$error) NA_real_ else oracle_caught$value$path[path_index],
      success = !oracle_caught$error,
      error_message = if (oracle_caught$error) conditionMessage(oracle_caught$value) else "",
      stringsAsFactors = FALSE
    )
  }

  rows[["HH"]] <- ngspatial_result_row(dataset, "HH")
  rows[["BSF"]] <- ngspatial_result_row(dataset, "BSF")
  list(estimates = do.call(rbind, rows), paths = do.call(rbind, paths))
}

expected_methods <- list(
  point = c("NS", "SP", "SPDE", "SpatialPlus", "RSR_GAM", "GSEM", "DSR"),
  areal = c("NS", "BYM", "SpatialPlus", "MEF", "SPOCK",
            "eCAR_low", "eCAR_mid", "eCAR_high", "HH", "BSF")
)
support_order <- c("point", "areal")
method_order <- c(expected_methods$point, expected_methods$areal)

order_estimate_rows <- function(x) {
  if (!nrow(x)) return(x)
  ordering <- order(
    match(x$support, support_order), match(x$scenario, scenarios),
    x$replication, match(x$method, method_order), x$variant
  )
  x <- x[ordering, , drop = FALSE]
  rownames(x) <- NULL
  x
}

order_path_rows <- function(x) {
  if (is.null(x) || !nrow(x)) return(x)
  ordering <- order(
    match(x$scenario, scenarios), x$replication,
    x$spectral_index, na.last = TRUE
  )
  x <- x[ordering, , drop = FALSE]
  rownames(x) <- NULL
  x
}

write_gzip_csv <- function(x, path) {
  connection <- gzfile(path, open = "wt")
  on.exit(close(connection), add = TRUE)
  utils::write.csv(x, connection, row.names = FALSE)
}

atomic_save_rds <- function(object, path) {
  temporary <- paste0(path, ".tmp")
  saveRDS(object, temporary, compress = "xz")
  if (!file.rename(temporary, path)) stop("Could not atomically save ", path)
}

dataset_identifier <- function(support, scenario, replication) {
  sprintf("%s_%s_%04d", support, scenario, replication)
}

worker_failure <- function(support, scenario, replication, error_message) {
  dataset <- list(
    support = support, scenario = scenario,
    dataset_id = dataset_identifier(support, scenario, replication)
  )
  targets <- if (support == "point") {
    c(
      NS = "beta_NS_star", SP = "beta_X", SPDE = "beta_X",
      SpatialPlus = "beta_Splus_k100", RSR_GAM = "delta_X",
      GSEM = "beta_PL", DSR = "beta_PL"
    )
  } else {
    c(
      NS = "beta_NS_star", BYM = "beta_X", SpatialPlus = "beta_Splus_k100",
      MEF = "beta_MEF_q", SPOCK = "beta_SPOCK_G",
      eCAR_low = "beta_omega", eCAR_mid = "beta_omega",
      eCAR_high = "beta_omega", HH = "delta_X", BSF = "beta_BSF_q"
    )
  }
  estimates <- do.call(rbind, lapply(names(targets), function(method) {
    failure_result(dataset, method, targets[[method]], error_message)
  }))
  ng <- estimates$method %in% c("HH", "BSF")
  estimates$basis_rank[ng] <- 10L
  estimates$ngspatial_method[estimates$method == "HH"] <- "RSR"
  estimates$ngspatial_method[estimates$method == "BSF"] <- "BSF"
  estimates$sigma_s[ng] <- 0.04
  estimates$attractive[ng] <- 10L
  estimates$repulsive[ng] <- 0L
  estimates$sigma_b[ng] <- 100
  estimates$tau_s_prior_shape[ng] <- 0.5
  estimates$tau_s_prior_scale[ng] <- 2000
  paths <- if (support == "areal") data.frame(
    scenario = scenario, replication = replication,
    dataset_id = dataset$dataset_id, spectral_index = NA_integer_,
    eigenvalue = NA_real_, normalized_frequency = NA_real_,
    effect_scale = "log_rate_coefficient", estimate = NA_real_, oracle = NA_real_,
    success = FALSE, error_message = error_message, stringsAsFactors = FALSE
  ) else NULL
  list(estimates = estimates, paths = paths)
}

fit_replication_worker <- function(support, scenario, replication) {
  tryCatch({
    Sys.setenv(
      OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
      VECLIB_MAXIMUM_THREADS = "1", NUMEXPR_NUM_THREADS = "1"
    )
    if (requireNamespace("INLA", quietly = TRUE)) {
      INLA::inla.setOption(num.threads = 1L)
    }
    dataset <- if (support == "point") {
      generate_point_dataset(scenario, replication, master_seed = master_seed)
    } else {
      generate_areal_dataset(scenario, replication, master_seed = master_seed)
    }
    if (support == "point") {
      list(estimates = fit_point_dataset(dataset), paths = NULL)
    } else {
      fit_areal_dataset(dataset)
    }
  }, error = function(e) {
    worker_failure(
      support, scenario, replication,
      paste0("Replication worker failed: ", conditionMessage(e))
    )
  })
}

checkpoint_dir <- file.path(output_dir, "final_checkpoints")
manifest_file <- file.path(checkpoint_dir, "manifest.rds")
completed_file <- file.path(output_dir, "final_completed_dataset_ids.csv")
timing_file <- file.path(output_dir, "final_run_timing.csv")
log_file <- file.path(output_dir, "final_run.log")

run_signature <- list(
  run_type = run_type, n_rep = n_rep, master_seed = master_seed,
  scenarios = scenarios, supports = support_order,
  expected_methods = expected_methods, batch_size = batch_size,
  hh_bsf_iterations = 100000L, hh_bsf_sigma_s = 0.04
)

if (file.exists(manifest_file)) {
  manifest <- readRDS(manifest_file)
  if (!identical(manifest$run_signature, run_signature)) {
    stop("Existing final checkpoint has a different run specification.")
  }
} else {
  if (dir.exists(checkpoint_dir) && length(list.files(checkpoint_dir))) {
    stop("Checkpoint directory contains files but no compatible manifest.")
  }
  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  manifest <- list(
    run_signature = run_signature, shard_files = character(),
    completed_dataset_ids = character(), timing = data.frame(),
    started_at = format(Sys.time(), tz = "America/Sao_Paulo", usetz = TRUE)
  )
  writeLines(character(), log_file)
  atomic_save_rds(manifest, manifest_file)
}

log_message <- function(...) {
  line <- sprintf(...)
  stamped <- sprintf(
    "[%s] %s", format(Sys.time(), tz = "America/Sao_Paulo", usetz = TRUE), line
  )
  message(stamped)
  cat(stamped, "\n", file = log_file, append = TRUE)
}

load_checkpoint_shards <- function(shard_files) {
  if (!length(shard_files)) {
    return(list(estimates = NULL, paths = NULL))
  }
  shards <- lapply(shard_files, readRDS)
  list(
    estimates = do.call(rbind, lapply(shards, `[[`, "estimates")),
    paths = do.call(rbind, Filter(Negate(is.null), lapply(shards, `[[`, "paths")))
  )
}

checkpoint <- load_checkpoint_shards(manifest$shard_files)
accumulated_estimates <- checkpoint$estimates
accumulated_paths <- checkpoint$paths
total_datasets <- length(support_order) * length(scenarios) * n_rep

log_message(
  "Starting/resuming %s run with %d physical cores, %d workers, batch size %d, and %d completed datasets.",
  run_type, physical_cores, workers, batch_size,
  length(manifest$completed_dataset_ids)
)

for (support in support_order) for (scenario in scenarios) {
  replication_batches <- split(
    seq_len(n_rep), ceiling(seq_len(n_rep) / batch_size)
  )
  for (batch_index in seq_along(replication_batches)) {
    replications <- replication_batches[[batch_index]]
    ids <- vapply(replications, function(replication) {
      dataset_identifier(support, scenario, replication)
    }, character(1))
    pending <- !ids %in% manifest$completed_dataset_ids
    if (!any(pending)) next
    replications <- replications[pending]
    ids <- ids[pending]
    batch_started <- proc.time()[["elapsed"]]
    log_message(
      "Running %s / %s batch %d (%d datasets: replications %d-%d).",
      support, scenario, batch_index, length(replications),
      min(replications), max(replications)
    )
    arguments <- lapply(replications, function(replication) {
      list(support = support, scenario = scenario, replication = replication)
    })
    if (workers > 1L && .Platform$OS.type == "unix") {
      batch_results <- parallel::mclapply(
        arguments,
        function(x) do.call(fit_replication_worker, x),
        mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE
      )
    } else {
      batch_results <- lapply(
        arguments, function(x) do.call(fit_replication_worker, x)
      )
    }
    batch_estimates <- order_estimate_rows(do.call(
      rbind, lapply(batch_results, `[[`, "estimates")
    ))
    batch_paths_list <- Filter(Negate(is.null), lapply(batch_results, `[[`, "paths"))
    batch_paths <- if (length(batch_paths_list)) {
      order_path_rows(do.call(rbind, batch_paths_list))
    } else {
      NULL
    }
    for (dataset_id in ids) {
      z <- batch_estimates[batch_estimates$dataset_id == dataset_id, ]
      stopifnot(
        nrow(z) == length(expected_methods[[support]]),
        setequal(z$method, expected_methods[[support]])
      )
    }
    shard_file <- file.path(
      checkpoint_dir,
      sprintf("%s_%s_batch_%03d.rds", support, scenario, batch_index)
    )
    atomic_save_rds(
      list(estimates = batch_estimates, paths = batch_paths), shard_file
    )
    manifest$shard_files <- c(manifest$shard_files, shard_file)
    manifest$completed_dataset_ids <- c(manifest$completed_dataset_ids, ids)
    accumulated_estimates <- order_estimate_rows(rbind(
      accumulated_estimates, batch_estimates
    ))
    if (!is.null(batch_paths)) {
      accumulated_paths <- rbind(accumulated_paths, batch_paths)
    }
    batch_elapsed <- proc.time()[["elapsed"]] - batch_started
    cumulative_elapsed <- sum(c(manifest$timing$batch_elapsed_seconds, batch_elapsed))
    completed_count <- length(manifest$completed_dataset_ids)
    estimated_remaining <- if (completed_count) {
      cumulative_elapsed / completed_count * (total_datasets - completed_count)
    } else {
      NA_real_
    }
    timing_row <- data.frame(
      support = support, scenario = scenario, batch_index = batch_index,
      replication_min = min(replications), replication_max = max(replications),
      datasets_completed_in_batch = length(replications), workers = workers,
      batch_elapsed_seconds = batch_elapsed,
      cumulative_elapsed_seconds = cumulative_elapsed,
      estimated_remaining_seconds = estimated_remaining,
      completed_datasets = completed_count, total_datasets = total_datasets,
      completed_at = format(Sys.time(), tz = "America/Sao_Paulo", usetz = TRUE),
      stringsAsFactors = FALSE
    )
    manifest$timing <- rbind(manifest$timing, timing_row)
    atomic_save_rds(manifest, manifest_file)
    write_gzip_csv(
      accumulated_estimates,
      file.path(output_dir, "simulation_estimates.csv.gz")
    )
    accumulated_failures <- accumulated_estimates[!accumulated_estimates$success,
      c("support", "scenario", "replication", "dataset_id", "method",
        "variant", "error_message"), drop = FALSE]
    utils::write.csv(
      accumulated_failures,
      file.path(output_dir, "simulation_failures.csv"), row.names = FALSE
    )
    completed_data <- data.frame(
      dataset_id = sort(unique(manifest$completed_dataset_ids)),
      stringsAsFactors = FALSE
    )
    completed_data$support <- sub("_.*", "", completed_data$dataset_id)
    completed_data$scenario <- sub("^(point|areal)_", "", completed_data$dataset_id)
    completed_data$scenario <- sub("_[0-9]{4}$", "", completed_data$scenario)
    completed_data$completed_method_keys <- vapply(
      completed_data$dataset_id,
      function(id) sum(accumulated_estimates$dataset_id == id), integer(1)
    )
    utils::write.csv(completed_data, completed_file, row.names = FALSE)
    utils::write.csv(manifest$timing, timing_file, row.names = FALSE)
    log_message(
      paste0(
        "Completed batch in %.1f seconds; %d/%d datasets complete; ",
        "estimated remaining %.2f hours."
      ),
      batch_elapsed, completed_count, total_datasets,
      estimated_remaining / 3600
    )
  }
}

estimates <- order_estimate_rows(accumulated_estimates)
ecar_paths <- order_path_rows(accumulated_paths)
write_gzip_csv(estimates, file.path(output_dir, "simulation_estimates.csv.gz"))
write_gzip_csv(ecar_paths, file.path(output_dir, "ecar_paths.csv.gz"))
failures <- estimates[!estimates$success,
  c("support", "scenario", "replication", "dataset_id", "method", "variant", "error_message")]
utils::write.csv(
  failures, file.path(output_dir, "simulation_failures.csv"), row.names = FALSE
)

groups <- split(estimates, interaction(estimates$support, estimates$scenario,
                                       estimates$method, estimates$variant,
                                       estimates$target, drop = TRUE))
summary_rows <- lapply(groups, function(x) {
  ok <- x$success
  errors <- x$estimate[ok] - x$oracle[ok]
  data.frame(
    support = x$support[1], scenario = x$scenario[1], method = x$method[1],
    variant = x$variant[1], target = x$target[1], n_attempted = nrow(x),
    n_success = sum(ok), mean_oracle = if (any(ok)) mean(x$oracle[ok]) else NA_real_,
    bias = if (any(ok)) mean(errors) else NA_real_,
    sd = if (sum(ok) > 1L) stats::sd(errors) else NA_real_,
    success_fraction = mean(ok), stringsAsFactors = FALSE
  )
})
simulation_summary <- do.call(rbind, summary_rows)
rownames(simulation_summary) <- NULL
utils::write.csv(simulation_summary, file.path(output_dir, "simulation_summary.csv"), row.names = FALSE)

cell <- function(x) {
  if (!is.finite(x$bias) || !is.finite(x$sd)) return(NA_character_)
  value <- sprintf("%.3f (%.3f)%s", x$bias, x$sd,
                   if (x$success_fraction < 0.95) "*" else "")
  gsub("-0.000", "0.000", value, fixed = TRUE)
}
keys <- unique(simulation_summary[, c("support", "method", "variant", "target")])
table_out <- keys
for (scenario in scenarios) {
  table_out[[scenario]] <- vapply(seq_len(nrow(keys)), function(i) {
    z <- simulation_summary[
      simulation_summary$support == keys$support[i] &
        simulation_summary$method == keys$method[i] &
        simulation_summary$variant == keys$variant[i] &
        simulation_summary$target == keys$target[i] &
        simulation_summary$scenario == scenario, , drop = FALSE]
    if (!nrow(z)) NA_character_ else cell(z[1, ])
  }, character(1))
}
utils::write.csv(table_out, file.path(output_dir, "simulation_bias_sd_table.csv"), row.names = FALSE)

# Reproduce every summary and formatted table cell from the estimate/oracle errors.
verify_simulation_summaries <- function(estimates, summary_data, formatted_data) {
  for (i in seq_len(nrow(summary_data))) {
    key <- summary_data[i, ]
    z <- estimates[
      estimates$support == key$support & estimates$scenario == key$scenario &
        estimates$method == key$method & estimates$variant == key$variant &
        estimates$target == key$target, , drop = FALSE]
    ok <- z$success
    error <- z$estimate[ok] - z$oracle[ok]
    expected_bias <- if (length(error)) mean(error) else NA_real_
    expected_sd <- if (length(error) > 1L) stats::sd(error) else NA_real_
    stopifnot(
      nrow(z) == key$n_attempted,
      sum(ok) == key$n_success,
      isTRUE(all.equal(key$bias, expected_bias, tolerance = 1e-12)),
      isTRUE(all.equal(key$sd, expected_sd, tolerance = 1e-12))
    )
  }
  for (i in seq_len(nrow(formatted_data))) for (scenario in scenarios) {
    z <- summary_data[
      summary_data$support == formatted_data$support[i] &
        summary_data$method == formatted_data$method[i] &
        summary_data$variant == formatted_data$variant[i] &
        summary_data$target == formatted_data$target[i] &
        summary_data$scenario == scenario, , drop = FALSE]
    expected <- if (nrow(z)) cell(z[1, ]) else NA_character_
    observed <- formatted_data[[scenario]][i]
    stopifnot(isTRUE(all.equal(observed, expected, check.attributes = FALSE)))
  }
  invisible(TRUE)
}

disk_summary <- utils::read.csv(
  file.path(output_dir, "simulation_summary.csv"), stringsAsFactors = FALSE
)
disk_table <- utils::read.csv(
  file.path(output_dir, "simulation_bias_sd_table.csv"), stringsAsFactors = FALSE,
  check.names = FALSE
)
verify_simulation_summaries(estimates, simulation_summary, table_out)
verify_simulation_summaries(estimates, disk_summary, disk_table)

summarise_chain_parameter <- function(samples, variable) {
  n_iterations <- unique(vapply(samples, length, integer(1)))
  if (length(n_iterations) != 1L) stop("MCMC chains have unequal lengths.")
  values <- array(
    unlist(samples, use.names = FALSE),
    dim = c(n_iterations, length(samples), 1L),
    dimnames = list(iteration = NULL, chain = NULL, variable = variable)
  )
  posterior::summarise_draws(
    posterior::as_draws_array(values),
    mean = mean, sd = sd, mcse_mean = posterior::mcse_mean,
    rhat = posterior::rhat, ess_bulk = posterior::ess_bulk,
    ess_tail = posterior::ess_tail
  )
}

run_hh_bsf_convergence_check <- function(estimates,
                                         n_chains = 4L,
                                         n_iterations = 10000L) {
  if (!requireNamespace("posterior", quietly = TRUE)) {
    stop("Package 'posterior' is required for HH/BSF convergence checks.")
  }
  output <- list()
  position <- 1L
  for (method in c("HH", "BSF")) for (scenario in scenarios) {
    candidates <- estimates[
      estimates$support == "areal" & estimates$method == method &
        estimates$scenario == scenario, , drop = FALSE]
    pilot_mcse <- as.numeric(sub(
      ".*beta_mcse=([^,]+).*", "\\1", candidates$warning
    ))
    if (any(!is.finite(pilot_mcse))) {
      stop("Could not extract pilot beta MCSE for ", method, " / ", scenario, ".")
    }
    replication <- candidates$replication[which.max(pilot_mcse)]
    dataset <- generate_areal_dataset(
      scenario, replication, master_seed = master_seed
    )
    fits <- vector("list", n_chains)
    errors <- character()
    for (chain in seq_len(n_chains)) {
      chain_seed <- master_seed + 700000L +
        match(method, c("HH", "BSF")) * 10000L +
        match(scenario, scenarios) * 100L + chain
      fit_call <- tryCatch(
        if (method == "HH") {
          fit_model_hh(
            dataset$data, dataset$data$E, dataset$W,
            minit = n_iterations, maxit = n_iterations,
            seed = chain_seed, enforce_beta_diagnostic = FALSE
          )
        } else {
          fit_model_bsf(
            dataset$data, dataset$data$E, dataset$W,
            minit = n_iterations, maxit = n_iterations,
            seed = chain_seed, enforce_beta_diagnostic = FALSE
          )
        },
        error = identity
      )
      if (inherits(fit_call, "error")) {
        errors <- c(errors, sprintf("chain %d: %s", chain, conditionMessage(fit_call)))
      } else {
        fits[[chain]] <- fit_call$fit
      }
    }
    if (length(errors)) {
      output[[position]] <- data.frame(
        method = method, scenario = scenario, replication = replication,
        n_chains = n_chains, n_iterations = n_iterations,
        beta_mean = NA_real_, beta_posterior_sd = NA_real_, beta_mcse = NA_real_,
        beta_relative_mcse = NA_real_, beta_rhat = NA_real_,
        beta_ess_bulk = NA_real_, beta_ess_tail = NA_real_,
        tau_mean = NA_real_, tau_posterior_sd = NA_real_, tau_mcse = NA_real_,
        tau_relative_mcse = NA_real_, tau_rhat = NA_real_,
        tau_ess_bulk = NA_real_, tau_ess_tail = NA_real_,
        latent_coordinates_checked = NA_integer_, latent_warning_count = NA_integer_,
        decision = paste("fail:", paste(errors, collapse = " | ")),
        stringsAsFactors = FALSE
      )
      position <- position + 1L
      next
    }
    if (any(vapply(fits, function(fit) fit$iter, integer(1)) != n_iterations)) {
      stop("HH/BSF chain did not retain the intended production iteration count.")
    }
    initial_gamma <- do.call(rbind, lapply(fits, function(fit) fit$gamma.sample[1, ]))
    if (anyDuplicated(data.frame(initial_gamma))) {
      stop("HH/BSF chains did not receive distinct random latent initial values.")
    }
    beta_draws <- lapply(fits, function(fit) {
      fit$beta.sample[, match("X", names(stats::coef(fit)))]
    })
    tau_draws <- lapply(fits, function(fit) fit$tau.s.sample)
    beta_summary <- summarise_chain_parameter(beta_draws, "beta")
    tau_summary <- summarise_chain_parameter(tau_draws, "tau")
    latent_draws <- lapply(seq_len(ncol(fits[[1]]$gamma.sample)), function(j) {
      summarise_chain_parameter(
        lapply(fits, function(fit) fit$gamma.sample[, j]), paste0("gamma_", j)
      )
    })
    latent_summary <- do.call(rbind, latent_draws)
    latent_relative_mcse <- latent_summary$mcse_mean / latent_summary$sd
    latent_warning <- !is.finite(latent_summary$rhat) |
      latent_summary$rhat > 1.01 |
      !is.finite(latent_summary$ess_bulk) | latent_summary$ess_bulk < 400 |
      !is.finite(latent_summary$ess_tail) | latent_summary$ess_tail < 400 |
      !is.finite(latent_relative_mcse) | latent_relative_mcse > 0.05
    beta_relative_mcse <- beta_summary$mcse_mean / beta_summary$sd
    tau_relative_mcse <- tau_summary$mcse_mean / tau_summary$sd
    failures <- c(
      if (!is.finite(beta_summary$rhat) || beta_summary$rhat > 1.01) "beta_rhat",
      if (!is.finite(beta_summary$ess_bulk) || beta_summary$ess_bulk < 400) "beta_ess_bulk",
      if (!is.finite(beta_summary$ess_tail) || beta_summary$ess_tail < 400) "beta_ess_tail",
      if (!is.finite(beta_relative_mcse) || beta_relative_mcse > 0.05) "beta_relative_mcse",
      if (!is.finite(tau_summary$rhat) || tau_summary$rhat > 1.01) "tau_rhat",
      if (!is.finite(tau_summary$ess_bulk) || tau_summary$ess_bulk < 400) "tau_ess_bulk"
    )
    decision <- if (!length(failures)) "pass" else
      paste0("fail: ", paste(failures, collapse = ","))
    output[[position]] <- data.frame(
      method = method, scenario = scenario, replication = replication,
      n_chains = n_chains, n_iterations = n_iterations,
      beta_mean = beta_summary$mean,
      beta_posterior_sd = beta_summary$sd,
      beta_mcse = beta_summary$mcse_mean,
      beta_relative_mcse = beta_relative_mcse,
      beta_rhat = beta_summary$rhat,
      beta_ess_bulk = beta_summary$ess_bulk,
      beta_ess_tail = beta_summary$ess_tail,
      tau_mean = tau_summary$mean,
      tau_posterior_sd = tau_summary$sd,
      tau_mcse = tau_summary$mcse_mean,
      tau_relative_mcse = tau_relative_mcse,
      tau_rhat = tau_summary$rhat,
      tau_ess_bulk = tau_summary$ess_bulk,
      tau_ess_tail = tau_summary$ess_tail,
      latent_coordinates_checked = nrow(latent_summary),
      latent_warning_count = sum(latent_warning),
      decision = decision,
      stringsAsFactors = FALSE
    )
    position <- position + 1L
  }
  do.call(rbind, output)
}

# Required pilot/final integrity checks.
expected_methods <- list(
  point = c("NS", "SP", "SPDE", "SpatialPlus", "RSR_GAM", "GSEM", "DSR"),
  areal = c("NS", "BYM", "SpatialPlus", "MEF", "SPOCK",
            "eCAR_low", "eCAR_mid", "eCAR_high", "HH", "BSF")
)
for (support in names(expected_methods)) for (scenario in scenarios) {
  z <- estimates[estimates$support == support & estimates$scenario == scenario, ]
  stopifnot(length(unique(z$dataset_id)) == n_rep)
  counts <- table(z$dataset_id)
  stopifnot(all(counts == length(expected_methods[[support]])))
  stopifnot(setequal(unique(z$method), expected_methods[[support]]))
}
stopifnot(all(is.finite(estimates$estimate[estimates$success])))
stopifnot(all(is.finite(estimates$oracle[estimates$success])))
stopifnot(all(nzchar(estimates$error_message[!estimates$success])))
stopifnot(all(estimates$k[estimates$method == "SpatialPlus"] == 100L))
stopifnot(all(estimates$smoothing_method[estimates$method == "SpatialPlus"] == "REML"))
stopifnot(all(estimates$method %in% c("SpatialPlus", "DSR") |
                is.na(estimates$residual_exposure_fraction)))
for (scenario in scenarios) for (replication in seq_len(n_rep)) {
  z <- estimates[estimates$support == "areal" & estimates$scenario == scenario &
                   estimates$replication == replication & grepl("^eCAR_", estimates$method), ]
  stopifnot(nrow(z) == 3L)
  if (all(z$success)) {
    stopifnot(all(abs(z$normalized_frequency - c(0.10, 0.50, 0.90)) <=
                    1 / (nrow(ecar_paths[ecar_paths$dataset_id == z$dataset_id[1], ]) - 1)))
  }
}
for (scenario in "orthogonal_residual") for (replication in seq_len(n_rep)) {
  stopifnot(generate_point_dataset(scenario, replication)$orthogonality_error < 1e-8)
  stopifnot(generate_areal_dataset(scenario, replication)$orthogonality_error < 1e-8)
}

if (run_type == "final") {
  result_key <- paste(
    estimates$support, estimates$scenario, estimates$replication,
    estimates$method, estimates$variant, sep = "::"
  )
  stopifnot(
    n_rep == 500L,
    nrow(estimates) == 42500L,
    !anyDuplicated(result_key),
    nrow(simulation_summary) == 85L,
    all(simulation_summary$n_attempted == 500L),
    sum(estimates$method == "HH") == 2500L,
    sum(estimates$method == "BSF") == 2500L
  )
  for (support in names(expected_methods)) for (scenario in scenarios) {
    z <- estimates[
      estimates$support == support & estimates$scenario == scenario,
      , drop = FALSE
    ]
    reference_ids <- sort(unique(z$dataset_id))
    stopifnot(length(reference_ids) == 500L)
    for (method in expected_methods[[support]]) {
      stopifnot(identical(
        sort(z$dataset_id[z$method == method]), reference_ids
      ))
    }
  }

  ecar_rows <- estimates[
    estimates$support == "areal" & grepl("^eCAR_", estimates$method) &
      estimates$success,
    , drop = FALSE
  ]
  ecar_path_key <- paste(ecar_paths$dataset_id, ecar_paths$spectral_index, sep = "::")
  ecar_selected_key <- paste(ecar_rows$dataset_id, ecar_rows$spectral_index, sep = "::")
  matched_path <- match(ecar_selected_key, ecar_path_key)
  stopifnot(
    !anyNA(matched_path),
    isTRUE(all.equal(
      ecar_rows$estimate, ecar_paths$estimate[matched_path], tolerance = 0
    )),
    isTRUE(all.equal(
      ecar_rows$oracle, ecar_paths$oracle[matched_path], tolerance = 0
    ))
  )
  successful_path_counts <- table(
    ecar_paths$dataset_id[ecar_paths$success]
  )
  if (length(successful_path_counts) == 2500L &&
      all(successful_path_counts == 999L)) {
    stopifnot(nrow(ecar_paths) == 2497500L)
  }

  mef_q0 <- estimates[
    estimates$method == "MEF" & estimates$selection_status ==
      "no_eigenvectors_required",
    , drop = FALSE
  ]
  stopifnot(
    all(mef_q0$success), all(mef_q0$basis_rank == 0L),
    all(is.finite(mef_q0$base_residual_moran_p)),
    all(mef_q0$base_residual_moran_p > 0.05)
  )

  ng_rows <- estimates[estimates$method %in% c("HH", "BSF"), , drop = FALSE]
  ng_success <- ng_rows[ng_rows$success, , drop = FALSE]
  stopifnot(
    all(ng_rows$basis_rank == 10L),
    all(ng_rows$sigma_s == 0.04),
    all(ng_rows$attractive == 10L),
    all(ng_rows$repulsive == 0L),
    all(ng_rows$sigma_b == 100),
    all(ng_rows$tau_s_prior_shape == 0.5),
    all(ng_rows$tau_s_prior_scale == 2000),
    all(ng_rows$ngspatial_method[ng_rows$method == "HH"] == "RSR"),
    all(ng_rows$ngspatial_method[ng_rows$method == "BSF"] == "BSF"),
    all(ng_rows$iterations_used %in% c(100000L, 200000L) | !ng_rows$success),
    all(is.na(ng_rows$beta_rhat)), all(is.na(ng_rows$tau_rhat)),
    all(nzchar(ng_success$warning)),
    all(ng_success$beta_relative_mcse <= 0.05),
    all(ng_success$beta_ess_bulk >= 400),
    all(ng_success$beta_ess_tail >= 400),
    all(ng_success$tau_relative_mcse <= 0.05),
    all(ng_success$tau_ess_bulk >= 400)
  )
  set.seed(master_seed + 990000L)
  reordered <- order_estimate_rows(estimates[sample.int(nrow(estimates)), ])
  stopifnot(identical(estimates, reordered))

  low_success <- simulation_summary[simulation_summary$success_fraction < 0.95, ]
  table_note <- if (!nrow(low_success)) {
    "Table note: no method-scenario cell had fewer than 95% successful fits."
  } else {
    paste0(
      "Table note: * denotes fewer than 95% successful fits: ",
      paste(sprintf(
        "%s/%s/%s %d/%d",
        low_success$support, low_success$scenario, low_success$method,
        low_success$n_success, low_success$n_attempted
      ), collapse = "; "), "."
    )
  }
  log_message("Final validation PASS: 42500 rows, 85 cells, 500 attempts per cell.")
  log_message("%s", table_note)
  if (nrow(failures)) {
    failure_categories <- sort(table(failures$error_message), decreasing = TRUE)
    for (i in seq_along(failure_categories)) {
      log_message(
        "Failure category (%d): %s",
        unname(failure_categories[i]), names(failure_categories)[i]
      )
    }
  } else {
    log_message("Failure categories: none.")
  }
}

if (run_type == "pilot" && n_rep == 10L) {
  message(paste(
    "HH/BSF convergence is calibrated separately by",
    "analysis/01_tune_hh_bsf.R; the validated audit was not overwritten."
  ))
}

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))

message(sprintf("%s simulation run complete: %d rows, %d successful, %d failed.",
                run_type, nrow(estimates), sum(estimates$success), sum(!estimates$success)))
if (run_type == "final") {
  log_message(
    "%s simulation run complete: %d rows, %d successful, %d failed; batch wall time %.2f hours.",
    run_type, nrow(estimates), sum(estimates$success), sum(!estimates$success),
    sum(manifest$timing$batch_elapsed_seconds) / 3600
  )
}
