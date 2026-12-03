# Executable method registry for the Route A revision.
#
# Each row is one implementation route. Display labels may repeat when the
# point-referenced and areal implementations are scientifically similar but
# call different functions. Eligibility is resolved against the locked
# dataset contract; an unsupported combination is always returned as N/A with
# a reason and is never replaced by another method.

.spconf_registry_row <- function(id,
                                  label,
                                  method_class,
                                  support,
                                  family,
                                  target,
                                  fit_route,
                                  tuning,
                                  uncertainty,
                                  package,
                                  package_function,
                                  fit_function,
                                  implemented = TRUE,
                                  exclusion_key = NA_character_) {
  data.frame(
    id = id,
    label = label,
    method_class = method_class,
    support = support,
    family = family,
    target = target,
    fit_route = fit_route,
    tuning = tuning,
    uncertainty = uncertainty,
    package = package,
    package_function = package_function,
    fit_function = fit_function,
    implemented = implemented,
    exclusion_key = exclusion_key,
    stringsAsFactors = FALSE
  )
}

spconf_model_registry <- function() {
  rows <- list(
    .spconf_registry_row(
      "ns_point", "NS", "nonspatial",
      "point_referenced|point_referenced_aggregated", "gaussian|binomial",
      "nonspatial_projection", "native_r",
      "GLM family/link and binomial trial weights",
      "frequentist profile or Wald confidence interval",
      "stats", "glm", "fit_model_ns_glm"
    ),
    .spconf_registry_row(
      "sp_gam", "SP", "spatial",
      "point_referenced|point_referenced_aggregated", "gaussian|binomial",
      "beta", "maintained_package",
      "thin-plate basis dimension k_sp and smoothing method",
      "mgcv approximate frequentist confidence interval",
      "mgcv", "gam", "fit_model_spatial_gam"
    ),
    .spconf_registry_row(
      "spatial_plus_point", "Spatial+", "residualized",
      "point_referenced|point_referenced_aggregated", "gaussian|binomial",
      "beta", "maintained_package_wrapper",
      "first-stage basis grid, selection criterion, and smoothing method",
      "frequentist interval; first-stage uncertainty requires separate propagation",
      "mgcv", "gam", "fit_model_spatial_plus"
    ),
    .spconf_registry_row(
      "spde", "SPDE", "spatial",
      "point_referenced|point_referenced_aggregated", "gaussian|binomial",
      "beta", "inla",
      "mesh, PC range/scale priors, and binomial trials",
      "INLA equal-tail marginal credible interval",
      "INLA", "inla", "fit_model_spde"
    ),
    .spconf_registry_row(
      "gsem", "gSEM", "residualized",
      "point_referenced|point_referenced_aggregated", "gaussian",
      "beta_pl", "native_r_package_nuisance",
      "spatial nuisance basis and smoothing method",
      "frequentist linear-model confidence interval; no cross-fit correction",
      "mgcv|stats", "gam|lm", "fit_model_gsem",
      exclusion_key = "gsem"
    ),
    .spconf_registry_row(
      "rsr_gam", "RSR (GAM)", "restricted",
      "point_referenced|point_referenced_aggregated", "gaussian|binomial",
      "delta", "maintained_package_wrapper",
      "restricted thin-plate basis dimension, thin-QR projection, and smoothing method",
      "mgcv approximate frequentist confidence interval",
      "mgcv", "gam", "fit_rsr_gam"
    ),
    .spconf_registry_row(
      "rsr_stan", "RSR (Stan)", "restricted",
      "point_referenced|point_referenced_aggregated", "gaussian|binomial",
      "delta", "stan",
      "prospective dense-GP size ceiling, Matérn GP priors, four chains in bounded waves, warm-up, sampling, and HMC controls",
      "Stan posterior equal-tail credible interval with HMC diagnostics",
      "cmdstanr|posterior", "cmdstan_model|summarise_draws", "fit_model_rsr"
    ),
    .spconf_registry_row(
      "dsr", "DSR", "dsr",
      "point_referenced|point_referenced_aggregated", "gaussian", "beta_pl",
      "reference_package_wrapper",
      "spatial folds, nuisance learners, split seed, and robust variance",
      "cross-fitted orthogonal-score robust confidence interval",
      "GpGp|stats", "fit_model|predictions", "fit_model_dsr",
      exclusion_key = "dsr"
    ),
    .spconf_registry_row(
      "ns_areal", "NS", "nonspatial", "areal", "poisson",
      "nonspatial_projection", "native_r", "Poisson log link and log(E) offset",
      "frequentist profile confidence interval",
      "stats", "glm", "fit_model_ns_poisson"
    ),
    .spconf_registry_row(
      "bym", "BYM", "spatial", "areal", "poisson", "beta", "inla",
      "graph, latent-model scaling/constraints, hyperpriors, and offset",
      "INLA equal-tail marginal credible interval",
      "INLA", "inla", "fit_model_bym"
    ),
    .spconf_registry_row(
      "hh", "HH", "restricted", "areal", "poisson", "delta",
      "maintained_package",
      "prespecified attractive-eigenvector grid, graph rank, MCMC controls, and hyperparameters",
      "posterior HPD credible interval with MCMC diagnostics",
      "ngspatial", "sparse.sglmm", "fit_model_hh"
    ),
    .spconf_registry_row(
      "bsf", "BSF", "restricted", "areal", "poisson", "delta",
      "maintained_package",
      "prespecified attractive-eigenvector grid, graph rank, MCMC controls, and hyperparameters",
      "posterior HPD credible interval with MCMC diagnostics",
      "ngspatial", "sparse.sglmm", "fit_model_bsf"
    ),
    .spconf_registry_row(
      "spock", "SPOCK", "projected_graph", "areal", "poisson", "delta",
      "package_graph_then_inla",
      "exposure design, rebuilt projected graph, Besag constraints, and priors",
      "INLA equal-tail marginal credible interval",
      "RASCO|spdep|INLA", "spock|nb2INLA|inla", "fit_model_spock"
    ),
    .spconf_registry_row(
      "spatial_plus_areal", "Spatial+", "residualized", "areal", "poisson",
      "beta", "maintained_package_wrapper",
      "exposure smooth, outcome smooth, basis dimensions, and log(E) offset",
      "conditional mgcv interval plus fixed-location model-based parametric bootstrap sensitivity",
      "mgcv", "gam", "fit_model_spatial_plus_poisson"
    ),
    .spconf_registry_row(
      "moran_ef", "Moran EF", "restricted", "areal", "poisson",
      "delta", "maintained_package_wrapper",
      "Poisson selection family, offset, alpha, and selected eigenvectors",
      "frequentist profile confidence interval conditional on basis selection",
      "spdep|stats", "ME|glm", "fit_model_me"
    ),
    .spconf_registry_row(
      "spectral_ecar", "Spectral eCAR", "scale_indexed", "areal", "poisson",
      "beta_omega", "maintained_package",
      "complete omega grid, graph, prior, and INLA thread policy",
      "posterior equal-tail credible band over the complete omega path",
      "eCAR", "semipar.eCAR.Leroux", "fit_model_spectral"
    ),
    .spconf_registry_row(
      "dapsm", "DAPSm", "matching",
      "point_referenced|point_referenced_aggregated|areal",
      "gaussian|binomial|poisson",
      "tau", "excluded_not_implemented",
      "binary treatment, propensity-score model, distance weight, and caliper",
      "not available",
      NA_character_, NA_character_, NA_character_, implemented = FALSE,
      exclusion_key = "dapsm"
    )
  )

  registry <- do.call(rbind, rows)
  rownames(registry) <- NULL
  registry
}

.spconf_registry_values <- function(value) {
  strsplit(value, "|", fixed = TRUE)[[1L]]
}

validate_spconf_model_registry <- function(registry = spconf_model_registry()) {
  required <- c(
    "id", "label", "method_class", "support", "family", "target",
    "fit_route", "tuning", "uncertainty", "package", "package_function",
    "fit_function", "implemented", "exclusion_key"
  )
  allowed_targets <- c(
    "beta", "delta", "nonspatial_projection", "beta_omega", "beta_pl", "tau"
  )

  stopifnot(
    is.data.frame(registry),
    identical(names(registry), required),
    !anyNA(registry$id),
    !anyDuplicated(registry$id),
    all(nzchar(registry$id)),
    all(nzchar(registry$label)),
    all(nzchar(registry$method_class)),
    all(nzchar(registry$support)),
    all(nzchar(registry$family)),
    all(registry$target %in% allowed_targets),
    all(nzchar(registry$fit_route)),
    all(nzchar(registry$tuning)),
    all(nzchar(registry$uncertainty)),
    is.logical(registry$implemented),
    all(!is.na(registry$fit_function[registry$implemented])),
    all(nzchar(registry$fit_function[registry$implemented])),
    all(!is.na(registry$package[registry$implemented])),
    all(nzchar(registry$package[registry$implemented])),
    registry$implemented[registry$id == "dsr"],
    !registry$implemented[registry$id == "dapsm"],
    identical(registry$target[registry$id == "spectral_ecar"], "beta_omega"),
    identical(registry$family[registry$id == "gsem"], "gaussian")
  )

  invisible(TRUE)
}

resolve_spconf_method <- function(dataset_id,
                                   method_id,
                                   contract = spconf_scientific_contract(),
                                   registry = spconf_model_registry()) {
  validate_spconf_model_registry(registry)

  if (!is.character(dataset_id) || length(dataset_id) != 1L ||
      is.na(dataset_id) || !(dataset_id %in% names(contract$datasets))) {
    stop(sprintf("Unknown scientific-contract dataset '%s'.", dataset_id),
         call. = FALSE)
  }
  if (!is.character(method_id) || length(method_id) != 1L ||
      is.na(method_id) || !(method_id %in% registry$id)) {
    stop(sprintf("Unknown registered method '%s'.", method_id), call. = FALSE)
  }

  dataset <- contract$datasets[[dataset_id]]
  method <- registry[match(method_id, registry$id), , drop = FALSE]
  supported_support <- dataset$support %in%
    .spconf_registry_values(method$support)
  supported_family <- dataset$family %in%
    .spconf_registry_values(method$family)

  reason <- NA_character_
  exclusion_key <- method$exclusion_key
  if (!is.na(exclusion_key)) {
    contract_reason <- dataset$ineligible[[exclusion_key]]
    if (!is.null(contract_reason) && !is.na(contract_reason) &&
        nzchar(contract_reason)) {
      reason <- paste0("N/A: ", contract_reason)
    }
  }

  if (is.na(reason) && !supported_support) {
    reason <- sprintf(
      "N/A: %s uses %s support; %s supports %s.",
      dataset$label, dataset$support, method$label,
      paste(.spconf_registry_values(method$support), collapse = ", ")
    )
  } else if (is.na(reason) && !supported_family) {
    reason <- sprintf(
      "N/A: %s uses the %s family; %s supports %s.",
      dataset$label, dataset$family, method$label,
      paste(.spconf_registry_values(method$family), collapse = ", ")
    )
  }

  scientifically_eligible <- is.na(reason)
  available <- scientifically_eligible && isTRUE(method$implemented)
  availability_reason <- NA_character_
  if (scientifically_eligible && !isTRUE(method$implemented)) {
    availability_reason <- sprintf(
      "Eligible for %s, but the registered %s implementation is not yet available.",
      dataset$label, method$label
    )
  }

  cbind(
    data.frame(
      dataset_id = dataset$id,
      dataset_label = dataset$label,
      dataset_support = dataset$support,
      dataset_family = dataset$family,
      scientifically_eligible = scientifically_eligible,
      eligibility = if (scientifically_eligible) "eligible" else "N/A",
      ineligibility_reason = reason,
      available = available,
      availability_reason = availability_reason,
      stringsAsFactors = FALSE
    ),
    method
  )
}

resolve_spconf_registry <- function(
    contract = spconf_scientific_contract(),
    registry = spconf_model_registry()) {
  combinations <- expand.grid(
    dataset_id = names(contract$datasets),
    method_id = registry$id,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  resolved <- lapply(seq_len(nrow(combinations)), function(i) {
    resolve_spconf_method(
      combinations$dataset_id[[i]], combinations$method_id[[i]],
      contract = contract, registry = registry
    )
  })
  result <- do.call(rbind, resolved)
  rownames(result) <- NULL
  result
}

spconf_resolve_fit_function <- function(resolution, envir = parent.frame()) {
  if (!is.data.frame(resolution) || nrow(resolution) != 1L ||
      !all(c("scientifically_eligible", "ineligibility_reason", "available",
             "availability_reason", "fit_function") %in% names(resolution))) {
    stop("'resolution' must be one row returned by resolve_spconf_method().",
         call. = FALSE)
  }
  if (!isTRUE(resolution$scientifically_eligible)) {
    stop(resolution$ineligibility_reason, call. = FALSE)
  }
  if (!isTRUE(resolution$available)) {
    stop(resolution$availability_reason, call. = FALSE)
  }
  function_name <- resolution$fit_function
  if (is.na(function_name) || !nzchar(function_name) ||
      !exists(function_name, envir = envir, mode = "function", inherits = TRUE)) {
    stop(sprintf(
      "Eligible method '%s' requires function '%s', which has not been loaded.",
      resolution$id, function_name
    ), call. = FALSE)
  }
  get(function_name, envir = envir, mode = "function", inherits = TRUE)
}

# Backward-compatible labels for scripts that only need an inventory. New
# fitting code should use resolve_spconf_method() before dispatch.
continuous_model_registry <- spconf_model_registry()$label[
  grepl("point_referenced", spconf_model_registry()$support, fixed = TRUE) &
    spconf_model_registry()$implemented
]
discrete_model_registry <- spconf_model_registry()$label[
  spconf_model_registry()$support == "areal" &
    spconf_model_registry()$family == "poisson"
]
