# Scientific contract for the Route A revision.
#
# This file is deliberately base R so every analysis can load the same target
# definitions before optional spatial-model packages are attached.

spconf_scientific_contract <- function() {
  estimands <- data.frame(
    id = c("beta", "delta", "nonspatial_projection", "beta_omega", "beta_pl", "tau"),
    label = c(
      "linearly dependent spatial-model coefficient",
      "orthogonalized/reparameterized coefficient",
      "nonspatial projection coefficient",
      "scale-indexed coefficient",
      "beta_PL",
      "causal effect"
    ),
    definition = c(
      "Coefficient multiplying the exposure in an analysis model with an unrestricted spatial term.",
      "Coefficient after decomposing the spatial effect into components parallel and orthogonal to the exposure design.",
      "Least-squares or pseudo-true projection target under the stated nonspatial analysis.",
      "Coefficient indexed by an adjustment or spatial-frequency scale omega; the full path is one scale-indexed analysis.",
      "Exposure coefficient beta_PL in a partially linear model after adjusting for measured covariates and spatial nuisance functions.",
      "Named potential-outcome or intervention contrast under explicit identification assumptions."
    ),
    causal = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
    stringsAsFactors = FALSE
  )

  layers <- data.frame(
    id = c("data_generating_mechanism", "analysis_model", "estimand"),
    definition = c(
      "Joint or conditional process generating outcome, exposure, measured covariates, latent variables, and locations.",
      "Likelihood, spatial structure, basis or graph, penalty, prior, tuning, and algorithm fitted to observed data.",
      "Population or finite-sample quantity represented by a reported numerical summary."
    ),
    stringsAsFactors = FALSE
  )

  exposure <- function(id, label, source_variable, original_unit) {
    data.frame(
      id = id,
      label = label,
      source_variable = source_variable,
      original_unit = original_unit,
      primary_effect_unit = "one sample standard deviation",
      stringsAsFactors = FALSE
    )
  }

  ineligible <- function(dsr_reason, gsem_reason, dapsm_reason) {
    c(
      dsr = dsr_reason,
      gsem = gsem_reason,
      dapsm = dapsm_reason
    )
  }

  datasets <- list(
    scotland = list(
      id = "scotland",
      label = "Scotland lip cancer",
      support = "areal",
      observational_unit = "county",
      outcome = "observed lip-cancer count",
      outcome_variable = "Y",
      family = "poisson",
      denominator = "expected count E used as a log offset",
      exposures = exposure(
        "aff", "employment in agriculture, fishing, and forestry", "X",
        "percentage of the population"
      ),
      scientific_goal = "associational",
      primary_summary = "county-level log-rate association per one exposure SD",
      comparison_estimands = c("beta", "delta", "nonspatial_projection", "beta_omega"),
      eligibility_principle = "Use areal count methods with the current county graph and Poisson offset; compare estimates only within declared estimands.",
      required_method_classes = c("nonspatial", "spatial", "restricted", "residualized", "scale_indexed"),
      ineligible = ineligible(
        "Current DSR implementation is point-referenced Gaussian.",
        "Current gSEM implementation is Gaussian.",
        "DAPSm requires a binary treatment and a treatment-effect estimand."
      )
    ),
    slovenia = list(
      id = "slovenia",
      label = "Slovenia stomach cancer",
      support = "areal",
      observational_unit = "municipality",
      outcome = "observed stomach-cancer count",
      outcome_variable = "Y",
      family = "poisson",
      denominator = "expected count E used as a log offset",
      exposures = exposure(
        "socioeconomic_status", "socio-economic status", "X",
        "source score"
      ),
      scientific_goal = "associational",
      primary_summary = "municipality-level log-rate association per one exposure SD",
      comparison_estimands = c("beta", "delta", "nonspatial_projection", "beta_omega"),
      eligibility_principle = "Use areal count methods with the current municipality graph and Poisson offset; report residual-exposure and scale sensitivity.",
      required_method_classes = c("nonspatial", "spatial", "restricted", "residualized", "scale_indexed"),
      ineligible = ineligible(
        "Current DSR implementation is point-referenced Gaussian.",
        "Current gSEM implementation is Gaussian.",
        "DAPSm requires a binary treatment and a treatment-effect estimand."
      )
    ),
    pennsylvania = list(
      id = "pennsylvania",
      label = "Pennsylvania lung cancer",
      support = "areal",
      observational_unit = "county",
      outcome = "observed lung-cancer count",
      outcome_variable = "Y",
      family = "poisson",
      denominator = "expected count E used as a log offset",
      exposures = exposure(
        "smoking_prevalence", "smoking prevalence", "X",
        "county-level prevalence"
      ),
      scientific_goal = "associational",
      primary_summary = "county-level log-rate association per one exposure SD",
      comparison_estimands = c("beta", "delta", "nonspatial_projection", "beta_omega"),
      eligibility_principle = "Use areal count methods and rebuild every transformed graph from the Pennsylvania data; interpret graph and target sensitivity jointly.",
      required_method_classes = c("nonspatial", "spatial", "restricted", "projected_graph", "residualized", "scale_indexed"),
      ineligible = ineligible(
        "Current DSR implementation is point-referenced Gaussian.",
        "Current gSEM implementation is Gaussian.",
        "DAPSm requires a binary treatment and a treatment-effect estimand."
      )
    ),
    dowry = list(
      id = "dowry",
      label = "Dowry deaths in Uttar Pradesh",
      support = "areal",
      observational_unit = "district",
      outcome = "observed dowry-death count",
      outcome_variable = "Y",
      family = "poisson",
      denominator = "expected count E used as a log offset",
      exposures = exposure(
        "sex_ratio", "sex ratio", "X1 (prepared as X)",
        "females per 1,000 males; standardized in the source data"
      ),
      scientific_goal = "associational",
      primary_summary = "district-level log-rate association per one exposure SD",
      comparison_estimands = c("beta", "delta", "nonspatial_projection", "beta_omega"),
      eligibility_principle = "Use areal count methods with the district graph and Poisson offset; preserve the source standardization and name every target.",
      required_method_classes = c("nonspatial", "spatial", "restricted", "projected_graph", "residualized", "scale_indexed"),
      ineligible = ineligible(
        "Current DSR implementation is point-referenced Gaussian.",
        "Current gSEM implementation is Gaussian.",
        "DAPSm requires a binary treatment and a treatment-effect estimand."
      )
    ),
    forestry = list(
      id = "forestry",
      label = "Forestry defoliation",
      support = "point_referenced",
      observational_unit = "tree location",
      outcome = "defoliation ratio",
      outcome_variable = "ratio",
      family = "gaussian",
      denominator = NA_character_,
      exposures = rbind(
        exposure("tree_age", "tree age", "age", "years"),
        exposure("may_minimum_temperature", "May minimum temperature", "tmin_may_yl0", "degrees Celsius")
      ),
      scientific_goal = "associational",
      primary_summary = "adjusted mean association per one exposure SD; DSR reports the partially linear residual/local association",
      comparison_estimands = c("beta", "delta", "nonspatial_projection", "beta_pl"),
      eligibility_principle = "Use point-referenced Gaussian methods; DSR must use out-of-fold spatial nuisance fits, robust variance, and prespecified spatial folds.",
      required_method_classes = c("nonspatial", "spatial", "restricted", "residualized", "dsr"),
      ineligible = ineligible(
        NA_character_,
        NA_character_,
        "DAPSm requires a binary treatment and a treatment-effect estimand; both focal exposures are continuous."
      )
    ),
    gambia = list(
      id = "gambia",
      label = "Malaria in The Gambia",
      support = "point_referenced_aggregated",
      observational_unit = "village location",
      outcome = "malaria-positive count",
      outcome_variable = "positive",
      family = "binomial",
      denominator = "village total used as the number of binomial trials",
      exposures = rbind(
        exposure("mosquito_net_use", "mosquito-net use", "netuse", "village mean"),
        exposure("vegetation_greenness", "vegetation greenness", "green", "village mean")
      ),
      scientific_goal = "associational",
      primary_summary = "village-level log-odds association per one exposure SD",
      comparison_estimands = c("beta", "delta", "nonspatial_projection"),
      eligibility_principle = "Use methods supporting aggregated point-referenced binomial data and trial counts; do not interpret village associations as individual or causal effects.",
      required_method_classes = c("nonspatial", "spatial", "restricted", "residualized"),
      ineligible = ineligible(
        "Current DSR implementation is Gaussian.",
        "Current gSEM implementation is Gaussian.",
        "DAPSm requires a binary treatment and a treatment-effect estimand; both focal exposures are continuous."
      )
    )
  )

  list(
    schema_version = "1.0.0",
    revision_route = "A",
    layers = layers,
    estimands = estimands,
    identities = c(
      delta = "delta = beta + (D'D)^(-1) D' B nu for the full fixed-effect design D = [1, X, C]",
      delta_equals_beta = "delta = beta only under the additional restriction D' B nu = 0 for the full fixed-effect design D = [1, X, C]",
      beta_pl_not_tau = "beta_PL is not tau absent separate causal identification assumptions"
    ),
    empirical_interpretation = paste(
      "The six real-data analyses describe target-specific associational sensitivity.",
      "They do not identify bias, coverage, or a causal effect without a separate design and assumptions."
    ),
    datasets = datasets,
    excluded_extensions = c(
      dapsm_power_plant = "Not in scope: no seventh dataset or new causal vignette without explicit approval."
    )
  )
}

validate_spconf_scientific_contract <- function(contract = spconf_scientific_contract()) {
  expected_estimands <- c("beta", "delta", "nonspatial_projection", "beta_omega", "beta_pl", "tau")
  expected_datasets <- c("scotland", "slovenia", "pennsylvania", "dowry", "forestry", "gambia")

  stopifnot(
    identical(contract$estimands$id, expected_estimands),
    identical(names(contract$datasets), expected_datasets),
    identical(unname(vapply(contract$datasets, `[[`, character(1), "id")), expected_datasets),
    all(vapply(contract$datasets, `[[`, character(1), "scientific_goal") == "associational"),
    all(vapply(contract$datasets, function(x) nrow(x$exposures) >= 1L, logical(1))),
    all(vapply(contract$datasets, function(x) all(nzchar(x$exposures$id)), logical(1))),
    all(vapply(contract$datasets, function(x) all(x$comparison_estimands %in% expected_estimands), logical(1))),
    all(vapply(contract$datasets, function(x) nzchar(x$eligibility_principle), logical(1))),
    !any(vapply(contract$datasets, function(x) "tau" %in% x$comparison_estimands, logical(1))),
    identical(contract$datasets$forestry$family, "gaussian"),
    "dsr" %in% contract$datasets$forestry$required_method_classes,
    "beta_pl" %in% contract$datasets$forestry$comparison_estimands,
    grepl("not tau", contract$identities[["beta_pl_not_tau"]], fixed = TRUE),
    is.na(contract$datasets$forestry$ineligible[["dsr"]]),
    identical(contract$datasets$gambia$family, "binomial"),
    grepl("aggregated", contract$datasets$gambia$support, fixed = TRUE),
    nzchar(contract$datasets$gambia$ineligible[["gsem"]]),
    all(vapply(contract$datasets, function(x) nzchar(x$ineligible[["dapsm"]]), logical(1))),
    identical(length(contract$excluded_extensions), 1L)
  )

  invisible(TRUE)
}
