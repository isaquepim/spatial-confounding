# Summarise and validate the completed final statistical simulations.
# Run from the repository root. This script does not fit any model.

source("R/simulation_functions.R")
source("R/paper_metrics.R")

options(digits = 17)

input_estimates <- "results/simulation/simulation_estimates.csv.gz"
input_summary <- "results/simulation/simulation_summary.csv"
input_bias_table <- "results/simulation/simulation_bias_sd_table.csv"

output_summary <- "results/simulation/simulation_reporting_summary.csv"
output_bias_table <- "results/simulation/simulation_bias_sd_final.csv"
output_oracle_table <- "results/simulation/simulation_oracle_table.csv"
output_design_table <- "results/simulation/simulation_design_table.csv"
output_inla_defaults <- "results/simulation/inla_bym_defaults.txt"
output_validation <- "results/simulation/simulation_reporting_validation.txt"

scenario_order <- c(
  "no_confounding", "matched_scales", "exposure_finer",
  "confounder_finer", "orthogonal_residual"
)
method_order <- list(
  point = c("NS", "SP", "SPDE", "SpatialPlus", "RSR_GAM", "GSEM", "DSR"),
  areal = c(
    "NS", "BYM", "SpatialPlus", "MEF", "SPOCK",
    "eCAR_low", "eCAR_mid", "eCAR_high", "HH", "BSF"
  )
)
summary_columns <- c(
  "support", "scenario", "method", "variant", "target",
  "n_attempted", "n_success", "mean_oracle", "sd_oracle",
  "bias", "sd_error", "mcse_bias", "success_fraction"
)
table_columns <- c(
  "support", "method", "variant", "target", scenario_order
)
design_columns <- c(
  "support", "scenario", "n", "beta", "a",
  "u_spatial_parameter", "v_spatial_parameter",
  "spatial_parameter_type", "outcome_family", "orthogonal_effect"
)

abort <- function(...) stop(..., call. = FALSE)

require_true <- function(condition, message) {
  if (!isTRUE(condition)) abort(message)
  invisible(TRUE)
}

require_columns <- function(data, columns, label) {
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    abort(label, " is missing columns: ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

row_key <- function(data, columns) {
  do.call(paste, c(data[columns], sep = "\u001f"))
}

same_numeric <- function(observed, expected, tolerance = 1e-12) {
  observed <- as.numeric(observed)
  expected <- as.numeric(expected)
  length(observed) == length(expected) &&
    all(is.finite(observed)) && all(is.finite(expected)) &&
    max(abs(observed - expected)) <= tolerance
}

format_bias_cell <- function(bias, sd_error) {
  sprintf("%.3f (%.3f)", bias, sd_error)
}

format_oracle_cell <- function(mean_oracle, sd_oracle) {
  sprintf("%.3f (%.3f)", mean_oracle, sd_oracle)
}

read_csv <- function(path, ...) {
  if (!file.exists(path)) abort("Required input does not exist: ", path)
  utils::read.csv(
    path, stringsAsFactors = FALSE, check.names = FALSE, ...
  )
}

write_full_precision_summary <- function(data, path) {
  output <- data
  double_columns <- c(
    "mean_oracle", "sd_oracle", "bias", "sd_error", "mcse_bias",
    "success_fraction"
  )
  for (column in double_columns) {
    output[[column]] <- sprintf("%.17g", output[[column]])
  }
  utils::write.table(
    output, path, sep = ",", row.names = FALSE, col.names = TRUE,
    quote = match(c("support", "scenario", "method", "variant", "target"),
                  names(output)),
    qmethod = "double", na = "NA"
  )
}

estimates <- local({
  estimates_connection <- gzfile(input_estimates, open = "rt")
  on.exit(close(estimates_connection))
  utils::read.csv(
    estimates_connection, stringsAsFactors = FALSE, check.names = FALSE
  )
})

existing_summary <- read_csv(input_summary)
existing_bias_table <- read_csv(input_bias_table)

required_estimate_columns <- c(
  "support", "scenario", "replication", "dataset_id", "method",
  "variant", "target", "estimate", "oracle", "success", "k",
  "basis_rank", "selection_status", "normalized_frequency",
  "smoothing_method", "iterations_used"
)
require_columns(estimates, required_estimate_columns, input_estimates)
require_columns(
  existing_summary,
  c(
    "support", "scenario", "method", "variant", "target",
    "n_attempted", "n_success", "mean_oracle", "bias", "sd",
    "success_fraction"
  ),
  input_summary
)
require_true(
  identical(names(existing_bias_table), table_columns),
  paste0(input_bias_table, " does not have the required columns.")
)

require_true(nrow(estimates) == 42500L, "Expected exactly 42,500 result rows.")
require_true(
  setequal(unique(estimates$support), names(method_order)),
  "Unexpected support in final estimates."
)
require_true(
  setequal(unique(estimates$scenario), scenario_order),
  "Unexpected scenario in final estimates."
)

result_key_columns <- c(
  "support", "scenario", "replication", "method", "variant"
)
require_true(
  !anyDuplicated(row_key(estimates, result_key_columns)),
  "Duplicate support-scenario-replication-method-variant keys detected."
)
require_true(
  all(is.finite(estimates$estimate[estimates$success])),
  "At least one successful estimate is non-finite."
)
require_true(
  all(is.finite(estimates$oracle[estimates$success])),
  "At least one successful oracle is non-finite."
)

expected_cells <- do.call(rbind, lapply(names(method_order), function(support) {
  do.call(rbind, lapply(scenario_order, function(scenario) {
    data.frame(
      support = support,
      scenario = scenario,
      method = method_order[[support]],
      stringsAsFactors = FALSE
    )
  }))
}))
observed_cells <- unique(estimates[c("support", "scenario", "method")])
require_true(
  nrow(observed_cells) == 85L &&
    setequal(
      row_key(observed_cells, names(observed_cells)),
      row_key(expected_cells, names(expected_cells))
    ),
  "The final estimates do not contain the expected 85 method-scenario cells."
)

group_columns <- c("support", "scenario", "method", "variant", "target")
group_indices <- split(
  seq_len(nrow(estimates)), row_key(estimates, group_columns), drop = TRUE
)

summary_rows <- lapply(group_indices, function(index) {
  cell <- estimates[index, , drop = FALSE]
  successful <- cell$success %in% TRUE
  error <- cell$estimate[successful] - cell$oracle[successful]
  oracle <- cell$oracle[successful]
  n_success <- sum(successful)

  require_true(nrow(cell) == 500L, "A method-scenario cell does not have 500 attempts.")
  require_true(n_success == 500L, "A method-scenario cell does not have 500 successes.")
  require_true(
    length(unique(cell$replication[successful])) == n_success,
    "Successful rows do not represent distinct replications within a cell."
  )

  data.frame(
    support = cell$support[1],
    scenario = cell$scenario[1],
    method = cell$method[1],
    variant = cell$variant[1],
    target = cell$target[1],
    n_attempted = nrow(cell),
    n_success = n_success,
    mean_oracle = mean(oracle),
    sd_oracle = stats::sd(oracle),
    bias = mean(error),
    sd_error = stats::sd(error),
    mcse_bias = stats::sd(error) / sqrt(n_success),
    success_fraction = mean(successful),
    stringsAsFactors = FALSE
  )
})
reporting_summary <- do.call(rbind, summary_rows)
rownames(reporting_summary) <- NULL

reporting_summary$support_rank <- match(
  reporting_summary$support, names(method_order)
)
reporting_summary$scenario_rank <- match(
  reporting_summary$scenario, scenario_order
)
reporting_summary$method_rank <- mapply(
  function(support, method) match(method, method_order[[support]]),
  reporting_summary$support, reporting_summary$method
)
reporting_summary <- reporting_summary[order(
  reporting_summary$support_rank,
  reporting_summary$scenario_rank,
  reporting_summary$method_rank,
  reporting_summary$variant,
  reporting_summary$target
), summary_columns, drop = FALSE]
rownames(reporting_summary) <- NULL

require_true(nrow(reporting_summary) == 85L, "Reporting summary must have 85 rows.")
require_true(
  identical(names(reporting_summary), summary_columns),
  "Reporting summary columns are not exact."
)
require_true(
  all(reporting_summary$n_attempted == 500L) &&
    all(reporting_summary$n_success == 500L),
  "Not every reporting cell has 500 attempted and successful fits."
)

new_summary_key <- row_key(reporting_summary, group_columns)
old_summary_key <- row_key(existing_summary, group_columns)
require_true(
  nrow(existing_summary) == 85L && !anyDuplicated(old_summary_key),
  "Existing simulation summary does not contain 85 unique cells."
)
old_match <- match(new_summary_key, old_summary_key)
require_true(!anyNA(old_match), "A reporting cell is missing from the existing summary.")
require_true(
  same_numeric(reporting_summary$bias, existing_summary$bias[old_match]),
  "Recomputed bias does not reproduce the existing summary to tolerance 1e-12."
)
require_true(
  same_numeric(reporting_summary$sd_error, existing_summary$sd[old_match]),
  "Recomputed SD does not reproduce the existing summary to tolerance 1e-12."
)

# Validate the supplied formatted table as an input. The prior final-run table
# normalized negative zero; the new requested table below uses sprintf exactly.
require_true(
  !anyDuplicated(row_key(existing_bias_table, table_columns[1:4])),
  "Existing bias table has duplicate row keys."
)
for (i in seq_len(nrow(existing_bias_table))) {
  for (scenario in scenario_order) {
    index <- which(
      reporting_summary$support == existing_bias_table$support[i] &
        reporting_summary$method == existing_bias_table$method[i] &
        reporting_summary$variant == existing_bias_table$variant[i] &
        reporting_summary$target == existing_bias_table$target[i] &
        reporting_summary$scenario == scenario
    )
    require_true(length(index) == 1L, "Existing bias table key is not unique.")
    expected <- gsub(
      "-0.000", "0.000",
      format_bias_cell(
        reporting_summary$bias[index], reporting_summary$sd_error[index]
      ),
      fixed = TRUE
    )
    require_true(
      identical(existing_bias_table[[scenario]][i], expected),
      "Existing formatted bias table does not reproduce the final summary."
    )
  }
}

row_keys <- do.call(rbind, lapply(names(method_order), function(support) {
  do.call(rbind, lapply(method_order[[support]], function(method) {
    candidates <- unique(reporting_summary[
      reporting_summary$support == support &
        reporting_summary$method == method,
      c("support", "method", "variant", "target"),
      drop = FALSE
    ])
    require_true(
      nrow(candidates) == 1L,
      paste("Expected one variant and target for", support, method)
    )
    candidates
  }))
}))
rownames(row_keys) <- NULL
require_true(nrow(row_keys) == 17L, "Expected 17 method rows in reporting tables.")

bias_table <- row_keys
oracle_table <- row_keys
for (scenario in scenario_order) {
  bias_table[[scenario]] <- vapply(seq_len(nrow(row_keys)), function(i) {
    index <- which(
      reporting_summary$support == row_keys$support[i] &
        reporting_summary$method == row_keys$method[i] &
        reporting_summary$variant == row_keys$variant[i] &
        reporting_summary$target == row_keys$target[i] &
        reporting_summary$scenario == scenario
    )
    require_true(length(index) == 1L, "Bias table cell is not unique.")
    format_bias_cell(
      reporting_summary$bias[index], reporting_summary$sd_error[index]
    )
  }, character(1))
  oracle_table[[scenario]] <- vapply(seq_len(nrow(row_keys)), function(i) {
    index <- which(
      reporting_summary$support == row_keys$support[i] &
        reporting_summary$method == row_keys$method[i] &
        reporting_summary$variant == row_keys$variant[i] &
        reporting_summary$target == row_keys$target[i] &
        reporting_summary$scenario == scenario
    )
    require_true(length(index) == 1L, "Oracle table cell is not unique.")
    format_oracle_cell(
      reporting_summary$mean_oracle[index], reporting_summary$sd_oracle[index]
    )
  }, character(1))
}
require_true(identical(names(bias_table), table_columns), "Bias table columns are not exact.")
require_true(identical(names(oracle_table), table_columns), "Oracle table columns are not exact.")

# Read design values from the scenario table and data-generating functions.
scenario_specification <- simulation_scenarios()
require_true(
  identical(scenario_specification$scenario, scenario_order),
  "simulation_scenarios() has an unexpected scenario order."
)
generator_default <- function(generator, argument) {
  value <- formals(generator)[[argument]]
  if (is.null(value)) abort("Generator has no default for ", argument)
  eval(value, envir = environment(generator))
}

point_beta <- generator_default(generate_point_dataset, "beta")
areal_beta <- generator_default(generate_areal_dataset, "beta")
point_probes <- lapply(scenario_order, function(scenario) {
  generate_point_dataset(scenario, replication = 1L)
})
areal_probes <- lapply(scenario_order, function(scenario) {
  generate_areal_dataset(scenario, replication = 1L)
})

design_table <- do.call(rbind, list(
  data.frame(
    support = "point",
    scenario = scenario_specification$scenario,
    n = vapply(point_probes, function(x) nrow(x$data), integer(1)),
    beta = point_beta,
    a = scenario_specification$a,
    u_spatial_parameter = scenario_specification$point_r_u,
    v_spatial_parameter = scenario_specification$point_r_v,
    spatial_parameter_type = "Matérn range",
    outcome_family = "Gaussian",
    orthogonal_effect = vapply(
      point_probes, function(x) !is.na(x$orthogonality_error), logical(1)
    ),
    stringsAsFactors = FALSE
  ),
  data.frame(
    support = "areal",
    scenario = scenario_specification$scenario,
    n = vapply(areal_probes, function(x) nrow(x$data), integer(1)),
    beta = areal_beta,
    a = scenario_specification$a,
    u_spatial_parameter = scenario_specification$areal_rho_u,
    v_spatial_parameter = scenario_specification$areal_rho_v,
    spatial_parameter_type = "CAR rho",
    outcome_family = "Poisson",
    orthogonal_effect = vapply(
      areal_probes, function(x) !is.na(x$orthogonality_error), logical(1)
    ),
    stringsAsFactors = FALSE
  )
))
rownames(design_table) <- NULL
require_true(nrow(design_table) == 10L, "Design table must have 10 rows.")
require_true(identical(names(design_table), design_columns), "Design table columns are not exact.")
require_true(all(design_table$n == 200L), "Generator-derived sample size is not 200.")
require_true(all(design_table$beta == 0.5), "Generator-derived beta is not 0.5.")
require_true(
  all(design_table$orthogonal_effect ==
        (design_table$scenario == "orthogonal_residual")),
  "Generator-derived orthogonal-effect flags are inconsistent."
)

require_true(requireNamespace("INLA", quietly = TRUE), "Package 'INLA' is required.")
inla_version_output <- capture.output(print(utils::packageVersion("INLA")))
inla_bym_output <- capture.output(dput(INLA::inla.models()$latent$bym))
inla_fixed_output <- capture.output(dput(INLA::control.fixed()))
inla_defaults_lines <- c(
  "packageVersion(\"INLA\"):",
  inla_version_output,
  "",
  "dput(INLA::inla.models()$latent$bym):",
  inla_bym_output,
  "",
  "dput(INLA::control.fixed()):",
  inla_fixed_output
)

spatial_plus <- estimates[estimates$method == "SpatialPlus", , drop = FALSE]
spatial_plus_valid <- nrow(spatial_plus) == 5000L &&
  all(spatial_plus$k == 100L) &&
  all(spatial_plus$smoothing_method == "REML")
require_true(spatial_plus_valid, "SpatialPlus did not always use k=100 and REML.")

ecar_methods <- c("eCAR_low", "eCAR_mid", "eCAR_high")
ecar_targets <- c(eCAR_low = 0.10, eCAR_mid = 0.50, eCAR_high = 0.90)
ecar_frequencies <- vapply(ecar_methods, function(method) {
  values <- unique(estimates$normalized_frequency[estimates$method == method])
  require_true(
    length(values) == 1L && is.finite(values),
    paste("Expected one finite normalized frequency for", method)
  )
  values
}, numeric(1))
require_true(
  all(abs(ecar_frequencies - ecar_targets[names(ecar_frequencies)]) <= 1 / 998),
  "Observed eCAR normalized frequencies do not match low/mid/high targets."
)

iteration_counts <- table(
  factor(estimates$method[estimates$method %in% c("HH", "BSF")],
         levels = c("HH", "BSF")),
  factor(estimates$iterations_used[estimates$method %in% c("HH", "BSF")],
         levels = c(100000L, 200000L))
)
require_true(
  sum(iteration_counts["HH", ]) == 2500L &&
    sum(iteration_counts["BSF", ]) == 2500L,
  "HH/BSF iteration counts do not total 2,500 fits per method."
)

mef_q0 <- estimates[
  estimates$method == "MEF" & estimates$basis_rank == 0L,
  , drop = FALSE
]
mef_q0_counts <- table(factor(mef_q0$scenario, levels = scenario_order))
require_true(
  nrow(mef_q0) > 0L && all(mef_q0$success) &&
    all(mef_q0$selection_status == "no_eigenvectors_required"),
  "A basis-rank-zero MEF row is not a valid no-eigenvectors-required result."
)

maximum_mcse_index <- which.max(reporting_summary$mcse_bias)
maximum_mcse <- reporting_summary[maximum_mcse_index, , drop = FALSE]

validation_lines <- c(
  "FINAL SIMULATION REPORTING VALIDATION",
  "=====================================",
  sprintf("Total result rows: %d", nrow(estimates)),
  sprintf("Total method-scenario cells: %d", nrow(reporting_summary)),
  sprintf("Successful fits: %d", sum(estimates$success)),
  sprintf(
    "Maximum mcse_bias: %.17g (support=%s, scenario=%s, method=%s)",
    maximum_mcse$mcse_bias,
    maximum_mcse$support,
    maximum_mcse$scenario,
    maximum_mcse$method
  ),
  "Bias and SD reproduction at tolerance 1e-12: PASS",
  "SpatialPlus k=100 and REML for all final fits: PASS",
  sprintf(
    "eCAR normalized frequencies: eCAR_low=%.17g; eCAR_mid=%.17g; eCAR_high=%.17g",
    ecar_frequencies["eCAR_low"],
    ecar_frequencies["eCAR_mid"],
    ecar_frequencies["eCAR_high"]
  ),
  sprintf(
    "HH iterations: 100000=%d; 200000=%d",
    iteration_counts["HH", "100000"],
    iteration_counts["HH", "200000"]
  ),
  sprintf(
    "BSF iterations: 100000=%d; 200000=%d",
    iteration_counts["BSF", "100000"],
    iteration_counts["BSF", "200000"]
  ),
  "MEF basis-rank-zero fits by scenario:",
  sprintf("  %s=%d", scenario_order, as.integer(mef_q0_counts)),
  "All required reporting validation checks: PASS"
)

utils::write.csv(paper_metrics(estimates),
                 "results/simulation/simulation_paper_metrics.csv", row.names = FALSE)
write_full_precision_summary(reporting_summary, output_summary)
utils::write.csv(bias_table, output_bias_table, row.names = FALSE)
utils::write.csv(oracle_table, output_oracle_table, row.names = FALSE)
utils::write.csv(design_table, output_design_table, row.names = FALSE)
writeLines(inla_defaults_lines, output_inla_defaults, useBytes = TRUE)
writeLines(validation_lines, output_validation, useBytes = TRUE)

# Verify the new files after serialization.
disk_summary <- read_csv(output_summary)
disk_bias <- read_csv(output_bias_table)
disk_oracle <- read_csv(output_oracle_table)
disk_design <- read_csv(output_design_table)
require_true(
  nrow(disk_summary) == 85L && identical(names(disk_summary), summary_columns),
  "Serialized reporting summary failed validation."
)
for (column in c(
  "mean_oracle", "sd_oracle", "bias", "sd_error", "mcse_bias",
  "success_fraction"
)) {
  require_true(
    identical(
      as.numeric(disk_summary[[column]]),
      as.numeric(reporting_summary[[column]])
    ),
    paste("Serialized reporting summary lost precision in", column)
  )
}
require_true(
  identical(disk_bias, bias_table),
  "Serialized final bias table failed validation."
)
require_true(
  identical(disk_oracle, oracle_table),
  "Serialized oracle table failed validation."
)
require_true(
  isTRUE(all.equal(disk_design, design_table, check.attributes = FALSE)),
  "Serialized design table failed validation."
)

cat(sprintf(
  "Maximum Monte Carlo standard error of the bias: %.17g (%s / %s / %s)\n",
  maximum_mcse$mcse_bias,
  maximum_mcse$support,
  maximum_mcse$scenario,
  maximum_mcse$method
))
