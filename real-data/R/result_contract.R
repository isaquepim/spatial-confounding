# Common result, diagnostic, and failure contract for revision analyses.
#
# Model adapters should return one or more attempt objects through the status
# constructors below.  Keeping attempt identifiers in estimates, diagnostics,
# and the attempt ledger prevents failed simulation replicates from disappearing
# during aggregation.

.spconf_result_statuses <- c("ok", "warning", "failed", "ineligible")
.spconf_interval_types <- c(
  "confidence", "credible_equal_tail", "credible_hpd",
  "credible_approx_marginal", "other"
)

.spconf_assert_string <- function(x, name, allow_na = FALSE) {
  valid <- is.character(x) && length(x) == 1L
  if (allow_na && valid && is.na(x)) return(x)
  if (!valid || is.na(x) || !nzchar(trimws(x))) {
    stop(sprintf("'%s' must be one non-empty string.", name), call. = FALSE)
  }
  x
}

.spconf_assert_numeric_scalar <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.nan(x)) {
    stop(sprintf("'%s' must be one numeric value or NA.", name), call. = FALSE)
  }
  as.numeric(x)
}

.spconf_attempt_id <- function(dataset_id, method_id, target, term) {
  paste(dataset_id, method_id, target, term, sep = "::")
}

spconf_diagnostic <- function(method_id, diagnostic, passed, required = TRUE,
                              value = NA_character_, threshold = NA_character_,
                              detail, attempt_id = NA_character_) {
  method_id <- .spconf_assert_string(method_id, "method_id")
  diagnostic <- .spconf_assert_string(diagnostic, "diagnostic")
  detail <- .spconf_assert_string(detail, "detail")
  if (!is.logical(required) || length(required) != 1L || is.na(required)) {
    stop("'required' must be one non-missing logical value.", call. = FALSE)
  }
  if (!is.logical(passed) || length(passed) != 1L || is.na(passed)) {
    stop("'passed' must be one non-missing logical value.", call. = FALSE)
  }
  if (!is.na(attempt_id)) {
    attempt_id <- .spconf_assert_string(attempt_id, "attempt_id")
  }

  data.frame(
    attempt_id = attempt_id,
    method_id = method_id,
    diagnostic = diagnostic,
    value = if (length(value) && !is.na(value[[1L]])) as.character(value[[1L]]) else NA_character_,
    threshold = if (length(threshold) && !is.na(threshold[[1L]])) as.character(threshold[[1L]]) else NA_character_,
    required = required,
    passed = passed,
    detail = detail,
    stringsAsFactors = FALSE
  )
}

.spconf_validate_diagnostics_input <- function(diagnostics, method_id,
                                                attempt_id) {
  required <- c(
    "attempt_id", "method_id", "diagnostic", "value", "threshold",
    "required", "passed", "detail"
  )
  if (!is.data.frame(diagnostics) || !nrow(diagnostics)) {
    stop("Every attempt requires a non-empty diagnostics data.frame.", call. = FALSE)
  }
  missing <- setdiff(required, names(diagnostics))
  if (length(missing)) {
    stop("Missing diagnostic columns: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  blank_attempt <- is.na(diagnostics$attempt_id) | !nzchar(diagnostics$attempt_id)
  diagnostics$attempt_id[blank_attempt] <- attempt_id
  if (any(diagnostics$attempt_id != attempt_id)) {
    stop("Diagnostic attempt_id does not match its result attempt.", call. = FALSE)
  }
  if (any(diagnostics$method_id != method_id)) {
    stop("Diagnostic method_id does not match its result attempt.", call. = FALSE)
  }
  if (!is.logical(diagnostics$required) || anyNA(diagnostics$required) ||
      !is.logical(diagnostics$passed) || anyNA(diagnostics$passed)) {
    stop("Diagnostic 'required' and 'passed' columns must be complete logical vectors.",
         call. = FALSE)
  }
  if (!any(diagnostics$required)) {
    stop("Every attempt requires at least one required diagnostic.", call. = FALSE)
  }
  diagnostics
}

.spconf_result_attempt <- function(status, dataset_id, method_id, target, term,
                                    effect_scale, diagnostics, attempt_id = NULL,
                                    estimate = NA_real_, std_error = NA_real_,
                                    lower = NA_real_, upper = NA_real_,
                                    interval_level = NA_real_,
                                    interval_type = NA_character_,
                                    interval_method = NA_character_,
                                    reason = NA_character_, ...) {
  status <- match.arg(status, .spconf_result_statuses)
  dataset_id <- .spconf_assert_string(dataset_id, "dataset_id")
  method_id <- .spconf_assert_string(method_id, "method_id")
  target <- .spconf_assert_string(target, "target")
  term <- .spconf_assert_string(term, "term")
  effect_scale <- .spconf_assert_string(effect_scale, "effect_scale")
  if (is.null(attempt_id)) {
    attempt_id <- .spconf_attempt_id(dataset_id, method_id, target, term)
  }
  attempt_id <- .spconf_assert_string(attempt_id, "attempt_id")
  diagnostics <- .spconf_validate_diagnostics_input(
    diagnostics, method_id, attempt_id
  )

  failed_required <- any(diagnostics$required & !diagnostics$passed)
  if (failed_required) {
    status <- "failed"
    failed_detail <- unique(
      diagnostics$detail[diagnostics$required & !diagnostics$passed]
    )
    reason <- paste(unique(c(
      if (!is.na(reason) && nzchar(reason)) reason else character(),
      failed_detail
    )), collapse = "; ")
  }
  eligible <- status != "ineligible"
  inactive <- status %in% c("failed", "ineligible")
  if (inactive) {
    estimate <- std_error <- lower <- upper <- interval_level <- NA_real_
    interval_type <- interval_method <- NA_character_
  }
  estimate <- .spconf_assert_numeric_scalar(estimate, "estimate")
  std_error <- .spconf_assert_numeric_scalar(std_error, "std_error")
  lower <- .spconf_assert_numeric_scalar(lower, "lower")
  upper <- .spconf_assert_numeric_scalar(upper, "upper")
  interval_level <- .spconf_assert_numeric_scalar(interval_level,
                                                   "interval_level")
  interval_type <- .spconf_assert_string(interval_type, "interval_type",
                                         allow_na = inactive)
  interval_method <- .spconf_assert_string(interval_method, "interval_method",
                                           allow_na = inactive)

  extras <- list(...)
  if (length(extras)) {
    if (is.null(names(extras)) || any(!nzchar(names(extras)))) {
      stop("Additional estimate fields must be named.", call. = FALSE)
    }
    if (any(vapply(extras, length, integer(1L)) != 1L)) {
      stop("Additional estimate fields must be scalar.", call. = FALSE)
    }
  }

  estimate_row <- data.frame(
    attempt_id = attempt_id,
    dataset_id = dataset_id,
    method_id = method_id,
    target = target,
    term = term,
    effect_scale = effect_scale,
    estimate = estimate,
    std_error = std_error,
    lower = lower,
    upper = upper,
    interval_level = interval_level,
    interval_type = interval_type,
    interval_method = interval_method,
    eligible = eligible,
    status = status,
    stringsAsFactors = FALSE
  )
  if (length(extras)) {
    for (name in names(extras)) estimate_row[[name]] <- extras[[name]]
  }

  attempt_row <- data.frame(
    attempt_id = attempt_id,
    dataset_id = dataset_id,
    method_id = method_id,
    target = target,
    eligible = eligible,
    status = status,
    reason = if (!is.na(reason) && nzchar(reason)) reason else NA_character_,
    stringsAsFactors = FALSE
  )

  structure(
    list(estimates = estimate_row, diagnostics = diagnostics,
         attempt = attempt_row),
    class = "spconf_result_attempt"
  )
}

spconf_result_ok <- function(dataset_id, method_id, target, term, effect_scale,
                             estimate, std_error, lower, upper,
                             interval_level, interval_type, interval_method,
                             diagnostics, attempt_id = NULL, ...) {
  .spconf_result_attempt(
    "ok", dataset_id, method_id, target, term, effect_scale, diagnostics,
    attempt_id, estimate, std_error, lower, upper, interval_level,
    interval_type, interval_method, ...
  )
}

spconf_result_warning <- function(dataset_id, method_id, target, term,
                                  effect_scale, estimate, std_error, lower,
                                  upper, interval_level, interval_type,
                                  interval_method, diagnostics, reason,
                                  attempt_id = NULL, ...) {
  reason <- .spconf_assert_string(reason, "reason")
  .spconf_result_attempt(
    "warning", dataset_id, method_id, target, term, effect_scale, diagnostics,
    attempt_id, estimate, std_error, lower, upper, interval_level,
    interval_type, interval_method, reason, ...
  )
}

spconf_result_failed <- function(dataset_id, method_id, target, term,
                                 effect_scale, reason, diagnostic = "fit_valid",
                                 attempt_id = NULL, ...) {
  reason <- .spconf_assert_string(reason, "reason")
  if (is.null(attempt_id)) {
    attempt_id <- .spconf_attempt_id(dataset_id, method_id, target, term)
  }
  diagnostics <- spconf_diagnostic(
    method_id, diagnostic, passed = FALSE, required = TRUE,
    detail = reason, attempt_id = attempt_id
  )
  .spconf_result_attempt(
    "failed", dataset_id, method_id, target, term, effect_scale, diagnostics,
    attempt_id = attempt_id, reason = reason, ...
  )
}

spconf_result_ineligible <- function(dataset_id, method_id, target, term,
                                     effect_scale, reason,
                                     attempt_id = NULL, ...) {
  reason <- .spconf_assert_string(reason, "reason")
  if (is.null(attempt_id)) {
    attempt_id <- .spconf_attempt_id(dataset_id, method_id, target, term)
  }
  diagnostics <- spconf_diagnostic(
    method_id, "eligibility_assessed", passed = TRUE, required = TRUE,
    value = "ineligible", threshold = "method applies to target and support",
    detail = reason, attempt_id = attempt_id
  )
  .spconf_result_attempt(
    "ineligible", dataset_id, method_id, target, term, effect_scale,
    diagnostics, attempt_id = attempt_id, reason = reason, ...
  )
}

.spconf_bind_rows <- function(rows) {
  columns <- unique(unlist(lapply(rows, names), use.names = FALSE))
  rows <- lapply(rows, function(row) {
    for (column in setdiff(columns, names(row))) row[[column]] <- NA
    row[columns]
  })
  row.names_value <- NULL
  result <- do.call(rbind, rows)
  row.names(result) <- row.names_value
  result
}

.spconf_add_error <- function(errors, message) c(errors, message)

validate_spconf_result_contract <- function(result) {
  errors <- character()
  required_top <- c("estimates", "diagnostics", "metadata", "attempts")
  if (!is.list(result) || is.null(names(result))) {
    stop("Result contract validation failed: top-level object must be a named list.",
         call. = FALSE)
  }
  missing_top <- setdiff(required_top, names(result))
  if (length(missing_top)) {
    errors <- .spconf_add_error(errors, paste(
      "missing top-level elements:", paste(missing_top, collapse = ", ")
    ))
  }

  required_estimates <- c(
    "attempt_id", "dataset_id", "method_id", "target", "term",
    "effect_scale", "estimate", "std_error", "lower", "upper",
    "interval_level", "interval_type", "interval_method", "eligible",
    "status"
  )
  estimates <- result$estimates
  if (!is.data.frame(estimates) || !nrow(estimates)) {
    errors <- .spconf_add_error(errors, "estimates must be a non-empty data.frame")
  } else {
    missing <- setdiff(required_estimates, names(estimates))
    if (length(missing)) {
      errors <- .spconf_add_error(errors, paste(
        "missing estimate columns:", paste(missing, collapse = ", ")
      ))
    }
    if (!length(missing)) {
      text_fields <- c("attempt_id", "dataset_id", "method_id", "target",
                       "term", "effect_scale")
      for (field in text_fields) {
        if (!is.character(estimates[[field]]) || anyNA(estimates[[field]]) ||
            any(!nzchar(trimws(estimates[[field]])))) {
          errors <- .spconf_add_error(errors, paste(field,
            "must contain non-empty strings"))
        }
      }
      numeric_fields <- c("estimate", "std_error", "lower", "upper",
                          "interval_level")
      bad_numeric <- numeric_fields[!vapply(estimates[numeric_fields],
                                             is.numeric, logical(1L))]
      if (length(bad_numeric)) {
        errors <- .spconf_add_error(errors, paste(
          "estimate columns must be numeric:", paste(bad_numeric, collapse = ", ")
        ))
      }
      if (!is.logical(estimates$eligible) || anyNA(estimates$eligible)) {
        errors <- .spconf_add_error(errors,
                                    "eligible must be complete logical data")
      }
      if (anyNA(estimates$status) ||
          any(!estimates$status %in% .spconf_result_statuses)) {
        errors <- .spconf_add_error(errors, "status contains unsupported values")
      }

      active <- estimates$status %in% c("ok", "warning")
      inactive <- estimates$status %in% c("failed", "ineligible")
      if (any(estimates$eligible != (estimates$status != "ineligible"))) {
        errors <- .spconf_add_error(errors, "eligible and status disagree")
      }
      if (all(vapply(estimates[numeric_fields], is.numeric, logical(1L)))) {
        for (field in c("estimate", "lower", "upper", "interval_level")) {
          if (any(active & !is.finite(estimates[[field]]))) {
            errors <- .spconf_add_error(errors, paste(
              "active rows require finite", field
            ))
          }
        }
        if (any(active & is.finite(estimates$std_error) &
                estimates$std_error < 0)) {
          errors <- .spconf_add_error(errors,
                                      "std_error cannot be negative")
        }
        if (any(active & !is.na(estimates$std_error) &
                !is.finite(estimates$std_error))) {
          errors <- .spconf_add_error(errors,
                                      "reported std_error values must be finite")
        }
        if (any(active & (estimates$interval_level <= 0 |
                          estimates$interval_level >= 1), na.rm = TRUE)) {
          errors <- .spconf_add_error(errors,
                                      "interval_level must lie strictly between zero and one")
        }
        if (any(active & estimates$lower > estimates$upper, na.rm = TRUE) ||
            any(active & (estimates$estimate < estimates$lower |
                          estimates$estimate > estimates$upper), na.rm = TRUE)) {
          errors <- .spconf_add_error(errors,
                                      "interval must be ordered and contain the estimate")
        }
        for (field in c("estimate", "std_error", "lower", "upper")) {
          if (any(inactive & !is.na(estimates[[field]]))) {
            errors <- .spconf_add_error(errors, paste(
              "failed/ineligible rows must use NA, not a numeric placeholder, for",
              field
            ))
          }
        }
        if (any(inactive & !is.na(estimates$interval_level))) {
          errors <- .spconf_add_error(errors,
                                      "failed/ineligible rows cannot report an interval level")
        }
      }
      bad_interval <- active &
        (is.na(estimates$interval_type) |
         !estimates$interval_type %in% .spconf_interval_types |
         is.na(estimates$interval_method) |
         !nzchar(estimates$interval_method))
      if (any(bad_interval)) {
        errors <- .spconf_add_error(errors,
                                    "active rows require a supported, documented interval")
      }
      if (any(inactive & (!is.na(estimates$interval_type) |
                          !is.na(estimates$interval_method)))) {
        errors <- .spconf_add_error(errors,
                                    "failed/ineligible rows cannot report an interval")
      }
    }
  }

  required_diagnostics <- c(
    "attempt_id", "method_id", "diagnostic", "value", "threshold",
    "required", "passed", "detail"
  )
  diagnostics <- result$diagnostics
  if (!is.data.frame(diagnostics) || !nrow(diagnostics)) {
    errors <- .spconf_add_error(errors,
                                "diagnostics must be a non-empty data.frame")
  } else {
    missing <- setdiff(required_diagnostics, names(diagnostics))
    if (length(missing)) {
      errors <- .spconf_add_error(errors, paste(
        "missing diagnostic columns:", paste(missing, collapse = ", ")
      ))
    } else if (!is.logical(diagnostics$required) || anyNA(diagnostics$required) ||
               !is.logical(diagnostics$passed) || anyNA(diagnostics$passed)) {
      errors <- .spconf_add_error(errors,
                                  "diagnostic required/passed fields must be complete logical data")
    }
  }

  attempts <- result$attempts
  required_attempts <- c("attempt_id", "dataset_id", "method_id", "target",
                         "eligible", "status", "reason")
  if (!is.data.frame(attempts) || !nrow(attempts)) {
    errors <- .spconf_add_error(errors,
                                "attempts must be a non-empty data.frame")
  } else {
    missing <- setdiff(required_attempts, names(attempts))
    if (length(missing)) {
      errors <- .spconf_add_error(errors, paste(
        "missing attempt columns:", paste(missing, collapse = ", ")
      ))
    } else if (anyDuplicated(attempts$attempt_id)) {
      errors <- .spconf_add_error(errors, "attempt_id values must be unique")
    }
  }

  required_metadata <- c(
    "data", "model", "implementation", "computation", "software_versions",
    "warnings", "created_at", "code_revision"
  )
  metadata <- result$metadata
  nested <- list(
    data = c("source", "support", "observation_id_hash",
             "spatial_object_hash", "crs", "distance_units", "variables",
             "scaling", "missingness"),
    model = c("formula", "likelihood", "link", "target", "assumptions",
              "spatial_structure", "priors", "constraints", "tuning"),
    implementation = c("backend", "package", "function", "version",
                       "reference", "output_schema", "extraction_rule",
                       "departures"),
    computation = c("seed", "controls", "threads", "runtime_seconds",
                    "command")
  )
  if (!is.list(metadata) || is.null(names(metadata))) {
    errors <- .spconf_add_error(errors, "metadata must be a named list")
  } else {
    missing <- setdiff(required_metadata, names(metadata))
    if (length(missing)) {
      errors <- .spconf_add_error(errors, paste(
        "missing metadata elements:", paste(missing, collapse = ", ")
      ))
    }
    for (section in intersect(names(nested), names(metadata))) {
      if (!is.list(metadata[[section]]) || is.null(names(metadata[[section]]))) {
        errors <- .spconf_add_error(errors, paste0(
          "metadata$", section, " must be a named list"
        ))
      } else {
        missing_nested <- setdiff(nested[[section]], names(metadata[[section]]))
        if (length(missing_nested)) {
          errors <- .spconf_add_error(errors, paste0(
            "missing metadata$", section, " elements: ",
            paste(missing_nested, collapse = ", ")
          ))
        }
      }
    }
    if ("warnings" %in% names(metadata) && !is.character(metadata$warnings)) {
      errors <- .spconf_add_error(errors,
                                  "metadata$warnings must be a character vector")
    }
    if ("software_versions" %in% names(metadata) &&
        (!is.list(metadata$software_versions) ||
         !length(metadata$software_versions) ||
         is.null(names(metadata$software_versions)))) {
      errors <- .spconf_add_error(errors,
                                  "metadata$software_versions must be a non-empty named list")
    }
    for (field in intersect(c("created_at", "code_revision"), names(metadata))) {
      value <- metadata[[field]]
      if (!is.character(value) || length(value) != 1L || is.na(value) ||
          !nzchar(value)) {
        errors <- .spconf_add_error(errors, paste0(
          "metadata$", field, " must be one non-empty string"
        ))
      }
    }
  }

  structurally_linkable <- is.data.frame(estimates) &&
    all(c("attempt_id", "method_id", "target", "status") %in% names(estimates)) &&
    is.data.frame(diagnostics) &&
    all(c("attempt_id", "method_id", "required", "passed") %in% names(diagnostics)) &&
    is.data.frame(attempts) &&
    all(c("attempt_id", "method_id", "target", "status") %in% names(attempts))
  if (structurally_linkable) {
    if (length(setdiff(estimates$attempt_id, attempts$attempt_id)) ||
        length(setdiff(attempts$attempt_id, estimates$attempt_id))) {
      errors <- .spconf_add_error(errors,
                                  "estimate and attempt ledgers contain different attempts")
    }
    if (length(setdiff(diagnostics$attempt_id, attempts$attempt_id))) {
      errors <- .spconf_add_error(errors,
                                  "diagnostics refer to an unknown attempt")
    }
    required_ids <- unique(diagnostics$attempt_id[diagnostics$required])
    missing_required <- setdiff(attempts$attempt_id, required_ids)
    if (length(missing_required)) {
      errors <- .spconf_add_error(errors, paste(
        "attempts without required diagnostics:",
        paste(missing_required, collapse = ", ")
      ))
    }
    failed_ids <- unique(diagnostics$attempt_id[
      diagnostics$required & !diagnostics$passed
    ])
    if (any(estimates$status[estimates$attempt_id %in% failed_ids] != "failed") ||
        any(attempts$status[attempts$attempt_id %in% failed_ids] != "failed")) {
      errors <- .spconf_add_error(errors,
                                  "a failed required diagnostic must force status failed")
    }
    if (any(estimates$method_id != attempts$method_id[
      match(estimates$attempt_id, attempts$attempt_id)
    ])) {
      errors <- .spconf_add_error(errors,
                                  "method_id disagrees across attempt records")
    }
    if (any(diagnostics$method_id != attempts$method_id[
      match(diagnostics$attempt_id, attempts$attempt_id)
    ])) {
      errors <- .spconf_add_error(errors,
                                  "diagnostic method_id disagrees with its attempt")
    }
    if (any(estimates$status != attempts$status[
      match(estimates$attempt_id, attempts$attempt_id)
    ])) {
      errors <- .spconf_add_error(errors,
                                  "status disagrees across attempt records")
    }
    if (is.list(metadata) && is.list(metadata$model) &&
        "target" %in% names(metadata$model)) {
      declared_targets <- unique(as.character(unlist(metadata$model$target,
                                                     use.names = FALSE)))
      declared_targets <- declared_targets[!is.na(declared_targets) &
                                             nzchar(declared_targets)]
      if (!length(declared_targets) ||
          any(!estimates$target %in% declared_targets)) {
        errors <- .spconf_add_error(errors,
                                    "estimate target is not explicitly declared in metadata$model$target")
      }
    }
    missing_se <- estimates$status %in% c("ok", "warning") &
      is.na(estimates$std_error)
    if (any(missing_se)) {
      reason <- if (is.list(metadata) && is.list(metadata$model)) {
        metadata$model$std_error_na_reason
      } else {
        NULL
      }
      if (!is.character(reason) || !length(reason) || anyNA(reason) ||
          any(!nzchar(reason))) {
        errors <- .spconf_add_error(errors,
          "active rows with missing std_error require metadata$model$std_error_na_reason")
      }
    }
  }

  if (length(errors)) {
    stop(paste(c("Result contract validation failed:", paste0("- ", unique(errors))),
               collapse = "\n"), call. = FALSE)
  }
  invisible(TRUE)
}

spconf_result_contract <- function(attempts, metadata, fit = NULL,
                                   validate = TRUE) {
  if (inherits(attempts, "spconf_result_attempt")) attempts <- list(attempts)
  if (!is.list(attempts) || !length(attempts) ||
      !all(vapply(attempts, inherits, logical(1L), "spconf_result_attempt"))) {
    stop("'attempts' must contain one or more spconf_result_attempt objects.",
         call. = FALSE)
  }
  estimate_rows <- lapply(attempts, `[[`, "estimates")
  diagnostic_rows <- lapply(attempts, `[[`, "diagnostics")
  attempt_rows <- lapply(attempts, `[[`, "attempt")
  result <- list(
    estimates = .spconf_bind_rows(estimate_rows),
    diagnostics = .spconf_bind_rows(diagnostic_rows),
    metadata = metadata,
    attempts = .spconf_bind_rows(attempt_rows)
  )
  if (!is.null(fit)) result$fit <- fit

  warning_reasons <- result$attempts$reason[
    result$attempts$status %in% c("warning", "failed") &
      !is.na(result$attempts$reason)
  ]
  if (is.list(result$metadata) && "warnings" %in% names(result$metadata)) {
    result$metadata$warnings <- unique(c(result$metadata$warnings,
                                         warning_reasons))
  }
  if (isTRUE(validate)) validate_spconf_result_contract(result)
  class(result) <- c("spconf_result_contract", "list")
  result
}

spconf_save_result_contract <- function(result, path, include_fit = FALSE,
                                        compress = "xz") {
  validate_spconf_result_contract(result)
  compact <- unclass(result)
  if (!isTRUE(include_fit)) compact$fit <- NULL
  if (!exists("spconf_atomic_save_rds", mode = "function", inherits = TRUE)) {
    stop("Source 'R/revision_config.R' before atomically saving a result contract.",
         call. = FALSE)
  }
  spconf_atomic_save_rds(compact, path, compress = compress)
  invisible(path)
}
