# Numerical columns reported in the manuscript and supplementary tables.
paper_metrics <- function(estimates) {
  keys <- c("support", "scenario", "method", "variant", "target")
  cells <- split(estimates, do.call(interaction, c(estimates[keys], drop = TRUE)))
  rows <- lapply(cells, function(cell) {
    b <- cell$estimate[cell$success %in% TRUE]
    # The output column 'oracle' stores the comparison reference. Depending
    # on the method, this is the generating coefficient, an expected-response
    # projection, or a conditional-mean refit with fitted quantities held fixed.
    ref <- cell$oracle[cell$success %in% TRUE]
    stopifnot(length(b) == 500L, all(is.finite(b)), all(is.finite(ref)))
    e <- b - ref
    d <- b - 0.5
    cbind(cell[1, keys], mean_estimate = mean(b), sd_estimate = sd(b),
          mean_reference = mean(ref), mean_reference_error = mean(e),
          mcse_reference_error = sd(e) / sqrt(length(e)),
          mean_difference_from_0.5 = mean(d), rmse_from_0.5 = sqrt(mean(d^2)))
  })
  result <- do.call(rbind, rows)
  row.names(result) <- NULL
  result
}
