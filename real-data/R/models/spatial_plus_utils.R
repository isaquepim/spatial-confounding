# spatial_plus_utils.R -----------------------------------------------------
# Helper utilities for Spatial+ model selection.
# ------------------------------------------------------------------------- #

choose_spatial_plus_df <- function(n_obs) {
  stopifnot(is.numeric(n_obs), length(n_obs) == 1L, n_obs >= 10)

  max_df <- min(100L, floor(n_obs / 2))
  min_df <- 5L

  unique(as.integer(round(seq(min_df, max_df, length.out = 5))))
}

score_spatial_plus_exposure_fits <- function(exposure_fits) {
  if (!is.list(exposure_fits) || length(exposure_fits) == 0L ||
      any(vapply(exposure_fits, is.null, logical(1)))) {
    return(Inf)
  }
  scores <- vapply(exposure_fits, stats::AIC, numeric(1))
  if (any(!is.finite(scores))) Inf else sum(scores)
}
