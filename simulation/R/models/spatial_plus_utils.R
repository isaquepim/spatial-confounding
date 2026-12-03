# spatial_plus_utils.R -----------------------------------------------------
# Helper utilities for Spatial+ model selection.
# ------------------------------------------------------------------------- #

choose_spatial_plus_df <- function(n_obs) {
  stopifnot(is.numeric(n_obs), length(n_obs) == 1L, n_obs >= 1)

  max_df <- min(100L, floor(n_obs / 2))
  max_df <- max(1L, max_df)

  as.integer(round(seq(1, max_df, length.out = 5)))
}

select_spatial_plus_metric <- function(model,
                                       data,
                                       response,
                                       criterion = c("AIC", "BIC", "RMSE", "MAE", "deviance")) {
  criterion <- match.arg(criterion)

  if (criterion == "AIC") {
    return(stats::AIC(model))
  }
  if (criterion == "BIC") {
    return(stats::BIC(model))
  }
  if (criterion == "deviance") {
    return(stats::deviance(model))
  }

  if (!response %in% names(data)) {
    stop("Response variable not found in data for error computation.")
  }

  y_obs <- data[[response]]
  y_hat <- stats::fitted(model)
  resid <- y_obs - y_hat

  if (criterion == "RMSE") {
    return(sqrt(mean(resid^2, na.rm = TRUE)))
  }

  mean(abs(resid), na.rm = TRUE)
}
