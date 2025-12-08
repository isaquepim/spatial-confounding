# discrete_inla_models.R ----------------------------------------------------
# INLA-based models for areal Poisson data:
#   - BYM / ICAR
#   - SPOCK + Besag
# --------------------------------------------------------------------------- #

fit_model_bym <- function(df_data,
                          E,
                          W,
                          outcome   = "Y",
                          covariate = "X") {
  
  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("Package 'INLA' is required for the BYM model.")
  }
  
  df_data$ID_region <- seq_len(nrow(df_data))
  
  f <- stats::as.formula(
    sprintf("%s ~ %s + f(ID_region, model = 'bym', graph = W)",
            outcome, covariate)
  )
  
  model <- INLA::inla(
    f,
    family = "poisson",
    data   = df_data,
    offset = log(E),
    control.predictor = list(compute = TRUE)
  )
  
  list(
    name = "BYM",
    fit  = model,
    beta = model$summary.fixed[covariate, "0.5quant"],
    q025 = model$summary.fixed[covariate, "0.025quant"],
    q975 = model$summary.fixed[covariate, "0.975quant"]
  )
}

fit_model_spock <- function(df_data,
                            E,
                            W,
                            coords,
                            outcome   = "Y",
                            covariate = "X",
                            graph_file = "SPOCK.graph") {
  
  if (!requireNamespace("RASCO", quietly = TRUE)) {
    stop("Package 'RASCO' is required for the SPOCK model.")
  }
  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("Package 'INLA' is required for the SPOCK model.")
  }
  if (!requireNamespace("sp", quietly = TRUE)) {
    stop("Package 'sp' is required to coerce sf to Spatial.")
  }
  
  X_spock <- as.matrix(df_data[[covariate]])
  X_spock <- cbind(1, X_spock)
  
  # df_data is assumed sf; coerce to Spatial
  spatial_obj <- methods::as(df_data, "Spatial")
  
  W_spock <- RASCO::spock(X_spock, spatial_obj)
  
  # nb2INLA is provided by INLA (in many installations)
  nb2INLA(graph_file, W_spock)
  
  df_data$ID_region <- seq_len(nrow(df_data))
  
  f <- stats::as.formula(
    sprintf("%s ~ offset(log(E)) + %s + f(ID_region, model = 'besag', graph = '%s')",
            outcome, covariate, graph_file)
  )
  
  model <- INLA::inla(
    f,
    family = "poisson",
    data   = df_data,
    control.predictor = list(compute = TRUE)
  )
  
  list(
    name = "SPOCK",
    fit  = model,
    beta = model$summary.fixed[covariate, "0.5quant"],
    q025 = model$summary.fixed[covariate, "0.025quant"],
    q975 = model$summary.fixed[covariate, "0.975quant"]
  )
}
