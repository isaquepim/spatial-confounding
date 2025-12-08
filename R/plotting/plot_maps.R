# R/plotting/plot_maps.R ---------------------------------------------------
# Map-based plots for:
#   1) Areal (polygon) data: SIR, covariates, GLM residuals
#   2) Point-referenced (continuous) data: response, covariates, residuals
# ------------------------------------------------------------------------- #

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required for map plotting.")
}

# ========= 1) AREAL (POLYGON) MAPS ======================================== #

# 1.1 SIR map ---------------------------------------------------------------

# df:          sf object
# y_col:       name of response column (Y)
# e_col:       name of expected counts column (E)
# geom_col:    name of geometry column (usually "geometry" or "geom")
plot_sir_map <- function(df,
                         y_col    = "Y",
                         e_col    = "E",
                         geom_col = "geometry",
                         title    = "Standardized incidence ratio (SIR)",
                         fill_lab = "SIR") {
  
  stopifnot(all(c(y_col, e_col, geom_col) %in% names(df)))
  
  df <- df
  df$..SIR.. <- df[[y_col]] / df[[e_col]]
  
  ggplot2::ggplot(df) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = ..SIR..),
      color = "white"
    ) +
    ggplot2::scale_fill_viridis_c() +
    ggplot2::labs(
      title = title,
      fill  = fill_lab
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_blank(),
      axis.ticks   = ggplot2::element_blank()
    )
}

# 1.2 Covariate map ---------------------------------------------------------

# df:         sf object
# x_col:      name of covariate column (e.g. "X")
# geom_col:   geometry column name
# transform:  function to transform the covariate (e.g. function(x) 100*x)
plot_covariate_map <- function(df,
                               x_col,
                               geom_col  = "geometry",
                               transform = NULL,
                               title     = NULL,
                               fill_lab  = NULL) {
  
  stopifnot(all(c(x_col, geom_col) %in% names(df)))
  
  df <- df
  
  if (!is.null(transform)) {
    df$..Xplot.. <- transform(df[[x_col]])
  } else {
    df$..Xplot.. <- df[[x_col]]
  }
  
  if (is.null(title))    title    <- x_col
  if (is.null(fill_lab)) fill_lab <- x_col
  
  ggplot2::ggplot(df) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = ..Xplot..),
      color = "white"
    ) +
    ggplot2::scale_fill_viridis_c() +
    ggplot2::labs(
      title = title,
      fill  = fill_lab
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_blank(),
      axis.ticks   = ggplot2::element_blank()
    )
}

# 1.3 Residuals map from non-spatial Poisson GLM ---------------------------

# Fits: glm(Y ~ covariates, family = poisson, offset = log(E))
# Stores residuals (type = "deviance" by default) and then plots them.
plot_poisson_residuals_map <- function(df,
                                       y_col       = "Y",
                                       e_col       = "E",
                                       covariates  = "X",
                                       geom_col    = "geometry",
                                       resid_type  = c("deviance", "pearson", "response"),
                                       title       = "Residuals of Non-Spatial Model",
                                       fill_lab    = "Residuals") {
  
  resid_type <- match.arg(resid_type)
  
  needed <- c(y_col, e_col, covariates, geom_col)
  stopifnot(all(needed %in% names(df)))
  
  # Build formula: Y ~ X1 + X2 + ...
  f <- stats::as.formula(
    paste(y_col, "~", paste(covariates, collapse = " + "))
  )
  
  model <- stats::glm(
    f,
    data   = df,
    family = stats::poisson(),
    offset = log(df[[e_col]])
  )
  
  df$..resid.. <- stats::residuals(model, type = resid_type)
  
  ggplot2::ggplot(df) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = ..resid..),
      color = "white"
    ) +
    ggplot2::scale_fill_viridis_c() +
    ggplot2::labs(
      title = title,
      fill  = fill_lab
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_blank(),
      axis.ticks   = ggplot2::element_blank()
    )
}

# 1.4 Convenience: SIR + covariate + residual maps -------------------------

# Returns a named list of three ggplot objects:
#   - sir
#   - covariate
#   - residuals
build_sir_cov_resid_maps <- function(df,
                                     y_col       = "Y",
                                     e_col       = "E",
                                     x_col       = "X",
                                     geom_col    = "geometry",
                                     x_transform = NULL,
                                     x_title     = "Covariate",
                                     x_fill_lab  = "X",
                                     resid_type  = "deviance",
                                     resid_title = "Residuals of Non-Spatial Model",
                                     resid_fill  = "Residuals") {
  
  p_sir <- plot_sir_map(
    df       = df,
    y_col    = y_col,
    e_col    = e_col,
    geom_col = geom_col,
    title    = "Standardized incidence ratio (SIR)",
    fill_lab = "SIR"
  )
  
  p_cov <- plot_covariate_map(
    df        = df,
    x_col     = x_col,
    geom_col  = geom_col,
    transform = x_transform,
    title     = x_title,
    fill_lab  = x_fill_lab
  )
  
  p_resid <- plot_poisson_residuals_map(
    df         = df,
    y_col      = y_col,
    e_col      = e_col,
    covariates = x_col,
    geom_col   = geom_col,
    resid_type = resid_type,
    title      = resid_title,
    fill_lab   = resid_fill
  )
  
  list(
    sir       = p_sir,
    covariate = p_cov,
    residuals = p_resid
  )
}

# ========= 2) POINT-REFERENCED OBSERVATIONS =============================== #
# For continuous outcomes observed at points (e.g., forestry defoliation,
# Gambia prevalence by (x, y) locations).
# Supports:
#   - data.frames with explicit coords columns (x_col, y_col)
#   - sf POINT objects (geom_col or default geometry)
# ------------------------------------------------------------------------- #

# Helper: decide whether to use geom_sf() or geom_point() -------------------

.point_layer <- function(df,
                         mapping,
                         geom_col = NULL,
                         coords   = c("x", "y"),
                         point_size = 1.5,
                         point_stroke = 0.4) {
  
  if (inherits(df, "sf")) {
    ggplot2::geom_sf(mapping = mapping, size = point_size)
  } else {
    stopifnot(length(coords) == 2L)
    stopifnot(all(coords %in% names(df)))
    ggplot2::geom_point(
      mapping = ggplot2::aes_string(
        x = coords[1],
        y = coords[2],
        colour = deparse(substitute(mapping$colour)) # not actually used
      ),
      size   = point_size,
      stroke = point_stroke
    )
  }
}

# 2.1 Response map ----------------------------------------------------------

# df:           data.frame or sf
# response_col: column name of response (e.g., "ratio", "prev")
# coords:       c("x", "y") if not sf
# geom_col:     ignored if df is sf (geometry is used automatically)
plot_point_response_map <- function(df,
                                    response_col,
                                    coords   = c("x", "y"),
                                    geom_col = NULL,
                                    title    = NULL,
                                    colour_lab = NULL,
                                    point_size  = 1.8) {
  
  stopifnot(response_col %in% names(df))
  
  if (is.null(title))     title     <- response_col
  if (is.null(colour_lab)) colour_lab <- response_col
  
  if (inherits(df, "sf")) {
    p <- ggplot2::ggplot(df) +
      ggplot2::geom_sf(
        ggplot2::aes_string(colour = response_col),
        size = point_size
      )
  } else {
    stopifnot(length(coords) == 2L)
    stopifnot(all(coords %in% names(df)))
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes_string(
        x = coords[1],
        y = coords[2],
        colour = response_col
      )
    ) +
      ggplot2::geom_point(size = point_size)
  }
  
  p +
    ggplot2::scale_colour_viridis_c() +
    ggplot2::labs(
      title = title,
      colour = colour_lab
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank()
    )
}

# 2.2 Covariate map ---------------------------------------------------------

# df:            data.frame or sf
# covariate_col: name of covariate (e.g. "age", "netuse", "green")
plot_point_covariate_map <- function(df,
                                     covariate_col,
                                     coords   = c("x", "y"),
                                     geom_col = NULL,
                                     transform  = NULL,
                                     title      = NULL,
                                     colour_lab = NULL,
                                     point_size = 1.8) {
  
  stopifnot(covariate_col %in% names(df))
  
  df <- df
  
  if (!is.null(transform)) {
    df$..cov.. <- transform(df[[covariate_col]])
    colour_var <- "..cov.."
  } else {
    colour_var <- covariate_col
  }
  
  if (is.null(title))      title      <- covariate_col
  if (is.null(colour_lab)) colour_lab <- covariate_col
  
  if (inherits(df, "sf")) {
    p <- ggplot2::ggplot(df) +
      ggplot2::geom_sf(
        ggplot2::aes_string(colour = colour_var),
        size = point_size
      )
  } else {
    stopifnot(length(coords) == 2L)
    stopifnot(all(coords %in% names(df)))
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes_string(
        x = coords[1],
        y = coords[2],
        colour = colour_var
      )
    ) +
      ggplot2::geom_point(size = point_size)
  }
  
  p +
    ggplot2::scale_colour_viridis_c() +
    ggplot2::labs(
      title  = title,
      colour = colour_lab
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank()
    )
}

# 2.3 Residuals map for point data -----------------------------------------
# Fits a non-spatial model:
#   glm / lm depending on `family`, then plots residuals at locations.

plot_point_residuals_map <- function(df,
                                     response_col,
                                     covariates,
                                     family    = gaussian(),
                                     coords    = c("x", "y"),
                                     geom_col  = NULL,
                                     resid_type = c("response", "pearson", "deviance"),
                                     title      = "Residuals of non-spatial model",
                                     colour_lab = "Residuals",
                                     point_size = 1.8) {
  
  resid_type <- match.arg(resid_type)
  
  needed <- c(response_col, covariates)
  stopifnot(all(needed %in% names(df)))
  
  # We allow multiple covariates: covariates can be a character vector.
  f <- stats::as.formula(
    paste(response_col, "~", paste(covariates, collapse = " + "))
  )
  
  model <- if (family$family == "gaussian") {
    stats::lm(f, data = df)
  } else {
    stats::glm(f, data = df, family = family)
  }
  
  df$..resid.. <- stats::residuals(model, type = resid_type)
  
  if (inherits(df, "sf")) {
    p <- ggplot2::ggplot(df) +
      ggplot2::geom_sf(
        ggplot2::aes(colour = ..resid..),
        size = point_size
      )
  } else {
    stopifnot(length(coords) == 2L)
    stopifnot(all(coords %in% names(df)))
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes_string(
        x = coords[1],
        y = coords[2],
        colour = "..resid.."
      )
    ) +
      ggplot2::geom_point(size = point_size)
  }
  
  p +
    ggplot2::scale_colour_viridis_c() +
    ggplot2::labs(
      title  = title,
      colour = colour_lab
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank()
    )
}

# 2.4 Convenience: response + covariates + residuals -----------------------

# Returns a named list of ggplot objects for a point dataset:
#   - response   (point map of Y)
#   - covariates (named list: one map per covariate)
#   - residuals  (map of residuals from non-spatial model)
build_point_maps <- function(df,
                             response_col,
                             covariate_cols,
                             coords    = c("x", "y"),
                             geom_col  = NULL,
                             family    = gaussian(),
                             resid_type = "response") {
  
  p_resp <- plot_point_response_map(
    df          = df,
    response_col = response_col,
    coords      = coords,
    geom_col    = geom_col
  )
  
  cov_maps <- lapply(covariate_cols, function(xc) {
    plot_point_covariate_map(
      df           = df,
      covariate_col = xc,
      coords       = coords,
      geom_col     = geom_col
    )
  })
  names(cov_maps) <- covariate_cols
  
  p_resid <- plot_point_residuals_map(
    df          = df,
    response_col = response_col,
    covariates   = covariate_cols,
    family       = family,
    coords       = coords,
    geom_col     = geom_col,
    resid_type   = resid_type
  )
  
  list(
    response   = p_resp,
    covariates = cov_maps,
    residuals  = p_resid
  )
}
