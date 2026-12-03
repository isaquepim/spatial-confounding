# data_fetch.R ---------------------------------------------------------------
# Functions to fetch/load raw datasets used in the project.
# No renaming, no adjacency matrices, no plots here.
# All dataset-specific wrangling happens in data_prepare.R
# --------------------------------------------------------------------------- #

# Each function returns the raw object(s) as provided by the original package
# (or local .RData files), so they can be reused in different preparation
# pipelines if needed.

# SCOTLAND LIP CANCER --------------------------------------------------------

fetch_scotland_raw <- function() {
  if (!requireNamespace("SpatialEpi", quietly = TRUE)) {
    stop("Package 'SpatialEpi' is required to fetch the Scotland data.")
  }

  env <- new.env(parent = emptyenv())
  utils::data("scotland_sf", package = "SpatialEpi", envir = env)

  # SpatialEpi provides 'scotland' and 'scotland_sf'
  list(
    scotland    = env$scotland_sf
  )
}

# SLOVENIA STOMACH CANCER ----------------------------------------------------

fetch_slovenia_raw <- function() {
  if (!requireNamespace("RASCO", quietly = TRUE)) {
    stop("Package 'RASCO' is required to fetch the Slovenia data.")
  }

  env <- new.env(parent = emptyenv())
  utils::data("slovenia", package = "RASCO", envir = env)

  env$slovenia
}

# MALARIA IN GAMBIA ----------------------------------------------------------

fetch_gambia_raw <- function() {
  if (!requireNamespace("geoR", quietly = TRUE)) {
    stop("Package 'geoR' is required to fetch the Gambia data.")
  }

  env <- new.env(parent = emptyenv())
  utils::data("gambia", package = "geoR", envir = env)

  env$gambia
}

# FORESTRY DEFOLIATION ------------------------------------------------------

fetch_forestry_raw <- function(path = "data-raw/defol_2013.Rdata") {
  if (!file.exists(path)) {
    stop("Forestry data file not found at: ", path)
  }

  env <- new.env(parent = emptyenv())
  load(path, envir = env)
  if (!exists("dat", envir = env, inherits = FALSE)) {
    stop("Forestry data file must contain an object named 'dat'.")
  }
  env$dat
}

# PENNSYLVANIA LUNG CANCER ---------------------------------------------------

fetch_pennLC_raw <- function() {
  if (!requireNamespace("SpatialEpi", quietly = TRUE)) {
    stop("Package 'SpatialEpi' is required to fetch the PennLC data.")
  }

  env <- new.env(parent = emptyenv())
  utils::data("pennLC_sf", package = "SpatialEpi", envir = env)
  utils::data("pennLC", package = "SpatialEpi", envir = env)

  # The polygon object supplies county boundaries; pennLC supplies the counts and covariates.
  list(
    pennLC    = env$pennLC,
    pennLC_sf = env$pennLC_sf
  )
}

# DOWRY DEATHS (INDIA) -------------------------------------------------------

fetch_dowry_raw <- function(path = "data-raw/Dowry_death_2001.Rdata") {
  if (!file.exists(path)) {
    stop("Dowry data file not found at: ", path)
  }

  env <- new.env(parent = emptyenv())
  load(path, envir = env)  # expects objects 'carto' and 'Data'

  list(
    carto = env$carto,
    Data  = env$Data
  )
}
