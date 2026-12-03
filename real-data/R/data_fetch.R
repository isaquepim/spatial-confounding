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

# US INFANT MORTALITY --------------------------------------------------------

fetch_infant_raw <- function() {
  if (!requireNamespace("ngspatial", quietly = TRUE)) {
    stop("Package 'ngspatial' is required to fetch the infant data.")
  }

  env <- new.env(parent = emptyenv())
  utils::data("infant", package = "ngspatial", envir = env)
  utils::data("A",       package = "ngspatial", envir = env)

  # 'A' is the adjacency matrix used as W
  list(
    infant = env$infant,
    A      = env$A
  )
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

  # In your existing code you use both pennLC and pennLC_sf
  list(
    pennLC    = env$pennLC,
    pennLC_sf = env$pennLC_sf
  )
}

# SIDS -----------------------------------------------------------------------

fetch_sids_raw <- function() {
  if (!requireNamespace("spData", quietly = TRUE)) {
    stop("Package 'spData' is required to fetch the SIDS data.")
  }
  if (!requireNamespace("sf", quietly = TRUE)) {
    stop("Package 'sf' is required to read the SIDS shapefile.")
  }

  path <- system.file("shapes/sids.gpkg", package = "spData")[1]
  sf::st_read(path, quiet = TRUE)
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

# LOA LOA WORM ---------------------------------------------------------------

fetch_loaloa_raw <- function() {
  if (!requireNamespace("RiskMap", quietly = TRUE)) {
    stop("Package 'RiskMap' is required to fetch the loaloa data.")
  }

  env <- new.env(parent = emptyenv())
  utils::data("loaloa", package = "RiskMap", envir = env)

  env$loaloa
}

# COVID US (Guan 2022) ------------------------------------------------------

fetch_covid_us_raw <- function(
    adj_path  = "data-raw/county_neighborhood_matrix.txt",
    data_path = "data-raw/covid_data2.txt"
) {
  if (!file.exists(adj_path)) {
    stop("Adjacency file not found at: ", adj_path)
  }
  if (!file.exists(data_path)) {
    stop("COVID data file not found at: ", data_path)
  }

  adj_matrix <- as.matrix(utils::read.table(file = adj_path))
  covid_df   <- utils::read.table(file = data_path, header = TRUE)

  list(
    adj_matrix = adj_matrix,
    covid      = covid_df
  )
}


# Selected six-dataset revision scope ---------------------------------------

fetch_revision_raw <- function(
    dowry_path = "data-raw/Dowry_death_2001.Rdata",
    forestry_path = "data-raw/defol_2013.Rdata"
) {
  list(
    scotland  = fetch_scotland_raw(),
    slovenia  = fetch_slovenia_raw(),
    pennLC    = fetch_pennLC_raw(),
    dowry     = fetch_dowry_raw(path = dowry_path),
    forestry  = fetch_forestry_raw(path = forestry_path),
    gambia    = fetch_gambia_raw()
  )
}

# Legacy/reference convenience wrapper. It is intentionally not used by the
# selected revision build, but remains available with its original broad scope.
fetch_all_raw <- function(dowry_path = "data-raw/Dowry_death_2001.Rdata") {
  list(
    scotland = fetch_scotland_raw(),
    slovenia = fetch_slovenia_raw(),
    infant = fetch_infant_raw(),
    gambia = fetch_gambia_raw(),
    pennLC = fetch_pennLC_raw(),
    sids = fetch_sids_raw(),
    dowry = fetch_dowry_raw(path = dowry_path),
    loaloa = fetch_loaloa_raw(),
    covid_us = fetch_covid_us_raw()
  )
}

