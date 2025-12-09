# data_prepare.R -------------------------------------------------------------
# Dataset-agnostic helpers + dataset-specific preparation functions.
#
# These functions take raw objects (from data_fetch.R) and return
# analysis-ready objects, typically:
#   - df_data: data.frame / sf with standard columns (Y, E, X, geometry)
#   - W:      adjacency/weight matrix when relevant
#
# No plotting here; only data wrangling / standardisation.
# --------------------------------------------------------------------------- #

# ---- Generic helpers ------------------------------------------------------- #

# Build binary adjacency matrix W from an sf/sp object
build_binary_adjacency <- function(sf_obj,
                                   style       = "B",
                                   zero.policy = TRUE) {
  if (!requireNamespace("spdep", quietly = TRUE)) {
    stop("Package 'spdep' is required to build adjacency matrices.")
  }
  nb <- spdep::poly2nb(sf_obj)
  spdep::nb2mat(nb, style = style, zero.policy = zero.policy)
}

# Compute centroid coordinates for polygons (as a matrix with x, y)
compute_centroid_coords <- function(sf_obj) {
  if (!requireNamespace("sf", quietly = TRUE)) {
    stop("Package 'sf' is required to compute centroids.")
  }
  sf::st_coordinates(sf::st_centroid(sf_obj))
}

# Simple numeric standardisation helper (center & scale)
standardise_numeric <- function(x) {
  as.numeric(scale(x))
}

# ---- Dataset-specific preparation functions -------------------------------- #

# 1) Scotland lip cancer (Clayton, 1993) -------------------------------------

# scotland_sf is the polygon sf object returned by fetch_scotland_raw()
prepare_scotland_lip_cancer <- function(scotland_sf) {
  
  df_data <- scotland_sf
  # Original code removed county.names and kept (Y, E, X, geometry)
  df_data$county.names <- NULL
  names(df_data) <- c("Y", "E", "X", "geometry")
  
  W <- build_binary_adjacency(df_data)
  
  list(
    df_data = df_data,
    W       = W
  )
}

# Convenience wrapper: fetch + prepare in one step
build_scotland_lip_cancer <- function() {
  raw <- fetch_scotland_raw()
  prepare_scotland_lip_cancer(raw$scotland)
}

# 2) Slovenia stomach cancer (Reich et al., 2006) ----------------------------

# 'slovenia' is the raw object returned by fetch_slovenia_raw()
prepare_slovenia_stomach_cancer <- function(slovenia) {
  
  # Select and rename required columns as in your original script
  df_data <- slovenia[, c("O", "E", "SEc")]
  names(df_data) <- c("Y", "E", "X", "geometry")
  
  W <- build_binary_adjacency(df_data)
  
  list(
    df_data = df_data,
    W       = W
  )
}

build_slovenia_stomach_cancer <- function() {
  raw <- fetch_slovenia_raw()
  prepare_slovenia_stomach_cancer(raw)
}

# 3) US infant mortality (Hughes & Haran, 2013) ------------------------------

# infant_raw is list(infant = <data.frame>, A = <adjacency>)
prepare_infant_mortality <- function(infant_raw) {
  
  df_data <- infant_raw$infant
  cols <- colnames(df_data)
  # original code: rename columns 2:3 to Y, E
  cols[2:3] <- c("Y", "E")
  colnames(df_data) <- cols
  
  W <- infant_raw$A
  
  list(
    df_data = df_data,
    W       = W
  )
}

build_infant_mortality <- function() {
  raw <- fetch_infant_raw()
  prepare_infant_mortality(raw)
}

# 4) Malaria in Gambia (Hanks et al., 2015) ----------------------------------

# Aggregated village-level dataset used in your evaluate.R
prepare_gambia_aggregated <- function(gambia) {
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("Package 'dplyr' is required to prepare the Gambia data.")
  }
  
  gambia %>%
    dplyr::group_by(x, y) %>%
    dplyr::summarise(
      total    = dplyr::n(),
      positive = sum(pos),
      prev     = positive / total,
      netuse   = mean(netuse),
      green    = mean(green),
      .groups  = "drop"
    )
}

# Individual-level dataset (just a thin wrapper for clarity)
prepare_gambia_individual <- function(gambia) {
  gambia
}

build_gambia_aggregated <- function() {
  raw <- fetch_gambia_raw()
  prepare_gambia_aggregated(raw)
}

build_gambia_individual <- function() {
  raw <- fetch_gambia_raw()
  prepare_gambia_individual(raw)
}

# 5) Pennsylvania lung cancer (Clayton et al., 1993) -------------------------

prepare_pennLC <- function(pennLC_sf, pennLC) {
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("Package 'dplyr' is required to prepare the PennLC data.")
  }
  if (!requireNamespace("SpatialEpi", quietly = TRUE)) {
    stop("Package 'SpatialEpi' is required for the 'expected' function.")
  }
  
  # Aggregate to county-level Y and X (smoking)
  df_data <- pennLC_sf %>%
    dplyr::group_by(county) %>%
    dplyr::summarise(
      Y = sum(cases),
      X = mean(smoking),
      .groups = "drop"
    )
  
  # Compute expected counts E
  pennLC$data <- pennLC$data[order(
    pennLC$data$county,
    pennLC$data$race,
    pennLC$data$gender,
    pennLC$data$age
  ), ]
  
  E <- SpatialEpi::expected(
    population = pennLC$data$population,
    cases      = pennLC$data$cases,
    # 2 races, 2 genders, 4 age groups (2×2×4 = 16)
    n.strata   = 16
  )
  
  df_data$E <- E
  
  W <- build_binary_adjacency(df_data)
  
  list(
    df_data = df_data,
    W       = W
  )
}

build_pennLC <- function() {
  raw <- fetch_pennLC_raw()
  prepare_pennLC(raw$pennLC_sf, raw$pennLC)
}

# 6) SIDS (Prates, 2019) -----------------------------------------------------

prepare_sids <- function(sids_sf) {
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("Package 'dplyr' is required to prepare the SIDS data.")
  }
  
  df_data <- sids_sf %>%
    dplyr::select(SID74, NWBIR74, BIR74)
  
  colnames(df_data) <- c("Y", "X", "E", "geom")
  
  # Standardise covariate X
  df_data$X <- standardise_numeric(df_data$X)
  
  W <- build_binary_adjacency(df_data)
  
  list(
    df_data = df_data,
    W       = W
  )
}

build_sids <- function() {
  raw <- fetch_sids_raw()
  prepare_sids(raw)
}

# 7) Dowry deaths (India) ----------------------------------------------------

prepare_dowry <- function(carto, Data) {
  if (!requireNamespace("sf", quietly = TRUE)) {
    stop("Package 'sf' is required to prepare the dowry data.")
  }
  
  df_data <- sf::st_as_sf(carto)
  df_data$E <- Data$E
  df_data$Y <- Data$O
  df_data$X <- Data$X1
  
  W <- build_binary_adjacency(df_data)
  
  list(
    df_data = df_data,
    W       = W
  )
}

build_dowry <- function(path = "data-raw/Dowry_death_2001.Rdata") {
  raw <- fetch_dowry_raw(path = path)
  prepare_dowry(raw$carto, raw$Data)
}

# 8) Loa loa worm ------------------------------------------------------------

# At the moment your original script only loads loaloa without processing.
# This keeps the same behaviour and gives you a hook to extend later.
prepare_loaloa <- function(loaloa) {
  loaloa
}

build_loaloa <- function() {
  raw <- fetch_loaloa_raw()
  prepare_loaloa(raw)
}

# 9) COVID US data (Guan 2022) ---------------------------------------------

# Helper: scale all covariates exactly as in the Guan code ------------------

scale_covid_covariates <- function(covid) {
  # use standardise_numeric() helper for convenience (center + scale)
  covid$education           <- standardise_numeric(covid$education)
  covid$poverty             <- standardise_numeric(covid$poverty)
  covid$pct_owner_occ       <- standardise_numeric(covid$pct_owner_occ)
  covid$pct_blk             <- standardise_numeric(covid$pct_blk)
  covid$hispanic            <- standardise_numeric(covid$hispanic)
  covid$prime_pecent        <- standardise_numeric(covid$prime_pecent)
  covid$mid_pecent          <- standardise_numeric(covid$mid_pecent)
  covid$older_pecent        <- standardise_numeric(covid$older_pecent)
  covid$obese               <- standardise_numeric(covid$obese)
  covid$smoke               <- standardise_numeric(covid$smoke)
  covid$popdensity          <- standardise_numeric(covid$popdensity)
  covid$medhouseholdincome  <- standardise_numeric(covid$medhouseholdincome)
  covid$medianhousevalue    <- standardise_numeric(covid$medianhousevalue)
  covid$mean_summer_temp    <- standardise_numeric(covid$mean_summer_temp)
  covid$mean_winter_temp    <- standardise_numeric(covid$mean_winter_temp)
  covid$mean_summer_rm      <- standardise_numeric(covid$mean_summer_rm)
  covid$mean_winter_rm      <- standardise_numeric(covid$mean_winter_rm)
  covid$beds                <- standardise_numeric(covid$beds)
  covid$date_since_social   <- standardise_numeric(covid$date_since_social)
  covid$date_since          <- standardise_numeric(covid$date_since)
  
  covid
}

# Design matrix X.cov as in the paper/code ----------------------------------

build_covid_design_matrix <- function(covid_scaled) {
  X_cov <- cbind(
    covid_scaled$popdensity,
    covid_scaled$poverty,
    covid_scaled$medianhousevalue,
    covid_scaled$medhouseholdincome,
    covid_scaled$pct_owner_occ,
    covid_scaled$education,
    covid_scaled$pct_blk,
    covid_scaled$hispanic,
    covid_scaled$older_pecent,
    covid_scaled$prime_pecent,
    covid_scaled$mid_pecent,
    covid_scaled$date_since_social,
    covid_scaled$date_since,
    covid_scaled$beds,
    covid_scaled$obese,
    covid_scaled$smoke,
    covid_scaled$mean_summer_temp,
    covid_scaled$mean_winter_temp,
    covid_scaled$mean_summer_rm,
    covid_scaled$mean_winter_rm
  )
  
  colnames(X_cov) <- c(
    "popdensity", "poverty", "medianhousevalue",
    "medhouseholdincome", "pct_owner_occ", "education",
    "pct_blk", "hispanic", "older_pecent", "prime_pecent", "mid_pecent",
    "date_since_social", "date_since", "beds", "obese", "smoke",
    "mean_summer_temp", "mean_winter_temp", "mean_summer_rm", "mean_winter_rm"
  )
  
  X_cov
}

# Main preparation function -------------------------------------------------

prepare_covid_us <- function(covid_raw, adj_matrix) {
  
  # 1. Scale covariates as in the Guan script
  covid_scaled <- scale_covid_covariates(covid_raw)
  
  # 2. Population and scaled population (scale with no centering)
  pop         <- covid_scaled$population
  pop_scaled  <- scale(pop, center = FALSE)   # matches original code
  pop_scaled  <- as.numeric(pop_scaled)
  
  # 3. Response and reduced dataset indicator (confirmed >= 10)
  deaths <- covid_scaled$Deaths
  ind    <- covid_scaled$Confirmed >= 10
  
  y_na <- deaths
  y_na[!ind] <- NA
  
  pop_scaled_na <- pop_scaled
  pop_scaled_na[!ind] <- NA
  
  # 4. Design matrix X.cov
  X_cov <- build_covid_design_matrix(covid_scaled)
  
  list(
    covid          = covid_scaled,     # full scaled dataframe
    adj_matrix     = adj_matrix,       # adjacency matrix (counties)
    pop            = pop,
    pop_scaled     = pop_scaled,
    deaths         = deaths,
    deaths_na      = y_na,             # y.na in original code
    pop_scaled_na  = pop_scaled_na,    # pop.scaled.na in original code
    ind_reduced    = ind,              # logical index (Confirmed >= 10)
    X_cov          = X_cov             # design matrix used in the paper
  )
}

# Builder: fetch + prepare + return -----------------------------------------

build_covid_us <- function(
    adj_path  = "data-raw/county_neighborhood_matrix.txt",
    data_path = "data-raw/covid_data2.txt"
) {
  raw <- fetch_covid_us_raw(adj_path = adj_path, data_path = data_path)
  prepare_covid_us(raw$covid, raw$adj_matrix)
}

