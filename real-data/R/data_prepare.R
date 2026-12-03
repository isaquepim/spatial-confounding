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

if (!exists("validate_spconf_dataset", mode = "function")) {
  stop("Source 'R/data_contract.R' before 'R/data_prepare.R'.", call. = FALSE)
}

# ---- Generic helpers ------------------------------------------------------- #

# Build binary adjacency matrix W from an sf/sp object
build_binary_adjacency <- function(sf_obj,
                                   ids         = NULL,
                                   style       = "B",
                                   zero.policy = TRUE) {
  if (!requireNamespace("spdep", quietly = TRUE)) {
    stop("Package 'spdep' is required to build adjacency matrices.")
  }
  nb <- spdep::poly2nb(sf_obj)
  W <- spdep::nb2mat(nb, style = style, zero.policy = zero.policy)
  canonical_ids <- ids
  if (is.null(canonical_ids)) canonical_ids <- attr(nb, "region.id")
  if (is.null(canonical_ids)) canonical_ids <- rownames(W)
  if (is.null(canonical_ids) || length(canonical_ids) != nrow(W)) {
    stop("The polygon neighbor object did not provide canonical region IDs.")
  }
  dimnames(W) <- list(canonical_ids, canonical_ids)
  W
}

# Compute centroid coordinates for polygons only after CRS safety is explicit.
compute_centroid_coords <- function(sf_obj, target_crs = NULL) {
  if (!requireNamespace("sf", quietly = TRUE)) {
    stop("Package 'sf' is required to compute centroids.")
  }
  crs <- suppressWarnings(sf::st_crs(sf_obj))
  if (is.na(crs)) {
    stop("Centroid coordinates require a known CRS; the source CRS is missing.",
         call. = FALSE)
  }
  if (!is.null(target_crs)) sf_obj <- sf::st_transform(sf_obj, target_crs)
  if (isTRUE(sf::st_is_longlat(sf_obj))) {
    stop("Planar centroid coordinates require an explicit projected 'target_crs'.",
         call. = FALSE)
  }
  suppressWarnings(sf::st_coordinates(sf::st_centroid(sf_obj)))
}

# Resolve the legacy map encodings used by the four areal illustrations into
# explicit projected analysis geometries.  This leaves the canonical source
# objects untouched: callers receive a transformed copy with a provenance
# record attached.  Bounding-box checks prevent an unrelated or already
# transformed object from being silently assigned one of these CRSs.
prepare_areal_analysis_geometry <- function(sf_obj, dataset_id) {
  if (!requireNamespace("sf", quietly = TRUE) || !inherits(sf_obj, "sf")) {
    stop("Areal analysis geometry must be supplied as an sf object.", call. = FALSE)
  }
  if (!is.character(dataset_id) || length(dataset_id) != 1L || is.na(dataset_id)) {
    stop("`dataset_id` must be one non-missing character value.", call. = FALSE)
  }

  source_bbox <- unname(sf::st_bbox(sf_obj))
  within_bbox <- function(reference, tolerance) {
    length(source_bbox) == 4L && all(abs(source_bbox - reference) <= tolerance)
  }
  provenance <- switch(
    dataset_id,
    scotland = {
      # SpatialEpi inherited the original Scotland polygon coordinates in
      # British National Grid kilometres, but attached an invalid UTM-zone-0
      # metre CRS during the sp-to-sf conversion. Restore metres and EPSG:27700.
      if (!within_bbox(c(62.030, 530.297, 467.563, 1218.578), 0.01)) {
        stop("Scotland source geometry does not match the audited BNG-kilometre encoding.")
      }
      sf::st_geometry(sf_obj) <- sf::st_geometry(sf_obj) * 1000
      sf_obj <- sf::st_set_crs(sf_obj, 27700)
      list(source_interpretation = "British National Grid kilometres",
           operation = "multiply coordinates by 1000 and assign EPSG:27700",
           analysis_epsg = 27700L)
    },
    slovenia = {
      # The municipality geometry is encoded in the legacy national grid; its
      # exact coordinate domain is the EPSG area of use for EPSG:3912.
      if (!within_bbox(c(375209.19, 30853.18, 624065.31, 193270.41), 1)) {
        stop("Slovenia source geometry does not match the audited national-grid encoding.")
      }
      sf_obj <- sf::st_set_crs(sf_obj, 3912)
      list(source_interpretation = "MGI 1901 / Slovene National Grid metres",
           operation = "assign EPSG:3912",
           analysis_epsg = 3912L)
    },
    pennsylvania = {
      if (!identical(sf::st_crs(sf_obj)$epsg, 4326L) ||
          !within_bbox(c(-80.53494, 39.72316, -74.72516, 42.26137), 0.01)) {
        stop("Pennsylvania source geometry does not match the audited EPSG:4326 encoding.")
      }
      sf_obj <- sf::st_transform(sf_obj, 5070)
      list(source_interpretation = "WGS 84 longitude/latitude",
           operation = "transform EPSG:4326 to NAD83 / Conus Albers (EPSG:5070)",
           analysis_epsg = 5070L)
    },
    dowry = {
      # The source has no CRS tag, but its bounds coincide with the official
      # EPSG:7775 area of use for Uttar Pradesh and are longitude/latitude.
      if (!is.na(sf::st_crs(sf_obj)) ||
          !within_bbox(c(77.09624, 23.87194, 84.63887, 30.40758), 0.01)) {
        stop("Dowry source geometry does not match the audited Uttar Pradesh encoding.")
      }
      sf_obj <- sf::st_set_crs(sf_obj, 4326)
      sf_obj <- sf::st_transform(sf_obj, 7775)
      list(source_interpretation = "WGS 84 longitude/latitude reconstructed from source bounds",
           operation = "assign EPSG:4326 and transform to WGS 84 / Uttar Pradesh (EPSG:7775)",
           analysis_epsg = 7775L)
    },
    stop("No audited areal analysis CRS policy exists for dataset: ", dataset_id)
  )

  crs <- sf::st_crs(sf_obj)
  if (is.na(crs) || isTRUE(sf::st_is_longlat(sf_obj)) ||
      !identical(tolower(crs$units_gdal), "metre")) {
    stop("The resolved areal analysis geometry is not a projected metre CRS.")
  }
  attr(sf_obj, "analysis_geometry_provenance") <- c(
    list(dataset_id = dataset_id, source_bbox = source_bbox), provenance
  )
  sf_obj
}

# Simple numeric standardisation helper (center & scale)
standardise_numeric <- function(x) {
  .spconf_standardize(x, "x")$values
}

.spconf_package_source <- function(package, object) {
  list(
    type = "R package dataset",
    package = package,
    package_version = as.character(utils::packageVersion(package)),
    object = object
  )
}

.spconf_local_source <- function(path, object) {
  .spconf_require_package("digest", "hash local source files")
  list(
    type = "local source file",
    path = path,
    file_hash = digest::digest(file = path, algo = "sha256", serialize = FALSE),
    object = object
  )
}

.spconf_attach_graph <- function(df_data, dataset_id) {
  ids <- df_data$observation_id
  graph <- .spconf_graph_contract(
    build_binary_adjacency(df_data, ids = ids), ids, dataset_id
  )
  graph
}

# ---- Dataset-specific preparation functions -------------------------------- #

# 1) Scotland lip cancer (Clayton, 1993) -------------------------------------

# scotland_sf is the polygon sf object returned by fetch_scotland_raw()
prepare_scotland_lip_cancer <- function(scotland_sf) {
  ids <- .spconf_validate_ids(scotland_sf$county.names, nrow(scotland_sf),
                              "scotland")
  .spconf_validate_integer_counts(scotland_sf$cases, "Scotland cases")
  .spconf_validate_offset(scotland_sf$expected, "Scotland expected counts")
  exposure <- .spconf_standardize(scotland_sf$AFF, "AFF")
  df_data <- scotland_sf[, "geometry", drop = FALSE]
  df_data$observation_id <- ids
  df_data$Y <- scotland_sf$cases
  df_data$E <- scotland_sf$expected
  df_data$X_raw <- scotland_sf$AFF
  df_data$X <- exposure$values
  df_data <- df_data[, c("observation_id", "Y", "E", "X_raw", "X", "geometry")]
  graph <- .spconf_attach_graph(df_data, "scotland")
  metadata <- .spconf_data_metadata(
    "scotland", .spconf_package_source("SpatialEpi", "scotland_sf"),
    "areal", ids,
    .spconf_sha256(sf::st_drop_geometry(df_data[, c("observation_id", "Y", "E", "X_raw")])),
    list(X = exposure$metadata),
    list(crs = .spconf_sf_metadata(df_data), graph = graph$metadata),
    list(outcome = "Y", offset = "E", exposure_raw = "X_raw",
         exposure_analysis = "X")
  )
  result <- list(df_data = df_data, W = graph$W, metadata = metadata)
  validate_spconf_dataset(result)
  result
}

# Convenience wrapper: fetch + prepare in one step
build_scotland_lip_cancer <- function() {
  raw <- fetch_scotland_raw()
  prepare_scotland_lip_cancer(raw$scotland)
}

# 2) Slovenia stomach cancer (Reich et al., 2006) ----------------------------

# 'slovenia' is the raw object returned by fetch_slovenia_raw()
prepare_slovenia_stomach_cancer <- function(slovenia) {
  ids <- .spconf_validate_ids(sprintf("SI-%03d", slovenia$OB_ID),
                              nrow(slovenia), "slovenia")
  .spconf_validate_integer_counts(slovenia$O, "Slovenia observed counts")
  .spconf_validate_offset(slovenia$E, "Slovenia expected counts")
  exposure <- .spconf_standardize(slovenia$SEc, "SEc")
  df_data <- slovenia[, "geometry", drop = FALSE]
  df_data$observation_id <- ids
  df_data$Y <- slovenia$O
  df_data$E <- slovenia$E
  df_data$X_raw <- slovenia$SEc
  df_data$X <- exposure$values
  df_data <- df_data[, c("observation_id", "Y", "E", "X_raw", "X", "geometry")]
  graph <- .spconf_attach_graph(df_data, "slovenia")
  metadata <- .spconf_data_metadata(
    "slovenia", .spconf_package_source("RASCO", "slovenia"), "areal", ids,
    .spconf_sha256(sf::st_drop_geometry(df_data[, c("observation_id", "Y", "E", "X_raw")])),
    list(X = exposure$metadata),
    list(crs = .spconf_sf_metadata(df_data), graph = graph$metadata),
    list(outcome = "Y", offset = "E", exposure_raw = "X_raw",
         exposure_analysis = "X", source_region_id = "OB_ID")
  )
  result <- list(df_data = df_data, W = graph$W, metadata = metadata)
  validate_spconf_dataset(result)
  result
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

  .spconf_validate_trials(gambia$pos, rep.int(1, nrow(gambia)),
                          "Gambia individual positives", "individual trials")
  grouped <- dplyr::group_by(gambia, x, y)
  df_data <- dplyr::summarise(
      grouped,
      total    = dplyr::n(),
      positive = sum(pos),
      prev     = positive / total,
      netuse   = mean(netuse),
      green    = mean(green),
      .groups  = "drop"
  )
  df_data <- as.data.frame(df_data[order(df_data$x, df_data$y), ])
  ids <- sprintf("gambia_x%.6f_y%.6f", df_data$x, df_data$y)
  ids <- .spconf_validate_ids(ids, nrow(df_data), "gambia")
  .spconf_validate_trials(df_data$positive, df_data$total,
                          "Gambia positives", "Gambia village trials")

  netuse <- .spconf_standardize(df_data$netuse, "netuse")
  green <- .spconf_standardize(df_data$green, "green")
  x_scaled <- .spconf_standardize(df_data$x, "x")
  y_scaled <- .spconf_standardize(df_data$y, "y")
  names(df_data)[names(df_data) == "netuse"] <- "netuse_raw"
  names(df_data)[names(df_data) == "green"] <- "green_raw"
  df_data$observation_id <- ids
  df_data$netuse <- netuse$values
  df_data$green <- green$values
  df_data$x_scaled <- x_scaled$values
  df_data$y_scaled <- y_scaled$values
  df_data <- df_data[, c(
    "observation_id", "x", "y", "x_scaled", "y_scaled", "positive",
    "total", "prev", "netuse_raw", "green_raw", "netuse", "green"
  )]
  metadata <- .spconf_data_metadata(
    "gambia", .spconf_package_source("geoR", "gambia"),
    "point_referenced_aggregated", ids,
    .spconf_sha256(df_data[, c("observation_id", "x", "y", "positive", "total",
                               "netuse_raw", "green_raw")]),
    list(netuse = netuse$metadata, green = green$metadata,
         x = x_scaled$metadata, y = y_scaled$metadata),
    list(coordinates = .spconf_unknown_coordinate_metadata(paste(
      "The geoR source supplies projected-looking x/y values but no CRS metadata;",
      "no CRS or distance unit is assumed."
    ))),
    list(outcome_successes = "positive", trials = "total",
         prevalence_display_only = "prev",
         exposures_raw = c("netuse_raw", "green_raw"),
         exposures_analysis = c("netuse", "green"),
         coordinates_raw = c("x", "y"),
         coordinates_analysis = c("x_scaled", "y_scaled"))
  )
  result <- list(df_data = df_data, metadata = metadata)
  validate_spconf_dataset(result)
  result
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

  required_strata <- c("county", "race", "gender", "age", "population", "cases")
  if (!all(required_strata %in% names(pennLC$data))) {
    stop("PennLC strata data do not contain the required columns.", call. = FALSE)
  }
  strata <- pennLC$data[order(
    pennLC$data$county, pennLC$data$race, pennLC$data$gender, pennLC$data$age
  ), required_strata]
  strata_count <- table(strata$county)
  if (any(strata_count != 16L)) {
    stop("Every Pennsylvania county must contain exactly 16 race/gender/age strata.",
         call. = FALSE)
  }
  county_order <- unique(enc2utf8(as.character(strata$county)))
  E_in_county_order <- SpatialEpi::expected(
    population = strata$population,
    cases      = strata$cases,
    # 2 races, 2 genders, 4 age groups (2×2×4 = 16)
    n.strata   = 16
  )
  if (length(E_in_county_order) != length(county_order)) {
    stop("Pennsylvania expected counts do not match the county order.",
         call. = FALSE)
  }
  names(E_in_county_order) <- county_order

  source_county <- enc2utf8(as.character(pennLC_sf$county))
  geometry_index <- match(county_order, source_county)
  if (anyNA(geometry_index)) {
    stop("Pennsylvania county strata and geometry names do not match.", call. = FALSE)
  }
  df_data <- pennLC_sf[geometry_index, "geometry", drop = FALSE]
  cases_by_county <- rowsum(pennLC_sf$cases, source_county, reorder = FALSE)
  smoking_by_county <- tapply(pennLC_sf$smoking, source_county, function(x) {
    if (anyNA(x) || length(unique(x)) != 1L) {
      stop("Pennsylvania smoking prevalence must be constant within county.",
           call. = FALSE)
    }
    x[[1L]]
  })
  ids <- .spconf_validate_ids(paste0("PA-", county_order),
                              length(county_order), "pennsylvania")
  Y <- as.numeric(cases_by_county[county_order, 1L])
  E <- unname(E_in_county_order[county_order])
  X_raw <- unname(smoking_by_county[county_order])
  .spconf_validate_integer_counts(Y, "Pennsylvania observed counts")
  .spconf_validate_offset(E, "Pennsylvania expected counts")
  exposure <- .spconf_standardize(X_raw, "smoking")
  df_data$observation_id <- ids
  df_data$county <- county_order
  df_data$Y <- Y
  df_data$E <- E
  df_data$X_raw <- X_raw
  df_data$X <- exposure$values
  df_data <- df_data[, c("observation_id", "county", "Y", "E", "X_raw", "X",
                         "geometry")]
  graph <- .spconf_attach_graph(df_data, "pennsylvania")
  metadata <- .spconf_data_metadata(
    "pennsylvania", .spconf_package_source("SpatialEpi", "pennLC/pennLC_sf"),
    "areal", ids,
    .spconf_sha256(sf::st_drop_geometry(df_data[, c("observation_id", "county", "Y",
                                                     "E", "X_raw")])),
    list(X = exposure$metadata),
    list(crs = .spconf_sf_metadata(df_data), graph = graph$metadata),
    list(outcome = "Y", offset = "E", exposure_raw = "X_raw",
         exposure_analysis = "X", source_region_id = "county",
         expected_count_order = county_order,
         expected_count_rule = "SpatialEpi::expected after county/race/gender/age ordering; 16 strata per county")
  )
  result <- list(df_data = df_data, W = graph$W, metadata = metadata)
  validate_spconf_dataset(result)
  result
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

  df_data <- dplyr::select(sids_sf, SID74, NWBIR74, BIR74)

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

  if (!identical(as.integer(carto@data$ID_area), as.integer(Data$ID.area))) {
    stop("Dowry geometry and tabular data are not in the same district-ID order.",
         call. = FALSE)
  }
  ids <- .spconf_validate_ids(sprintf("UP-%03d", Data$ID.area), nrow(Data),
                              "dowry")
  .spconf_validate_integer_counts(Data$O, "Dowry observed counts")
  .spconf_validate_offset(Data$E, "Dowry expected counts")
  exposure <- .spconf_standardize(Data$X1, "X1")
  df_data <- sf::st_as_sf(carto)[, "geometry", drop = FALSE]
  df_data$observation_id <- ids
  df_data$district <- enc2utf8(as.character(Data$dist))
  df_data$Y <- Data$O
  df_data$E <- Data$E
  df_data$X_raw <- Data$X1
  df_data$X <- exposure$values
  df_data <- df_data[, c("observation_id", "district", "Y", "E", "X_raw", "X",
                         "geometry")]
  graph <- .spconf_attach_graph(df_data, "dowry")
  metadata <- .spconf_data_metadata(
    "dowry", list(type = "local source file", object = "carto/Data"),
    "areal", ids,
    .spconf_sha256(sf::st_drop_geometry(df_data[, c("observation_id", "district", "Y",
                                                     "E", "X_raw")])),
    list(X = exposure$metadata),
    list(crs = .spconf_sf_metadata(df_data), graph = graph$metadata),
    list(outcome = "Y", offset = "E", exposure_raw = "X_raw",
         exposure_analysis = "X", source_region_id = "ID.area")
  )
  result <- list(df_data = df_data, W = graph$W, metadata = metadata)
  validate_spconf_dataset(result)
  result
}

build_dowry <- function(path = "data-raw/Dowry_death_2001.Rdata") {
  raw <- fetch_dowry_raw(path = path)
  result <- prepare_dowry(raw$carto, raw$Data)
  result$metadata$source <- .spconf_local_source(path, "carto/Data")
  result
}

# 7) Forestry defoliation ---------------------------------------------------

prepare_forestry <- function(dat) {
  required <- c("year", "x", "y", "ratio", "age", "tmin_may_yl0")
  if (!is.data.frame(dat) || !all(required %in% names(dat)) || anyNA(dat[, required])) {
    stop("Forestry data must contain complete year, coordinates, outcome, and exposures.",
         call. = FALSE)
  }
  source_rows <- rownames(dat)
  if (is.null(source_rows) || anyDuplicated(source_rows)) {
    stop("Forestry source row names are required as stable observation keys.",
         call. = FALSE)
  }
  ids <- .spconf_validate_ids(paste0("forestry-source-row-", source_rows),
                              nrow(dat), "forestry")
  age <- .spconf_standardize(dat$age, "age")
  temperature <- .spconf_standardize(dat$tmin_may_yl0, "tmin_may_yl0")
  x_scaled <- .spconf_standardize(dat$x, "x")
  y_scaled <- .spconf_standardize(dat$y, "y")
  df_data <- data.frame(
    observation_id = ids, year = dat$year, x = dat$x, y = dat$y,
    x_scaled = x_scaled$values, y_scaled = y_scaled$values,
    ratio = dat$ratio, age_raw = dat$age, tmin_may_yl0_raw = dat$tmin_may_yl0,
    age = age$values, tmin_may_yl0 = temperature$values,
    stringsAsFactors = FALSE
  )
  if (any(!is.finite(df_data$ratio))) {
    stop("Forestry outcome must be finite.", call. = FALSE)
  }
  metadata <- .spconf_data_metadata(
    "forestry", list(type = "local source file", object = "dat"),
    "point_referenced", ids,
    .spconf_sha256(df_data[, c("observation_id", "year", "x", "y", "ratio",
                               "age_raw", "tmin_may_yl0_raw")]),
    list(age = age$metadata, tmin_may_yl0 = temperature$metadata,
         x = x_scaled$metadata, y = y_scaled$metadata),
    list(coordinates = .spconf_unknown_coordinate_metadata(paste(
      "The local source supplies x/y values but no CRS metadata;",
      "no CRS or distance unit is assumed."
    ))),
    list(outcome = "ratio", exposures_raw = c("age_raw", "tmin_may_yl0_raw"),
         exposures_analysis = c("age", "tmin_may_yl0"),
         coordinates_raw = c("x", "y"),
         coordinates_analysis = c("x_scaled", "y_scaled"))
  )
  result <- list(df_data = df_data, metadata = metadata)
  validate_spconf_dataset(result)
  result
}

build_forestry <- function(path = "data-raw/defol_2013.Rdata") {
  result <- prepare_forestry(fetch_forestry_raw(path))
  result$metadata$source <- .spconf_local_source(path, "dat")
  result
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
