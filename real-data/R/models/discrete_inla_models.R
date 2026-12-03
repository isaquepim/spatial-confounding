# discrete_inla_models.R ----------------------------------------------------
# INLA-based models for areal Poisson data:
#   - BYM / ICAR
#   - SPOCK + Besag
# --------------------------------------------------------------------------- #

fit_model_bym <- function(df_data,
                          E,
                          W,
                          outcome   = "Y",
                          covariate = "X",
                          prior_sd = 1,
                          prior_tail_probability = 0.01,
                          num_threads = "1:1") {

  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("Package 'INLA' is required for the BYM model.")
  }

  if (!is.data.frame(df_data) || !all(c(outcome, covariate) %in% names(df_data))) {
    stop("BYM outcome and covariate must be present in `df_data`.", call. = FALSE)
  }
  n <- nrow(df_data)
  if (!is.numeric(E) || length(E) != n || any(!is.finite(E)) || any(E <= 0)) {
    stop("BYM expected counts must be finite, positive, and aligned with the data.")
  }
  if (!is.matrix(W) || !identical(dim(W), c(n, n)) || any(!is.finite(W)) ||
      !isTRUE(all.equal(W, t(W), tolerance = 0)) || any(diag(W) != 0) ||
      any(!W %in% c(0, 1))) {
    stop("BYM adjacency must be a finite symmetric binary n-by-n matrix with zero diagonal.")
  }
  if (!is.numeric(prior_sd) || length(prior_sd) != 1L || !is.finite(prior_sd) ||
      prior_sd <= 0 || !is.numeric(prior_tail_probability) ||
      length(prior_tail_probability) != 1L || !is.finite(prior_tail_probability) ||
      prior_tail_probability <= 0 || prior_tail_probability >= 1) {
    stop("BYM PC-prior scale and tail probability are invalid.")
  }

  df_data$ID_region <- seq_len(n)
  df_data$E_bym <- E
  pc_precision <- list(
    prior = "pc.prec",
    param = c(prior_sd, prior_tail_probability)
  )

  f <- stats::as.formula(
    sprintf(paste0(
      "%s ~ offset(log(E_bym)) + %s + ",
      "f(ID_region, model = 'bym', graph = W, constr = TRUE, ",
      "scale.model = TRUE, adjust.for.con.comp = TRUE, ",
      "hyper = list(prec.unstruct = pc_precision, prec.spatial = pc_precision))"
    ),
            outcome, covariate)
  )
  started <- proc.time()[["elapsed"]]
  model <- INLA::inla(
    f,
    family = "poisson",
    data   = df_data,
    control.predictor = list(compute = TRUE),
    num.threads = num_threads
  )
  runtime_seconds <- proc.time()[["elapsed"]] - started
  if (!isTRUE(model$ok)) stop("INLA reported an unsuccessful BYM fit.")
  coefficient_summary <- model$summary.fixed[covariate, , drop = FALSE]
  required_summaries <- c("0.025quant", "0.5quant", "0.975quant")
  if (nrow(coefficient_summary) != 1L ||
      !all(required_summaries %in% colnames(coefficient_summary)) ||
      any(!is.finite(as.numeric(coefficient_summary[1L, required_summaries])))) {
    stop("INLA did not return finite BYM coefficient summaries.")
  }

  list(
    name = "BYM",
    fit  = model,
    beta = coefficient_summary[1L, "0.5quant"],
    q025 = coefficient_summary[1L, "0.025quant"],
    q975 = coefficient_summary[1L, "0.975quant"],
    status = "ok",
    diagnostics = list(
      inla_ok = model$ok,
      mode_status = model$mode$status,
      runtime_seconds = runtime_seconds
    ),
    specification = list(
      latent_model = "bym",
      graph_scaled = TRUE,
      sum_to_zero = TRUE,
      adjust_for_connected_components = TRUE,
      precision_prior = list(
        prior = "pc.prec", u = prior_sd,
        alpha = prior_tail_probability,
        interpretation = "Pr(standard deviation > u) = alpha"
      ),
      interval_type = "INLA equal-tail posterior credible interval",
      num_threads = num_threads,
      package_version = as.character(utils::packageVersion("INLA"))
    )
  )
}

.spock_scalar_text <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(trimws(x))) {
    stop(sprintf("`%s` must be one non-empty character value.", name))
  }
  trimws(x)
}

.spock_graph_path <- function(dataset_id, settings_hash, graph_dir = tempdir()) {
  dataset_id <- .spock_scalar_text(dataset_id, "dataset_id")
  graph_dir <- .spock_scalar_text(graph_dir, "graph_dir")
  if (!dir.exists(graph_dir) && !dir.create(graph_dir, recursive = TRUE)) {
    stop("Could not create the SPOCK graph directory: ", graph_dir)
  }
  graph_dir <- normalizePath(graph_dir, mustWork = TRUE)
  dataset_slug <- gsub("[^A-Za-z0-9_-]+", "-", dataset_id)
  path <- tempfile(
    pattern = sprintf("spock-%s-%s-", dataset_slug, substr(settings_hash, 1L, 12L)),
    tmpdir = graph_dir,
    fileext = ".graph"
  )
  if (file.exists(path)) {
    stop("Internal error: the newly allocated SPOCK graph path already exists.")
  }
  path
}

.spock_geometry_contract <- function(df_data, coordinate_units) {
  coordinate_units <- .spock_scalar_text(coordinate_units, "coordinate_units")
  if (!requireNamespace("sf", quietly = TRUE)) {
    stop("Package 'sf' is required to validate SPOCK geometry and CRS.")
  }
  if (!inherits(df_data, "sf")) {
    stop("SPOCK requires `df_data` to be an sf polygon object.")
  }
  geometry_types <- unique(as.character(sf::st_geometry_type(df_data)))
  if (!all(geometry_types %in% c("POLYGON", "MULTIPOLYGON"))) {
    stop("SPOCK requires polygon or multipolygon areal geometry.")
  }
  if (any(sf::st_is_empty(df_data))) {
    stop("SPOCK geometry must not contain empty features.")
  }
  crs <- sf::st_crs(df_data)
  if (is.na(crs)) {
    stop("SPOCK requires an explicitly defined projected CRS; the geometry CRS is missing.")
  }
  is_longlat <- sf::st_is_longlat(df_data)
  if (is.na(is_longlat) || isTRUE(is_longlat)) {
    stop("SPOCK requires a projected CRS; longitude/latitude centroid distances are not accepted.")
  }
  crs_units <- crs$units_gdal
  if (is.null(crs_units) || is.na(crs_units) || !nzchar(crs_units)) {
    stop("The projected CRS does not declare coordinate units.")
  }
  if (!identical(tolower(trimws(crs_units)), tolower(coordinate_units))) {
    stop(sprintf(
      "Declared `coordinate_units` ('%s') do not match the projected CRS units ('%s').",
      coordinate_units, crs_units
    ))
  }

  centroid_coordinates <- suppressWarnings(
    sf::st_coordinates(sf::st_centroid(sf::st_geometry(df_data)))
  )
  if (!is.matrix(centroid_coordinates) || nrow(centroid_coordinates) != nrow(df_data) ||
      ncol(centroid_coordinates) != 2L || any(!is.finite(centroid_coordinates))) {
    stop("SPOCK centroids must yield exactly two finite projected coordinates per area.")
  }

  list(
    crs_input = crs$input,
    crs_wkt = crs$wkt,
    crs_epsg = crs$epsg,
    coordinate_units = crs_units,
    centroid_coordinates = unname(centroid_coordinates)
  )
}

build_spock_graph <- function(df_data,
                              W,
                              dataset_id,
                              canonical_ids,
                              coordinate_units,
                              covariate = "X",
                              graph_dir = tempdir()) {
  for (package in c("RASCO", "spdep", "sp", "sf")) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop(sprintf("Package '%s' is required to construct the SPOCK graph.", package))
    }
  }
  if (!exists("validate_spatial_graph", mode = "function") ||
      !exists("compare_spatial_graphs", mode = "function")) {
    stop("Source 'R/models/spatial_diagnostics.R' before constructing a SPOCK graph.")
  }
  dataset_id <- .spock_scalar_text(dataset_id, "dataset_id")
  if (!is.character(canonical_ids) || length(canonical_ids) != nrow(df_data) ||
      anyNA(canonical_ids) || any(!nzchar(canonical_ids)) || anyDuplicated(canonical_ids)) {
    stop("`canonical_ids` must contain one unique, non-missing character ID per area.")
  }
  if (!covariate %in% names(df_data)) {
    stop("SPOCK covariate not found in `df_data`: ", covariate)
  }
  exposure <- df_data[[covariate]]
  if (!is.numeric(exposure) || length(exposure) != nrow(df_data) || any(!is.finite(exposure))) {
    stop("The SPOCK covariate must be a finite numeric vector with one value per area.")
  }

  original_graph <- validate_spatial_graph(
    W, canonical_ids, require_binary = TRUE, require_named_order = TRUE
  )
  geometry <- .spock_geometry_contract(df_data, coordinate_units)
  X_spock <- cbind(`(Intercept)` = 1, exposure = as.numeric(exposure))
  if (qr(X_spock)$rank != ncol(X_spock)) {
    stop("The SPOCK intercept/exposure design matrix is rank deficient.")
  }

  geometry_nb <- spdep::poly2nb(df_data, row.names = canonical_ids)
  geometry_W <- spdep::nb2mat(geometry_nb, style = "B", zero.policy = TRUE)
  dimnames(geometry_W) <- list(canonical_ids, canonical_ids)
  geometry_comparison <- compare_spatial_graphs(
    original_graph$W, geometry_W, canonical_ids, canonical_ids
  )
  if (!geometry_comparison$identical_weights) {
    stop("The supplied graph does not match the polygon-neighbor graph used by SPOCK.")
  }

  spatial_obj <- methods::as(df_data, "Spatial")
  rasco_centroids <- unname(sp::coordinates(spatial_obj))
  if (!is.matrix(rasco_centroids) || nrow(rasco_centroids) != nrow(df_data) ||
      ncol(rasco_centroids) != 2L || any(!is.finite(rasco_centroids))) {
    stop("The coordinates supplied to RASCO must be a finite two-column centroid matrix.")
  }
  geometry$centroid_coordinates <- rasco_centroids
  projected_nb <- RASCO::spock(X_spock, spatial_obj)
  projected_W <- spdep::nb2mat(projected_nb, style = "B", zero.policy = TRUE)
  dimnames(projected_W) <- list(canonical_ids, canonical_ids)
  projected_graph <- validate_spatial_graph(
    projected_W, canonical_ids, require_binary = TRUE, require_named_order = TRUE
  )
  graph_comparison <- compare_spatial_graphs(
    original_graph$W, projected_graph$W, canonical_ids, canonical_ids
  )

  design_qr <- qr(X_spock)
  projected_centroids <- apply(
    geometry$centroid_coordinates,
    2L,
    function(coordinate) qr.resid(design_qr, coordinate)
  )
  projected_centroids <- matrix(
    projected_centroids,
    nrow = nrow(geometry$centroid_coordinates),
    ncol = ncol(geometry$centroid_coordinates)
  )
  # Prespecified graph-construction sensitivity: construct a symmetrized
  # 4-nearest-neighbour graph from the projected centroids.  RASCO remains the
  # primary SPOCK graph; the sensitivity is fitted separately and is never
  # silently substituted for the package-generated graph.
  projected_centroid_4nn <- symmetrized_knn_graph(
    projected_centroids, canonical_ids, k = 4L
  )
  centroid_4nn_comparison <- compare_spatial_graphs(
    original_graph$W, projected_centroid_4nn$W, canonical_ids, canonical_ids
  )
  projection_diagnostics <- list(
    design_rank = qr(X_spock)$rank,
    max_absolute_design_inner_product = max(abs(crossprod(X_spock, projected_centroids))),
    original_centroid_hash = .spconf_object_md5(list(
      ids = canonical_ids, coordinates = geometry$centroid_coordinates
    )),
    projected_centroid_hash = .spconf_object_md5(list(
      ids = canonical_ids, coordinates = projected_centroids
    )),
    projected_centroid_4nn = list(
      graph_hash = projected_centroid_4nn$graph_hash,
      graph_hash_algorithm = projected_centroid_4nn$hash_algorithm,
      graph_hash_input = projected_centroid_4nn$hash_input,
      coordinate_hash = projected_centroid_4nn$construction$coordinate_hash,
      n_edges = projected_centroid_4nn$n_edges,
      n_components = projected_centroid_4nn$n_components,
      n_islands = projected_centroid_4nn$n_islands,
      comparison = centroid_4nn_comparison,
      formulas = projected_centroid_4nn$formulas,
      sensitivity_status = "prespecified_refit_by_fit_model_spock"
    )
  )

  settings_hash <- .spconf_object_md5(list(
    dataset_id = dataset_id,
    canonical_ids = canonical_ids,
    original_graph_hash = original_graph$graph_hash,
    design = X_spock,
    centroid_coordinates = geometry$centroid_coordinates,
    crs_wkt = geometry$crs_wkt,
    coordinate_units = geometry$coordinate_units,
    rasco_version = as.character(utils::packageVersion("RASCO")),
    spdep_version = as.character(utils::packageVersion("spdep"))
  ))
  graph_file <- .spock_graph_path(dataset_id, settings_hash, graph_dir)
  spdep::nb2INLA(graph_file, projected_nb)
  if (!file.exists(graph_file) || is.na(file.info(graph_file)$size) ||
      file.info(graph_file)$size <= 0) {
    stop("SPOCK graph serialization did not create a non-empty graph file.")
  }

  provenance <- list(
    dataset_id = dataset_id,
    canonical_ids = canonical_ids,
    canonical_id_hash = .spconf_object_md5(canonical_ids),
    settings_hash = settings_hash,
    original_graph_hash = original_graph$graph_hash,
    projected_graph_hash = projected_graph$graph_hash,
    projected_centroid_4nn_graph_hash = projected_centroid_4nn$graph_hash,
    projected_centroid_4nn_coordinate_hash =
      projected_centroid_4nn$construction$coordinate_hash,
    graph_file = normalizePath(graph_file, mustWork = TRUE),
    graph_file_hash = unname(tools::md5sum(graph_file)),
    graph_hash_algorithm = projected_graph$hash_algorithm,
    graph_hash_input = projected_graph$hash_input,
    graph_diagnostic_formulas = spconf_graph_diagnostic_formulas(),
    crs_input = geometry$crs_input,
    crs_wkt = geometry$crs_wkt,
    crs_epsg = geometry$crs_epsg,
    coordinate_units = geometry$coordinate_units,
    package_versions = c(
      RASCO = as.character(utils::packageVersion("RASCO")),
      spdep = as.character(utils::packageVersion("spdep"))
    )
  )

  list(
    nb = projected_nb,
    W = projected_graph$W,
    graph_file = provenance$graph_file,
    provenance = provenance,
    diagnostics = list(
      original = original_graph,
      projected = projected_graph,
      original_vs_projected = graph_comparison,
      original_vs_projected_centroid_4nn = centroid_4nn_comparison,
      projected_centroid_4nn = projected_centroid_4nn,
      supplied_vs_geometry = geometry_comparison,
      projection = projection_diagnostics
    ),
    projected_centroids = projected_centroids
  )
}

# Fit one INLA Besag model from an already serialized graph.  Keeping this
# helper separate lets the primary RASCO graph and the prespecified projected-
# centroid 4-NN sensitivity share exactly the same likelihood, offset, and
# fixed-effect extraction rule.
.spock_fit_inla_graph <- function(df_data, E, outcome, covariate, graph_file,
                                  num_threads = "1:1") {
  graph_file <- .spock_scalar_text(graph_file, "graph_file")
  df_data <- as.data.frame(df_data)
  df_data$ID_region <- seq_len(nrow(df_data))
  df_data$E_spock <- E
  graph_path_expression <- paste(deparse(graph_file), collapse = "")
  formula <- stats::as.formula(sprintf(
    "%s ~ offset(log(E_spock)) + %s + f(ID_region, model = 'besag', graph = %s)",
    outcome, covariate, graph_path_expression
  ))
  model <- INLA::inla(
    formula,
    family = "poisson",
    data = df_data,
    control.predictor = list(compute = TRUE),
    num.threads = num_threads
  )
  if (!isTRUE(model$ok)) {
    stop("INLA reported an unsuccessful SPOCK fit.")
  }
  coefficient_summary <- model$summary.fixed[covariate, , drop = FALSE]
  required_summaries <- c("0.025quant", "0.5quant", "0.975quant")
  if (nrow(coefficient_summary) != 1L ||
      !all(required_summaries %in% colnames(coefficient_summary)) ||
      any(!is.finite(as.numeric(coefficient_summary[1L, required_summaries])))) {
    stop("INLA did not return finite SPOCK coefficient summaries.")
  }
  list(
    fit = model,
    beta = coefficient_summary[1L, "0.5quant"],
    q025 = coefficient_summary[1L, "0.025quant"],
    q975 = coefficient_summary[1L, "0.975quant"],
    interval_type = "credible_approx_marginal",
    interval_method = "INLA marginal quantiles"
  )
}

fit_model_spock <- function(df_data,
                            E,
                            W,
                            dataset_id,
                            canonical_ids,
                            coordinate_units,
                            outcome = "Y",
                            covariate = "X",
                            graph_dir = tempdir(),
                            fit_4nn_sensitivity = TRUE) {
  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("Package 'INLA' is required for the SPOCK model.")
  }
  if (!outcome %in% names(df_data)) stop("SPOCK outcome not found: ", outcome)
  if (!is.numeric(E) || length(E) != nrow(df_data) || any(!is.finite(E)) || any(E <= 0)) {
    stop("`E` must contain one finite positive expected count per area.")
  }

  graph <- build_spock_graph(
    df_data = df_data,
    W = W,
    dataset_id = dataset_id,
    canonical_ids = canonical_ids,
    coordinate_units = coordinate_units,
    covariate = covariate,
    graph_dir = graph_dir
  )
  # Keep the one-thread policy explicit in the top-level fitter as well as in
  # the shared helper; this is part of the reproducibility contract.
  spock_thread_control <- list(num.threads = "1:1")
  primary_fit <- .spock_fit_inla_graph(
    df_data, E, outcome, covariate, graph$graph_file,
    num_threads = spock_thread_control$num.threads
  )

  sensitivity <- NULL
  if (isTRUE(fit_4nn_sensitivity)) {
    knn_graph <- graph$diagnostics$projected_centroid_4nn
    knn_nb <- spdep::mat2listw(
      knn_graph$W, row.names = canonical_ids, style = "B", zero.policy = TRUE
    )$neighbours
    knn_file <- file.path(
      graph_dir,
      sprintf("spock-%s-projected-centroid-4nn-%s.graph",
              gsub("[^A-Za-z0-9_.-]", "-", dataset_id),
              substr(knn_graph$graph_hash, 1L, 12L))
    )
    spdep::nb2INLA(knn_file, knn_nb)
    if (!file.exists(knn_file) || is.na(file.info(knn_file)$size) ||
        file.info(knn_file)$size <= 0) {
      stop("Projected-centroid 4-NN graph serialization did not create a non-empty graph file.")
    }
    sensitivity_fit <- .spock_fit_inla_graph(
      df_data, E, outcome, covariate, knn_file,
      num_threads = spock_thread_control$num.threads
    )
    sensitivity <- list(
      fit = sensitivity_fit$fit,
      beta = sensitivity_fit$beta,
      q025 = sensitivity_fit$q025,
      q975 = sensitivity_fit$q975,
      interval_type = sensitivity_fit$interval_type,
      interval_method = sensitivity_fit$interval_method,
      graph = knn_graph,
      graph_file = normalizePath(knn_file, mustWork = TRUE),
      graph_file_hash = unname(tools::md5sum(knn_file)),
      status = "ok"
    )
  }

  list(
    name = "SPOCK",
    fit = primary_fit$fit,
    graph = graph,
    computation = list(
      backend = "INLA",
      package_version = as.character(utils::packageVersion("INLA")),
      num_threads = "1:1"
    ),
    beta = primary_fit$beta,
    q025 = primary_fit$q025,
    q975 = primary_fit$q975,
    sensitivity = sensitivity
  )
}
