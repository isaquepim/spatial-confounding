# Canonical data, graph, scaling, and provenance contracts for the six
# empirical datasets selected for the Route A revision.

.spconf_require_package <- function(package, purpose) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop(sprintf("Package '%s' is required to %s.", package, purpose),
         call. = FALSE)
  }
}

.spconf_sha256 <- function(object) {
  .spconf_require_package("digest", "compute reproducible data hashes")
  digest::digest(object, algo = "sha256", serialize = TRUE,
                 serializeVersion = 2L)
}

.spconf_validate_ids <- function(ids, n, dataset_id) {
  ids <- enc2utf8(as.character(ids))
  if (length(ids) != n || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop(sprintf(
      "%s canonical IDs must be unique, non-missing, non-empty, and match the data rows.",
      dataset_id
    ), call. = FALSE)
  }
  ids
}

.spconf_validate_integer_counts <- function(x, name, tolerance = 1e-8) {
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)) || any(x < 0) ||
      any(abs(x - round(x)) > tolerance)) {
    stop(sprintf("'%s' must contain finite, nonnegative integer counts.", name),
         call. = FALSE)
  }
  invisible(TRUE)
}

.spconf_validate_trials <- function(successes, trials,
                                     successes_name = "successes",
                                     trials_name = "trials") {
  .spconf_validate_integer_counts(successes, successes_name)
  .spconf_validate_integer_counts(trials, trials_name)
  if (length(successes) != length(trials) || any(trials <= 0) ||
      any(successes > trials)) {
    stop(sprintf(
      "'%s' and '%s' must have equal length with 0 <= successes <= positive trials.",
      successes_name, trials_name
    ), call. = FALSE)
  }
  invisible(TRUE)
}

.spconf_validate_offset <- function(offset, name = "E") {
  if (!is.numeric(offset) || anyNA(offset) || any(!is.finite(offset)) ||
      any(offset <= 0)) {
    stop(sprintf("'%s' must contain finite, strictly positive offset values.", name),
         call. = FALSE)
  }
  invisible(TRUE)
}

.spconf_standardize <- function(x, variable) {
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x))) {
    stop(sprintf("'%s' must be finite numeric data before scaling.", variable),
         call. = FALSE)
  }
  center <- mean(x)
  scale <- stats::sd(x)
  if (!is.finite(scale) || scale <= 0) {
    stop(sprintf("'%s' has no usable sample standard deviation.", variable),
         call. = FALSE)
  }
  list(
    values = (x - center) / scale,
    metadata = list(
      source_variable = variable,
      transformation = "(x - sample mean) / sample standard deviation",
      center = unname(center),
      scale = unname(scale),
      divisor = "sample standard deviation (n - 1 denominator)"
    )
  )
}

.spconf_graph_contract <- function(W, ids, dataset_id) {
  W <- as.matrix(W)
  n <- length(ids)
  if (!is.numeric(W) || !identical(dim(W), c(n, n)) || anyNA(W) ||
      any(!is.finite(W)) || any(W < 0) || any(diag(W) != 0) ||
      !isTRUE(all.equal(W, t(W), tolerance = 0))) {
    stop(sprintf(
      "%s adjacency must be a finite, nonnegative, symmetric n-by-n matrix with zero diagonal.",
      dataset_id
    ), call. = FALSE)
  }
  W <- (W != 0) * 1
  storage.mode(W) <- "integer"
  dimnames(W) <- list(ids, ids)

  remaining <- seq_len(n)
  component <- integer(n)
  component_id <- 0L
  while (length(remaining)) {
    component_id <- component_id + 1L
    frontier <- remaining[[1L]]
    visited <- integer()
    while (length(frontier)) {
      node <- frontier[[1L]]
      frontier <- frontier[-1L]
      if (node %in% visited) next
      visited <- c(visited, node)
      neighbours <- which(W[node, ] != 0)
      frontier <- unique(c(frontier, setdiff(neighbours, visited)))
    }
    component[visited] <- component_id
    remaining <- setdiff(remaining, visited)
  }

  list(
    W = W,
    metadata = list(
      rule = "polygon contiguity from spdep::poly2nb; binary weights",
      id_order = ids,
      id_hash = .spconf_sha256(list(type = "character", values = ids)),
      graph_hash = .spconf_sha256(W),
      n_edges = as.integer(sum(W) / 2),
      n_components = component_id,
      component = stats::setNames(component, ids),
      islands = ids[rowSums(W) == 0]
    )
  )
}

.spconf_sf_metadata <- function(x) {
  .spconf_require_package("sf", "inspect polygon coordinate metadata")
  crs <- suppressWarnings(sf::st_crs(x))
  missing_crs <- is.na(crs)
  geographic <- if (missing_crs) NA else isTRUE(sf::st_is_longlat(x))
  list(
    crs_known = !missing_crs,
    crs_input = if (missing_crs) NA_character_ else crs$input,
    epsg = if (missing_crs || is.null(crs$epsg)) NA_integer_ else crs$epsg,
    coordinate_units = if (missing_crs || is.null(crs$units_gdal)) {
      NA_character_
    } else {
      crs$units_gdal
    },
    geographic = geographic,
    planar_distance_ready = isTRUE(!missing_crs && !geographic),
    distance_note = if (missing_crs) {
      "CRS is absent in the source object; no distance unit or projection is assumed."
    } else if (geographic) {
      "Source geometry is geographic; transform explicitly before planar distance operations."
    } else {
      "Source geometry is projected; coordinate units are recorded from sf metadata."
    }
  )
}

.spconf_unknown_coordinate_metadata <- function(note) {
  list(
    crs_known = FALSE,
    crs_input = NA_character_,
    epsg = NA_integer_,
    coordinate_units = NA_character_,
    geographic = NA,
    planar_distance_ready = FALSE,
    distance_note = note
  )
}

.spconf_data_metadata <- function(dataset_id, source, support, ids, data_hash,
                                   scaling, spatial, variables) {
  list(
    schema_version = "1.0.0",
    dataset_id = dataset_id,
    source = source,
    support = support,
    id_column = "observation_id",
    id_order = ids,
    id_hash = .spconf_sha256(list(type = "character", values = ids)),
    data_hash = data_hash,
    n_observations = length(ids),
    variables = variables,
    scaling = scaling,
    spatial = spatial
  )
}

validate_spconf_dataset <- function(x) {
  required <- c("df_data", "metadata")
  if (!is.list(x) || !all(required %in% names(x))) {
    stop("A prepared dataset must contain 'df_data' and 'metadata'.",
         call. = FALSE)
  }
  metadata <- x$metadata
  ids <- .spconf_validate_ids(x$df_data$observation_id, nrow(x$df_data),
                              metadata$dataset_id)
  if (!identical(ids, metadata$id_order) ||
      !identical(metadata$id_hash,
                 .spconf_sha256(list(type = "character", values = ids)))) {
    stop("Data rows do not match the recorded canonical ID order.", call. = FALSE)
  }
  if (!is.null(x$W)) {
    if (!identical(rownames(x$W), ids) || !identical(colnames(x$W), ids)) {
      stop("Adjacency row and column names must equal the canonical ID order.",
           call. = FALSE)
    }
    checked <- .spconf_graph_contract(x$W, ids, metadata$dataset_id)
    if (!identical(checked$metadata$graph_hash,
                   metadata$spatial$graph$graph_hash)) {
      stop("Adjacency does not match the recorded graph hash.", call. = FALSE)
    }
  }
  invisible(TRUE)
}
