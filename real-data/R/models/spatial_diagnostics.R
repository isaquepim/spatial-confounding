# spatial_diagnostics.R ---------------------------------------------------
# Lightweight, backend-independent diagnostics for spatial model inputs.
# These functions describe graph geometry and remaining exposure information;
# they do not establish causal positivity, identify confounding, or estimate a
# covariance-model range.
# ------------------------------------------------------------------------- #

.spconf_not_applicable <- function(reason, extra = list()) {
  c(list(status = "not_applicable", reason = reason), extra)
}

.spconf_numeric_vector <- function(x, name, min_length = 1L) {
  if (!is.numeric(x) || !is.atomic(x) || !is.null(dim(x)) ||
      length(x) < min_length || any(!is.finite(x))) {
    stop(sprintf("`%s` must be a finite numeric vector of length at least %d.", name, min_length))
  }
  as.numeric(x)
}

.spconf_canonical_ids <- function(W, ids = NULL, require_named_order = FALSE) {
  n <- nrow(W)
  row_ids <- rownames(W)
  col_ids <- colnames(W)

  if (xor(is.null(row_ids), is.null(col_ids))) {
    stop("Graph row and column names must either both be present or both be absent.")
  }
  if (!is.null(row_ids) && (!identical(row_ids, col_ids) || anyDuplicated(row_ids))) {
    stop("Graph row and column names must be identical, unique, and in the same order.")
  }

  if (!is.null(ids)) {
    ids <- as.character(ids)
    if (length(ids) != n || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
      stop("`ids` must contain one unique, non-missing identifier per graph row.")
    }
    if (!is.null(row_ids) && !identical(ids, row_ids)) {
      stop("`ids` do not match the graph row/column order.")
    }
    if (isTRUE(require_named_order) && is.null(row_ids)) {
      stop("Graph dimnames are required when `require_named_order = TRUE`.")
    }
    status <- if (is.null(row_ids)) "declared_ids" else "verified_dimnames"
    return(list(ids = ids, order_status = status, order_verified = !is.null(row_ids)))
  }

  if (!is.null(row_ids)) {
    return(list(ids = row_ids, order_status = "verified_dimnames", order_verified = TRUE))
  }
  if (isTRUE(require_named_order)) {
    stop("Canonical IDs or identical graph dimnames are required to verify graph ordering.")
  }

  list(
    ids = as.character(seq_len(n)),
    order_status = "matrix_index_only",
    order_verified = FALSE
  )
}

.spconf_components <- function(edge_matrix) {
  n <- nrow(edge_matrix)
  component <- integer(n)
  component_id <- 0L

  for (start in seq_len(n)) {
    if (component[start] != 0L) {
      next
    }
    component_id <- component_id + 1L
    queue <- start
    component[start] <- component_id
    while (length(queue)) {
      current <- queue[[1L]]
      queue <- queue[-1L]
      neighbours <- which(edge_matrix[current, ] & component == 0L)
      if (length(neighbours)) {
        component[neighbours] <- component_id
        queue <- c(queue, neighbours)
      }
    }
  }

  component
}

.spconf_object_md5 <- function(object) {
  path <- tempfile("spconf-hash-")
  con <- file(path, open = "wb")
  connection_open <- TRUE
  on.exit({
    if (connection_open) close(con)
    unlink(path)
  }, add = TRUE)
  serialize(object, con, ascii = FALSE, version = 2L)
  close(con)
  connection_open <- FALSE
  unname(tools::md5sum(path))
}

# Validate an areal adjacency/weight matrix and return auditable graph facts.
validate_spatial_graph <- function(W,
                                   ids = NULL,
                                   tolerance = sqrt(.Machine$double.eps),
                                   require_binary = FALSE,
                                   require_named_order = FALSE) {
  if (!is.matrix(W) || !is.numeric(W) || nrow(W) < 1L || nrow(W) != ncol(W)) {
    stop("`W` must be a non-empty square numeric matrix.")
  }
  if (any(!is.finite(W)) || any(W < -tolerance)) {
    stop("`W` must contain finite, non-negative weights.")
  }
  if (any(abs(diag(W)) > tolerance)) {
    stop("`W` must have a zero diagonal.")
  }
  if (!isTRUE(all.equal(W, t(W), tolerance = tolerance, check.attributes = FALSE))) {
    stop("`W` must be symmetric within `tolerance`.")
  }
  if (isTRUE(require_binary) && any(abs(W) > tolerance & abs(W - 1) > tolerance)) {
    stop("`W` must be binary when `require_binary = TRUE`.")
  }

  ordering <- .spconf_canonical_ids(W, ids, require_named_order)
  W[abs(W) <= tolerance] <- 0
  edge_matrix <- W > 0
  degree <- rowSums(edge_matrix)
  weighted_degree <- rowSums(W)
  component <- .spconf_components(edge_matrix)
  islands <- which(degree == 0)
  canonical <- list(
    ids = ordering$ids,
    weights = matrix(as.numeric(W), nrow = nrow(W), ncol = ncol(W))
  )

  list(
    status = "ok",
    n_nodes = nrow(W),
    n_edges = as.integer(sum(edge_matrix[upper.tri(edge_matrix)])),
    n_components = max(component),
    component = stats::setNames(component, ordering$ids),
    component_sizes = as.integer(tabulate(component)),
    island_ids = ordering$ids[islands],
    n_islands = length(islands),
    degree = stats::setNames(as.numeric(degree), ordering$ids),
    weighted_degree = stats::setNames(as.numeric(weighted_degree), ordering$ids),
    degree_summary = c(
      min = min(degree),
      median = stats::median(degree),
      mean = mean(degree),
      max = max(degree)
    ),
    ids = ordering$ids,
    order_status = ordering$order_status,
    order_verified = ordering$order_verified,
    graph_hash = .spconf_object_md5(canonical),
    # Keep the historical MD5 identifier for compatibility with the frozen
    # evidence archive, but record exactly what was hashed.  This prevents a
    # graph hash from being interpreted as a hash of an unrecorded object or
    # of the caller's (possibly non-canonical) row order.
    hash_algorithm = "MD5 of R serialize(version=2) over canonical IDs and weights",
    hash_input = "canonical IDs and the canonical n-by-n weight matrix (row/column order = IDs)",
    W = W
  )
}

# Formulas used in the graph audit.  Keeping these in code makes the
# diagnostics reproducible and gives tables/captions a single authoritative
# definition rather than a method-specific paraphrase.
spconf_graph_diagnostic_formulas <- function() {
  c(
    edge_jaccard = "|E_ref intersect E_cand| / |E_ref union E_cand|",
    degree_rmse = "sqrt(n^(-1) * sum_i (d_i,cand - d_i,ref)^2)",
    normalized_laplacian_spectral_l2 =
      "sqrt(n^(-1) * sum_j (lambda_j,cand - lambda_j,ref)^2)",
    exposure_basis_overlap =
      "||P_{B_G} x_c||^2 / ||x_c||^2; x_c = X - P_Z X and B_G spans non-null eigenvectors of Q_G = D - W",
    graph_hash = "MD5(serialize(list(ids = canonical IDs, weights = W), version = 2))"
  )
}

# Build a deterministic undirected graph from projected centroids.  The
# directed k-nearest-neighbour relation is symmetrized by taking its union,
# so the result is an undirected adjacency suitable for INLA and graph
# diagnostics.  Ties are broken by canonical ID (then row index), making the
# sensitivity graph independent of platform-specific sort stability.
symmetrized_knn_graph <- function(coordinates, ids = NULL, k = 4L,
                                  tolerance = sqrt(.Machine$double.eps)) {
  coordinates <- as.matrix(coordinates)
  if (!is.numeric(coordinates) || nrow(coordinates) < 2L ||
      ncol(coordinates) < 1L || any(!is.finite(coordinates))) {
    stop("`coordinates` must be a finite numeric matrix with at least two rows.",
         call. = FALSE)
  }
  n <- nrow(coordinates)
  if (is.null(ids)) ids <- sprintf("row-%04d", seq_len(n))
  ids <- as.character(ids)
  if (length(ids) != n || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("`ids` must be unique, complete, and aligned with coordinates.", call. = FALSE)
  }
  if (length(k) != 1L || !is.numeric(k) || !is.finite(k) || k < 1L ||
      k != as.integer(k) || k >= n) {
    stop("`k` must be an integer between one and n - 1.", call. = FALSE)
  }
  k <- as.integer(k)
  # Squared distances avoid an unnecessary square root and are numerically
  # equivalent for nearest-neighbour ordering.
  distance <- as.matrix(stats::dist(coordinates))^2
  adjacency <- matrix(0L, nrow = n, ncol = n,
                      dimnames = list(ids, ids))
  id_order <- order(ids, seq_len(n))
  for (i in seq_len(n)) {
    candidates <- setdiff(seq_len(n), i)
    # order()'s first key is distance, with ID and row index as deterministic
    # tie breakers.  Explicit tolerance makes ties robust to tiny BLAS noise.
    d <- distance[i, candidates]
    d_key <- round(d / max(tolerance, .Machine$double.eps))
    candidates <- candidates[order(d_key, match(candidates, id_order))]
    neighbours <- head(candidates, k)
    adjacency[i, neighbours] <- 1L
  }
  adjacency <- (adjacency | t(adjacency)) * 1L
  diag(adjacency) <- 0L
  graph <- validate_spatial_graph(adjacency, ids,
                                  tolerance = tolerance,
                                  require_binary = TRUE,
                                  require_named_order = TRUE)
  graph$construction <- list(
    rule = "symmetrized projected-centroid k-nearest neighbours",
    k = k,
    directed_neighbours = "Euclidean squared distance; ties by canonical ID then row index",
    symmetrization = "union of directed neighbour edges",
    island_rule = "Any resulting islands are retained and reported; no graph repair or validity cutoff is applied.",
    coordinate_hash = .spconf_object_md5(list(ids = ids, coordinates = coordinates)),
    coordinate_hash_algorithm = "MD5 of R serialize(version=2) over canonical IDs and coordinates"
  )
  graph$formulas <- spconf_graph_diagnostic_formulas()
  graph
}

# Compare two graphs after aligning candidate rows and columns to reference IDs.
compare_spatial_graphs <- function(reference_W,
                                   candidate_W,
                                   reference_ids = NULL,
                                   candidate_ids = NULL,
                                   tolerance = sqrt(.Machine$double.eps)) {
  reference <- validate_spatial_graph(reference_W, reference_ids, tolerance)
  candidate <- validate_spatial_graph(candidate_W, candidate_ids, tolerance)

  if (!setequal(reference$ids, candidate$ids)) {
    stop("Graphs must contain the same canonical IDs before comparison.")
  }
  candidate_order <- match(reference$ids, candidate$ids)
  candidate_aligned <- candidate$W[candidate_order, candidate_order, drop = FALSE]
  candidate_aligned <- validate_spatial_graph(candidate_aligned, reference$ids, tolerance)

  reference_edges <- reference$W > 0
  candidate_edges <- candidate_aligned$W > 0
  upper <- upper.tri(reference_edges)
  intersection <- sum(reference_edges[upper] & candidate_edges[upper])
  union <- sum(reference_edges[upper] | candidate_edges[upper])

  list(
    status = "ok",
    identical_weights = isTRUE(all.equal(
      reference$W,
      candidate_aligned$W,
      tolerance = tolerance,
      check.attributes = FALSE
    )),
    edge_jaccard = if (union == 0L) 1 else intersection / union,
    shared_edges = as.integer(intersection),
    union_edges = as.integer(union),
    reference_edges = reference$n_edges,
    candidate_edges = candidate_aligned$n_edges,
    reference_hash = reference$graph_hash,
    candidate_hash = candidate_aligned$graph_hash,
    reference_hash_algorithm = reference$hash_algorithm,
    candidate_hash_algorithm = candidate_aligned$hash_algorithm,
    reference_hash_input = reference$hash_input,
    candidate_hash_input = candidate_aligned$hash_input,
    hash_equal = identical(reference$graph_hash, candidate_aligned$graph_hash),
    ids = reference$ids,
    formulas = spconf_graph_diagnostic_formulas()
  )
}

# Quantify how much adjusted exposure direction lies in an adjusted basis.
exposure_basis_overlap <- function(exposure,
                                   basis,
                                   adjustment = NULL,
                                   tolerance = sqrt(.Machine$double.eps)) {
  exposure <- .spconf_numeric_vector(exposure, "exposure", min_length = 2L)
  basis <- as.matrix(basis)
  if (!is.numeric(basis) || nrow(basis) != length(exposure) || ncol(basis) < 1L ||
      any(!is.finite(basis))) {
    stop("`basis` must be a finite numeric matrix with one row per observation.")
  }
  if (!is.null(adjustment)) {
    adjustment <- as.matrix(adjustment)
    if (!is.numeric(adjustment) || nrow(adjustment) != length(exposure) || any(!is.finite(adjustment))) {
      stop("`adjustment` must be a finite numeric matrix with one row per observation.")
    }
  }

  nuisance <- if (is.null(adjustment)) matrix(1, nrow = length(exposure), ncol = 1L) else cbind(1, adjustment)
  nuisance_qr <- qr(nuisance, tol = tolerance)
  exposure_residual <- qr.resid(nuisance_qr, exposure)
  basis_residual <- apply(basis, 2L, function(column) qr.resid(nuisance_qr, column))
  basis_residual <- matrix(basis_residual, nrow = length(exposure))
  exposure_ss <- sum(exposure_residual^2)
  if (exposure_ss <= tolerance) {
    return(.spconf_not_applicable(
      "Exposure has no residual variation after the supplied adjustment.",
      list(exposure_residual_sum_squares = exposure_ss)
    ))
  }

  basis_qr <- qr(basis_residual, tol = tolerance)
  basis_rank <- basis_qr$rank
  if (basis_rank == 0L) {
    return(list(
      status = "ok",
      overlap_r2 = 0,
      max_absolute_correlation = NA_real_,
      basis_rank = 0L,
      exposure_residual_sum_squares = exposure_ss,
      interpretation = "No non-constant basis direction remains after adjustment."
    ))
  }

  Q <- qr.Q(basis_qr)[, seq_len(basis_rank), drop = FALSE]
  overlap_r2 <- sum(crossprod(Q, exposure_residual)^2) / exposure_ss
  basis_sd <- apply(basis_residual, 2L, stats::sd)
  usable <- is.finite(basis_sd) & basis_sd > tolerance
  correlations <- if (any(usable)) {
    apply(basis_residual[, usable, drop = FALSE], 2L, stats::cor, y = exposure_residual)
  } else {
    numeric()
  }

  list(
    status = "ok",
    overlap_r2 = min(1, max(0, overlap_r2)),
    max_absolute_correlation = if (length(correlations)) max(abs(correlations)) else NA_real_,
    basis_rank = basis_rank,
    exposure_residual_sum_squares = exposure_ss,
    interpretation = "Descriptive linear overlap after adjustment; not a causal positivity diagnostic."
  )
}

# Compute Moran's I without attaching a hypothesis test or implicit null model.
moran_i_diagnostic <- function(values,
                               W,
                               ids = NULL,
                               expectation = c("randomization", "not_applicable"),
                               tolerance = sqrt(.Machine$double.eps)) {
  expectation <- match.arg(expectation)
  values <- .spconf_numeric_vector(values, "values", min_length = 2L)
  graph <- validate_spatial_graph(W, ids, tolerance)
  if (length(values) != graph$n_nodes) {
    stop("`values` length must equal the graph dimension.")
  }
  centered <- values - mean(values)
  denominator <- sum(centered^2)
  total_weight <- sum(graph$W)
  if (denominator <= tolerance) {
    return(.spconf_not_applicable("Moran's I is undefined for a constant vector."))
  }
  if (total_weight <= tolerance) {
    return(.spconf_not_applicable("Moran's I is undefined for a graph with no positive weights."))
  }

  expected_value <- if (expectation == "randomization") -1 / (length(values) - 1) else NA_real_
  expectation_label <- if (expectation == "randomization") {
    "Randomization expectation -1/(n-1); no p-value is computed."
  } else {
    "N/A: no reference expectation was requested."
  }

  list(
    status = "ok",
    moran_i = length(values) / total_weight *
      as.numeric(crossprod(centered, graph$W %*% centered)) / denominator,
    expectation = expected_value,
    expectation_basis = expectation_label,
    n = length(values),
    total_weight = total_weight,
    graph_hash = graph$graph_hash
  )
}

# Summarize exposure information left after a location or nuisance fit.
residual_exposure_diagnostics <- function(exposure,
                                          residual_exposure,
                                          tolerance = sqrt(.Machine$double.eps)) {
  exposure <- .spconf_numeric_vector(exposure, "exposure", min_length = 2L)
  residual_exposure <- .spconf_numeric_vector(
    residual_exposure,
    "residual_exposure",
    min_length = 2L
  )
  if (length(exposure) != length(residual_exposure)) {
    stop("`exposure` and `residual_exposure` must have the same length.")
  }

  centered_ss <- sum((exposure - mean(exposure))^2)
  residual_ss <- sum(residual_exposure^2)
  if (centered_ss <= tolerance) {
    return(.spconf_not_applicable("Exposure variance is zero."))
  }
  information_fraction <- residual_ss / centered_ss

  list(
    status = "ok",
    n = length(exposure),
    exposure_variance = stats::var(exposure),
    exposure_sd = stats::sd(exposure),
    residual_variance = stats::var(residual_exposure),
    residual_sd = stats::sd(residual_exposure),
    r2 = 1 - information_fraction,
    residualization_r2 = 1 - information_fraction,
    location_fit_r2 = 1 - information_fraction,
    effective_information_sum_squares = residual_ss,
    effective_information_fraction = information_fraction,
    interpretation = paste(
      "Effective information is the residual exposure sum of squares and its fraction",
      "of total centered exposure variation; it is not an effective sample size."
    )
  )
}

# Fit exposure using location only, then report the residual information.
location_only_exposure_diagnostics <- function(exposure,
                                               coordinates,
                                               method = c("gam", "linear"),
                                               k = NULL) {
  method <- match.arg(method)
  exposure <- .spconf_numeric_vector(exposure, "exposure", min_length = 3L)
  coordinates <- as.matrix(coordinates)
  if (!is.numeric(coordinates) || nrow(coordinates) != length(exposure) ||
      ncol(coordinates) < 1L || any(!is.finite(coordinates))) {
    stop("`coordinates` must be a finite numeric matrix with one row per exposure value.")
  }
  if (nrow(unique(coordinates)) == 1L) {
    return(.spconf_not_applicable("All locations are identical; a location-only fit is undefined."))
  }

  data <- data.frame(exposure = exposure, coordinates, check.names = TRUE)
  coordinate_names <- names(data)[-1L]
  if (method == "linear") {
    formula <- stats::reformulate(coordinate_names, response = "exposure")
    fit <- stats::lm(formula, data = data)
    fit_label <- "linear coordinate surface"
  } else {
    if (!requireNamespace("mgcv", quietly = TRUE)) {
      stop("Package 'mgcv' is required for `method = \"gam\"`.")
    }
    n_unique <- nrow(unique(coordinates))
    if (n_unique < 4L) {
      return(.spconf_not_applicable("At least four unique locations are required for the GAM diagnostic."))
    }
    if (is.null(k)) {
      k <- min(10L, n_unique - 1L)
    }
    if (length(k) != 1L || !is.numeric(k) || !is.finite(k) || k < 3L || k >= n_unique) {
      stop("`k` must be a finite integer from 3 to one less than the number of unique locations.")
    }
    smooth <- sprintf("s(%s, k = %d)", paste(coordinate_names, collapse = ", "), as.integer(k))
    formula <- stats::as.formula(sprintf("exposure ~ %s", smooth))
    fit <- mgcv::gam(formula, data = data, method = "REML")
    fit_label <- sprintf("thin-plate GAM location surface (k=%d, REML)", as.integer(k))
  }

  residual <- stats::residuals(fit, type = "response")
  information <- residual_exposure_diagnostics(exposure, residual)
  list(
    status = information$status,
    method = method,
    fit_label = fit_label,
    formula = paste(deparse(formula), collapse = " "),
    fitted = as.numeric(stats::fitted(fit)),
    residual = as.numeric(residual),
    information = information,
    fit = fit
  )
}

# Construct an empirical point variogram and a clearly labelled range proxy.
point_variogram_summary <- function(values,
                                    coordinates,
                                    n_bins = 10L,
                                    max_distance = NULL,
                                    min_pairs_per_bin = 3L,
                                    max_points = 5000L) {
  values <- .spconf_numeric_vector(values, "values", min_length = 3L)
  coordinates <- as.matrix(coordinates)
  if (!is.numeric(coordinates) || nrow(coordinates) != length(values) ||
      ncol(coordinates) < 1L || any(!is.finite(coordinates))) {
    stop("`coordinates` must be a finite numeric matrix with one row per value.")
  }
  if (length(max_points) != 1L || !is.numeric(max_points) || !is.finite(max_points) ||
      max_points < 3L || max_points != as.integer(max_points)) {
    stop("`max_points` must be an integer of at least 3.")
  }
  if (length(values) > max_points) {
    stop(sprintf(
      "Empirical variogram construction is O(n^2); %d points exceed `max_points = %d`.",
      length(values),
      as.integer(max_points)
    ))
  }
  if (length(n_bins) != 1L || !is.numeric(n_bins) || !is.finite(n_bins) ||
      n_bins < 2L || n_bins != as.integer(n_bins)) {
    stop("`n_bins` must be an integer of at least 2.")
  }
  if (length(min_pairs_per_bin) != 1L || !is.numeric(min_pairs_per_bin) ||
      !is.finite(min_pairs_per_bin) || min_pairs_per_bin < 1L ||
      min_pairs_per_bin != as.integer(min_pairs_per_bin)) {
    stop("`min_pairs_per_bin` must be a positive integer.")
  }

  distance <- as.numeric(stats::dist(coordinates))
  pair_difference <- as.numeric(stats::dist(matrix(values, ncol = 1L)))
  semivariance <- 0.5 * pair_difference^2
  keep <- is.finite(distance) & is.finite(semivariance) & distance > 0
  if (!is.null(max_distance)) {
    if (length(max_distance) != 1L || !is.numeric(max_distance) ||
        !is.finite(max_distance) || max_distance <= 0) {
      stop("`max_distance` must be a finite positive scalar.")
    }
    keep <- keep & distance <= max_distance
  }
  distance <- distance[keep]
  semivariance <- semivariance[keep]
  if (!length(distance)) {
    return(.spconf_not_applicable("No positive-distance point pairs are available."))
  }

  upper <- if (is.null(max_distance)) max(distance) else min(max_distance, max(distance))
  breaks <- seq(0, upper, length.out = as.integer(n_bins) + 1L)
  bin <- cut(distance, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  rows <- lapply(seq_len(as.integer(n_bins)), function(index) {
    selected <- which(bin == index)
    data.frame(
      bin = index,
      lower_distance = breaks[index],
      upper_distance = breaks[index + 1L],
      mean_distance = if (length(selected)) mean(distance[selected]) else NA_real_,
      semivariance = if (length(selected)) mean(semivariance[selected]) else NA_real_,
      n_pairs = length(selected)
    )
  })
  empirical <- do.call(rbind, rows)
  usable <- empirical$n_pairs >= min_pairs_per_bin & is.finite(empirical$semivariance)

  if (sum(usable) < 3L || stats::var(values) == 0) {
    range_proxy <- NA_real_
    threshold <- NA_real_
    range_status <- "not_applicable"
    range_reason <- "At least three populated bins and non-constant values are required for a range proxy."
  } else {
    usable_rows <- empirical[usable, , drop = FALSE]
    tail_count <- max(1L, ceiling(nrow(usable_rows) / 3))
    tail_semivariance <- utils::tail(usable_rows$semivariance, tail_count)
    threshold <- 0.95 * stats::median(tail_semivariance)
    reached <- which(usable_rows$semivariance >= threshold)
    range_proxy <- if (length(reached)) usable_rows$mean_distance[reached[[1L]]] else NA_real_
    range_status <- if (is.finite(range_proxy)) "descriptive_proxy" else "not_reached"
    range_reason <- paste(
      "First empirical bin reaching 95% of the median semivariance in the final third of populated bins;",
      "this is not a fitted covariance range."
    )
  }

  list(
    status = "ok",
    empirical_variogram = empirical,
    range_proxy = range_proxy,
    range_threshold = threshold,
    range_status = range_status,
    range_definition = range_reason,
    n_pairs = length(distance),
    distance_units = "coordinate units supplied by the caller"
  )
}
