# Central configuration and provenance helpers for the real-data analyses.
#
# This file deliberately contains no dataset definitions or model targets. Those
# belong to the scientific registry. The helpers here make paths, seeds,
# parallelism, storage, hashes, and software provenance explicit and reusable.

.spconf_require_digest <- function() {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop("Package 'digest' is required for deterministic SHA-256 hashes.",
         call. = FALSE)
  }
}

.spconf_scalar_integer <- function(x, name, minimum = 1L) {
  value <- suppressWarnings(as.numeric(x))
  if (length(value) != 1L || is.na(value) || !is.finite(value) ||
      value != floor(value) || value < minimum ||
      value > .Machine$integer.max) {
    stop(sprintf("'%s' must be one integer >= %d.", name, minimum),
         call. = FALSE)
  }
  as.integer(x)
}

.spconf_safe_segment <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x) ||
      !grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", x)) {
    stop(sprintf(
      "'%s' must contain only letters, numbers, '.', '_' or '-', and start with a letter or number.",
      name
    ), call. = FALSE)
  }
  x
}

spconf_project_root <- function(start = getwd(), marker = "reproduce_figures.R") {
  current <- normalizePath(start, winslash = "/", mustWork = TRUE)
  if (!dir.exists(current)) {
    current <- dirname(current)
  }

  repeat {
    if (file.exists(file.path(current, marker))) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) {
      stop(sprintf("Could not find '%s' above '%s'.", marker, start),
           call. = FALSE)
    }
    current <- parent
  }
}

spconf_paths <- function(root = spconf_project_root(),
                         artifact_root = "revision-artifacts") {
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  artifact_root <- .spconf_safe_segment(artifact_root, "artifact_root")

  list(
    root = root,
    analysis = file.path(root, "analysis"),
    r = file.path(root, "R"),
    stan = file.path(root, "stan"),
    data_raw = file.path(root, "data-raw"),
    data = file.path(root, "data"),
    artifacts = file.path(root, artifact_root)
  )
}

spconf_runtime <- function(workers = Sys.getenv("SPCONF_WORKERS", "1")) {
  workers <- suppressWarnings(as.integer(workers))
  workers <- .spconf_scalar_integer(workers, "workers")

  list(
    workers = workers,
    backend_threads_per_worker = 1L,
    inla_num_threads = "1:1",
    blas_threads_per_worker = 1L
  )
}

spconf_apply_runtime <- function(runtime = spconf_runtime()) {
  required <- c("workers", "backend_threads_per_worker", "inla_num_threads",
                "blas_threads_per_worker")
  if (!is.list(runtime) || !all(required %in% names(runtime))) {
    stop("'runtime' is not a valid spconf runtime configuration.", call. = FALSE)
  }
  if (!identical(runtime$backend_threads_per_worker, 1L) ||
      !identical(runtime$blas_threads_per_worker, 1L) ||
      !identical(runtime$inla_num_threads, "1:1")) {
    stop("Nested backend threads are prohibited; use spconf_runtime().",
         call. = FALSE)
  }

  thread_environment <- c(
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    NUMEXPR_NUM_THREADS = "1",
    INLA_NUM_THREADS = "1"
  )
  do.call(Sys.setenv, as.list(thread_environment))
  options(mc.cores = runtime$workers)

  if (requireNamespace("INLA", quietly = TRUE)) {
    INLA::inla.setOption(num.threads = runtime$inla_num_threads)
  }

  invisible(runtime)
}

spconf_seed <- function(label, master_seed = 2602001L) {
  .spconf_require_digest()
  master_seed <- .spconf_scalar_integer(master_seed, "master_seed")
  if (length(label) != 1L || is.na(label) || !nzchar(label)) {
    stop("'label' must be one non-empty value.", call. = FALSE)
  }

  key <- paste(master_seed, enc2utf8(as.character(label)), sep = "::")
  prefix <- substr(digest::digest(key, algo = "sha256", serialize = FALSE), 1L, 7L)
  as.integer((strtoi(prefix, base = 16L) + master_seed) %%
               (.Machine$integer.max - 1L) + 1L)
}

spconf_hash_object <- function(object) {
  .spconf_require_digest()
  digest::digest(object, algo = "sha256", serialize = TRUE,
                 serializeVersion = 2L)
}

spconf_hash_file <- function(path) {
  .spconf_require_digest()
  if (length(path) != 1L || !file.exists(path) || dir.exists(path)) {
    stop("'path' must identify one existing file.", call. = FALSE)
  }
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}

spconf_hash_ids <- function(ids) {
  if (is.factor(ids)) {
    ids <- as.character(ids)
  }
  if (!is.atomic(ids) || length(ids) == 0L || anyNA(ids) || anyDuplicated(ids)) {
    stop("Canonical observation IDs must be a non-empty, unique atomic vector without missing values.",
         call. = FALSE)
  }
  canonical <- list(type = typeof(ids), values = enc2utf8(as.character(ids)))
  spconf_hash_object(canonical)
}

spconf_config <- function(root = spconf_project_root(),
                          run_id = format(Sys.Date(), "%Y%m%d"),
                          master_seed = 2602001L,
                          workers = Sys.getenv("SPCONF_WORKERS", "1")) {
  list(
    paths = spconf_paths(root),
    run_id = .spconf_safe_segment(run_id, "run_id"),
    master_seed = .spconf_scalar_integer(master_seed, "master_seed"),
    runtime = spconf_runtime(workers)
  )
}

spconf_run_paths <- function(config, task_id, cell_id) {
  if (!is.list(config) || is.null(config$paths$artifacts) || is.null(config$run_id)) {
    stop("'config' is not a valid spconf configuration.", call. = FALSE)
  }
  task_id <- .spconf_safe_segment(task_id, "task_id")
  cell_id <- .spconf_safe_segment(cell_id, "cell_id")
  directory <- file.path(config$paths$artifacts, config$run_id, task_id, cell_id)

  list(
    directory = directory,
    result = file.path(directory, "result.rds"),
    checkpoint = file.path(directory, "checkpoint.rds"),
    session = file.path(directory, "session.rds"),
    log = file.path(directory, "run.log")
  )
}

spconf_git_revision <- function(root = spconf_project_root()) {
  git <- Sys.which("git")
  if (!nzchar(git)) {
    return(list(commit = NA_character_, dirty = NA, available = FALSE))
  }
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  run_git <- function(args) {
    suppressWarnings(system2(git, c("-C", shQuote(root), args),
                             stdout = TRUE, stderr = FALSE))
  }
  commit <- run_git(c("rev-parse", "--verify", "HEAD"))
  status <- run_git(c("status", "--porcelain", "--untracked-files=normal"))
  commit_status <- attr(commit, "status")
  ok <- length(commit) == 1L &&
    (is.null(commit_status) || identical(commit_status, 0L)) &&
    grepl("^[0-9a-f]{40}$", commit)
  if (!ok) {
    return(list(commit = NA_character_, dirty = NA, available = FALSE))
  }
  list(commit = commit, dirty = length(status) > 0L, available = TRUE)
}

spconf_session_snapshot <- function(packages = character(),
                                    root = spconf_project_root(),
                                    runtime = spconf_runtime()) {
  packages <- unique(as.character(packages))
  versions <- vapply(packages, function(package) {
    if (requireNamespace(package, quietly = TRUE)) {
      as.character(utils::packageVersion(package))
    } else {
      NA_character_
    }
  }, character(1L), USE.NAMES = TRUE)

  core <- list(
    r = list(
      version = R.version.string,
      platform = R.version$platform,
      os = Sys.info()[c("sysname", "release", "version", "machine")]
    ),
    packages = versions,
    runtime = runtime,
    git = spconf_git_revision(root)
  )
  list(
    snapshot = core,
    snapshot_hash = spconf_hash_object(core),
    created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = "")
  )
}

spconf_atomic_save_rds <- function(object, path, compress = "xz") {
  if (length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("'path' must be one non-empty path.", call. = FALSE)
  }
  directory <- dirname(path)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(pattern = paste0(".", basename(path), "."),
                        tmpdir = directory)
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary, compress = compress, version = 2L)
  if (!file.rename(temporary, path)) {
    stop(sprintf("Could not atomically replace '%s'.", path), call. = FALSE)
  }
  invisible(path)
}
