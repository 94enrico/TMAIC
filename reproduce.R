# Source from the repository root. Loading this file never starts a study.
# Choose IDs explicitly. Use preview = TRUE to inspect the requested work.
reproduce <- local({
  modules <- c("01_allocation", "02_continuous", "03_binary", "04_randomization")
  seeds <- c(20260908L, 20260910L, 20260910L, 20260906L)

  integers <- function(x, field, choices = NULL) {
    if (!is.numeric(x) || !length(x) || any(!is.finite(x)) ||
        any(x < 1 | x > .Machine$integer.max | x != floor(x)) ||
        anyDuplicated(x) || (!is.null(choices) && !all(x %in% choices)))
      stop("Invalid or duplicate ", field, ".", call. = FALSE)
    as.integer(x)
  }

  plan <- function(study, ids, n, scenario) {
    studies <- if (identical(study, "all")) 1:4 else integers(study, "study", 1:4)
    if (length(studies) > 1L && (!is.null(n) || !is.null(scenario)))
      stop("Select one study when specifying n or scenario.")
    ids <- sort(integers(ids, "replication IDs", 1:5000))
    pieces <- lapply(studies, function(k) {
      sizes <- if (k == 1L) c(200L, 1600L) else c(100L, 200L, 400L, 800L, 1600L)
      profiles <- switch(k, c("lin", "int"), "continuous",
                         c("more_frequent", "less_frequent"), "randomization")
      if (!is.null(n)) sizes <- integers(n, "sample size", sizes)
      if (!is.null(scenario)) {
        if (!is.character(scenario) || !length(scenario) || anyDuplicated(scenario) ||
            !all(scenario %in% profiles)) stop("Invalid scenario for study ", k, ".")
        profiles <- scenario
      }
      expand.grid(id = ids, n = sizes, scenario = profiles, study = k, seed = seeds[k],
                  stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
    })
    do.call(rbind, pieces)
  }

  configuration <- function(row) {
    x <- list(n = row$n, seed = row$seed)
    if (row$study == 1L) x$dgp <- row$scenario
    if (row$study == 3L) x$profile <- row$scenario
    x
  }

  load_study <- function(k, root) {
    file <- paste0(modules[k], ".R")
    src <- c(sort(list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE)),
             file.path(root, "studies", file),
             if (k %in% 2:3) file.path(root, "reporting", "continuous_binary.R"),
             file.path(root, "reporting", file))
    if (any(!file.exists(src))) stop("Missing source file for study ", k)
    # Isolate each study's population, methods and random number streams.
    env <- new.env(parent = parent.env(globalenv()))
    for (f in src) sys.source(f, envir = env, keep.source = FALSE)
    env
  }

  dependencies <- function(k) {
    packages <- c(if (k <= 3L) c("ranger", "Matrix", "Rcpp", "RcppEigen"),
                  if (k %in% 2:3) "mgcv", if (k == 3L) "lpSolve")
    versions <- vapply(packages, function(pkg) {
      if (!requireNamespace(pkg, quietly = TRUE)) stop("Install package '", pkg, "'.")
      unname(getNamespaceVersion(loadNamespace(pkg)))
    }, character(1))
    if (k <= 3L && !all(c("min.bucket", "na.action") %in% names(formals(ranger::ranger))))
      stop("The random forest code needs ranger with min.bucket and na.action.")
    versions
  }

  directory <- function(path) {
    if (!dir.exists(path) && !dir.create(path, recursive = TRUE, showWarnings = FALSE))
      stop("Cannot create ", path)
    normalizePath(path, winslash = "/", mustWork = TRUE)
  }

  # Assign one simulation function per worker. No randomization is scheduled
  # here: the study's original streams are indexed by configuration and ID.
  run_config <- function(env, cfg, pending, cluster) {
    one <- env$make_replica(cfg)
    if (!is.function(one)) stop("No replication function was returned.")
    reduce <- env$reduce_replica
    compute <- function(id) reduce(one(id), cfg, id)
    if (!is.null(cluster)) {
      # Do not serialize the runner's file handles or worker connections.
      environment(compute) <- list2env(list(one = one, reduce = reduce, cfg = cfg),
                                       parent = baseenv())
      parallel::clusterCall(cluster, function(f) {
        assign(".compute_one", f, envir = globalenv())
        NULL
      }, compute)
    }
    for (block in pending) {
      values <- if (is.null(cluster)) lapply(block$ids, compute) else
        parallel::parLapply(cluster, block$ids, function(id) {
          get(".compute_one", envir = globalenv())(id)
        })
      rows <- do.call(rbind, values)
      if (!is.data.frame(rows) || !setequal(unique(rows$id), block$ids))
        stop("Unexpected IDs in computed block.")
      payload <- list(key = block$key, rows = rows)
      tmp <- tempfile("block-", tmpdir = dirname(block$file))
      saveRDS(payload, tmp, version = 3)
      if (file.exists(block$file) || !file.rename(tmp, block$file))
        stop("Could not commit checkpoint. Check the output directory.")
    }
  }

  read_block <- function(b) {
    p <- readRDS(b$file)
    if (!identical(p$key, b$key) || !is.data.frame(p$rows) ||
        !setequal(unique(p$rows$id), b$ids))
      stop("Incompatible checkpoint in ", dirname(b$file), ". Use a new output directory.")
    p$rows
  }

  run_study <- function(k, jobs, out, root, workers, resume) {
    versions <- dependencies(k)
    env <- load_study(k, root)
    folder <- directory(file.path(out, modules[k]))
    cache <- directory(file.path(folder, "checkpoints"))
    paths <- c("R", "studies", "reporting")
    source_files <- c("reproduce.R", unlist(lapply(paths, function(path)
      file.path(path, list.files(file.path(root, path), pattern = "[.]R$")))))
    fingerprint <- list(R = R.version.string, platform = R.version$platform,
                        packages = versions, files = source_files,
                        md5 = unname(tools::md5sum(file.path(root, source_files))))
    if (anyNA(fingerprint$md5)) stop("Source files could not be checked.")
    run_key <- list(environment = fingerprint, jobs = jobs)
    manifest <- file.path(cache, "run.rds")
    if (file.exists(manifest)) {
      if (!resume || !identical(readRDS(manifest), run_key))
        stop("This directory contains a different or previous run. Choose a new directory ",
             "or resume with the original settings.")
    } else {
      if (length(list.files(cache))) stop("Found checkpoints without a run manifest.")
      saveRDS(run_key, manifest)
    }
    cluster <- NULL
    if (workers > 1L) {
      cluster <- parallel::makePSOCKcluster(workers)
      on.exit(parallel::stopCluster(cluster), add = TRUE)
      checks <- parallel::clusterCall(cluster, function(paths, check, k) {
        .libPaths(paths)
        check(k)
      }, .libPaths(), dependencies, k)
      if (!all(vapply(checks, identical, logical(1), versions)))
        stop("Worker package versions differ.")
    }
    keys <- paste(jobs$scenario, jobs$n, sep = "-")
    pieces <- list()
    for (label in unique(keys)) {
      batch <- jobs[keys == label, , drop = FALSE]
      cfg <- configuration(batch[1L, , drop = FALSE])
      ids <- batch$id
      blocks <- lapply(split(ids, ceiling(seq_along(ids) / 50L)), function(group) {
        list(ids = group, key = list(study = k, config = cfg, ids = group,
                                     environment = fingerprint),
             file = file.path(cache, sprintf("%s-%05d.rds", label, group[1L])))
      })
      pending <- Filter(function(b) !file.exists(b$file), blocks)
      message("Study ", k, " | ", label, " | ", length(ids), " IDs, ",
              length(pending), " of ", length(blocks), " blocks pending")
      if (length(pending)) run_config(env, cfg, pending, cluster)
      pieces[[label]] <- do.call(rbind, lapply(blocks, read_block))
    }
    rows <- do.call(rbind, unname(pieces))
    rownames(rows) <- NULL
    env$report_study(rows, folder)
    invisible(folder)
  }

  function(study, ids, output_dir, n = NULL, scenario = NULL, workers = 1L,
           resume = FALSE, preview = FALSE, root = ".") {
    if (missing(ids)) stop("Supply explicit replication IDs. The paper uses 1:5000.")
    if (!is.logical(preview) || length(preview) != 1L || is.na(preview) ||
        !is.logical(resume) || length(resume) != 1L || is.na(resume))
      stop("preview and resume must each be TRUE or FALSE.")
    jobs <- plan(study, ids, n, scenario)
    if (preview) return(jobs)
    workers <- integers(workers, "worker count")
    if (length(workers) != 1L) stop("Supply one worker count.")
    if (missing(output_dir) || !is.character(output_dir) || length(output_dir) != 1L ||
        is.na(output_dir) || !nzchar(output_dir)) stop("Choose an output directory.")
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    if (!file.exists(file.path(root, "reproduce.R"))) stop("Set root to the repository.")
    inside <- function(child, parent) {
      if (.Platform$OS.type == "windows") {
        child <- tolower(child)
        parent <- tolower(parent)
      }
      startsWith(paste0(child, "/"), paste0(parent, "/"))
    }
    ancestor <- path.expand(output_dir)
    while (!dir.exists(ancestor)) {
      parent <- dirname(ancestor)
      if (identical(parent, ancestor)) stop("Cannot resolve output directory.")
      ancestor <- parent
    }
    if (inside(normalizePath(ancestor, winslash = "/", mustWork = TRUE), root))
      stop("Use an output directory outside the repository.")
    out <- directory(output_dir)
    if (inside(out, root)) stop("Use an output directory outside the repository.")
    stages <- unique(jobs$study)
    folders <- vapply(stages, function(k) {
      subset <- jobs[jobs$study == k, , drop = FALSE]
      rownames(subset) <- NULL
      run_study(k, subset, out, root, workers, resume)
    }, character(1))
    invisible(folders)
  }
})
