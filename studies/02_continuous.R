# Study 2. Continuous outcomes
#
# The two target scenarios share source outcomes, assignment uniforms, folds
# and fits. Only the coefficient of psi in the target arm 0 mean changes,
# from -0.40 in main to 1.20 in target_audit.

# Compute the population quantities once per configuration. Only the returned
# function draws data, and it draws one source-target pair for the supplied ID.
make_replica <- function(config) {
  p <- continuous_parameters()
  if (!is.numeric(config$n) || length(config$n) != 1L || !config$n %in% p$n_grid ||
      !identical(config$seed, 20260910L)) {
    stop("Invalid sample size or seed for study 2.")
  }
  population <- continuous_population()
  function(id) {
    if (!is.numeric(id) || length(id) != 1L || !is.finite(id) ||
        id < 1L || id > 5000L || id != floor(id)) {
      stop("Expected a single replication ID from 1 to 5000.")
    }
    x <- continuous_replication(config$n, id, config$seed, population)
    if (!validate_replica(x, config, id)) stop("Incomplete continuous record for ID ", id)
    x
  }
}

continuous_parameters <- function() {
  Sigma <- matrix(c(
    1, .25, 0, 0, 0,
    .25, 1, 0, 0, 0,
    0, 0, 1, .30, .09,
    0, 0, .30, 1, .30,
    0, 0, .09, .30, 1
  ), 5L, dimnames = list(paste0("L", 1:5), paste0("L", 1:5)))
  list(d = .40, Sigma = Sigma, mu = c(`0` = .20, `1` = .50, `2` = 0) * sqrt(1.97),
    prognostic = .90, modifier = .40, audit_modifier = 1.20, error_correlation = .50,
    n_grid = c(100L, 200L, 400L, 800L, 1600L), allocation = c(`1:1` = 1 / 2, `1:3` = 1 / 4),
    target_versions = c("main", "target_audit"), target_probability = 1 / 2, K = 5L,
    methods = c("MAIC", "TMAIC_OLS", "TMAIC_GAM", "TMAIC_RF", "TMAIC_oracle"))
}

continuous_scores <- function(L) {
  p <- continuous_parameters()
  if (!is.matrix(L) || !is.numeric(L) || any(!is.finite(L)) ||
    !identical(colnames(L), colnames(p$Sigma))) stop("Supply finite named L1-L5.")
  plus <- (L[, "L1"] + L[, "L2"]) / sqrt(5 / 2)
  delta <- (L[, "L1"] - L[, "L2"] - 2 * p$d) / sqrt(3 / 2)
  Z <- (.60 * L[, "L3"] + .40 * L[, "L4"]) / sqrt(.664)
  rho <- .174 / sqrt(.664)
  perpendicular <- (L[, "L5"] - rho * Z) / sqrt(1 - rho^2)
  phi <- sqrt(.20) * plus + sqrt(.40) * Z + sqrt(.40) * perpendicular
  m <- cbind(`0` = p$mu[["0"]] + p$prognostic * phi - p$modifier * delta,
    `1` = p$mu[["1"]] + p$prognostic * phi + p$modifier * delta,
    `2` = p$mu[["2"]] + p$prognostic * phi - p$modifier * delta)
  rownames(m) <- rownames(L)
  list(xi_plus = plus, xi_delta_d = delta, Z = Z, rho = rho, L5_perp = perpendicular,
    phi = phi, psi = delta, m = m,
    r = exp(-4 * p$d^2 / 3 + (4 * p$d / 3) * (L[, "L1"] - L[, "L2"])))
}

# The sample size selects a stream. The ID and role select its substreams.
continuous_sample <- function(n, replication_id, seed = 20260910L) {
  if (any(!vapply(list(n, replication_id, seed), function(x) is.numeric(x) && length(x) == 1L &&
    is.finite(x) && x >= 1 && x == floor(x) &&
    x <= .Machine$integer.max, logical(1L)))) stop("Invalid DGP coordinates.")
  p <- continuous_parameters()
  n <- as.integer(n)
  old_kind <- RNGkind()
  old_seed <- if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) get(".Random.seed",
    .GlobalEnv) else NULL
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)
  states <- sim_rng_states(n, as.integer(replication_id), as.integer(seed),
    c("source", "target", "source_errors", "target_errors", "target_assignment", "folds", "uniforms",
    "rf"))
  assign(".Random.seed", states$source, .GlobalEnv)
  L <- matrix(stats::rnorm(n * 5L), n, 5L) %*% chol(p$Sigma)
  dimnames(L) <- list(paste0("s", seq_len(n)), colnames(p$Sigma))
  assign(".Random.seed", states$target, .GlobalEnv)
  L0 <- sweep(matrix(stats::rnorm(n * 5L), n, 5L) %*% chol(p$Sigma), 2L, c(p$d, -p$d, 0, 0, 0), "+")
  dimnames(L0) <- list(paste0("t", seq_len(n)), colnames(p$Sigma))
  scores <- continuous_scores(L)
  scores0 <- continuous_scores(L0)
  correlation <- matrix(c(1, p$error_correlation, p$error_correlation, 1), 2L)
  assign(".Random.seed", states$source_errors, .GlobalEnv)
  errors <- matrix(stats::rnorm(n * 2L), n, 2L) %*% chol(correlation)
  dimnames(errors) <- list(rownames(L), c("1", "2"))
  assign(".Random.seed", states$target_errors, .GlobalEnv)
  errors0 <- matrix(stats::rnorm(n * 2L), n, 2L) %*% chol(correlation)
  dimnames(errors0) <- list(rownames(L0), c("0", "2"))
  assign(".Random.seed", states$target_assignment, .GlobalEnv)
  A0 <- setNames(rand_A1(rep(p$target_probability, n), labels = c(0L, 2L))$A, rownames(L0))
  potential0 <- scores0$m[, c("0", "2"), drop = FALSE] + errors0
  audit0 <- potential0
  audit0[, "0"] <- p$mu[["0"]] + p$prognostic * scores0$phi + p$audit_modifier * scores0$psi +
    errors0[, "0"]
  observed <- lapply(list(main = potential0, target_audit = audit0), function(y)
    setNames(y[cbind(seq_len(n), match(A0, colnames(y)))], rownames(L0)))
  assign(".Random.seed", states$folds, .GlobalEnv)
  fold_id <- setNames(sample.int(p$K, n, replace = TRUE), rownames(L))
  assign(".Random.seed", states$uniforms, .GlobalEnv)
  uniforms <- setNames(stats::runif(n), rownames(L))
  assign(".Random.seed", states$rf, .GlobalEnv)
  rf_seeds <- setNames(sample.int(.Machine$integer.max, length(p$allocation)), names(p$allocation))
  list(n = n, replication_id = as.integer(replication_id), seed = as.integer(seed),
    rng_states = states,
    source = list(L = L, h = L[, c("L1", "L2"), drop = FALSE], scores = scores, errors = errors,
      Y_potential = scores$m[, c("1", "2"), drop = FALSE] + errors),
    target = list(L = L0, h = L0[, c("L1", "L2"), drop = FALSE], scores = scores0, errors = errors0,
      A = A0, Y = observed), fold_id = fold_id, uniforms = uniforms, rf_seeds = rf_seeds)
}

# Analytic moments for both targets. The source estimands are common.
continuous_population <- function() {
  p <- continuous_parameters()
  eta <- c(L1 = p$d, L2 = -p$d)
  z <- c(0, 0, .60, .40, 0) / sqrt(.664)
  rho <- .174 / sqrt(.664)
  perpendicular <- (c(0, 0, 0, 0, 1) - rho * z) / sqrt(1 - rho^2)
  phi <- sqrt(.20) * c(1, 1, 0, 0, 0) / sqrt(5 / 2) + sqrt(.40) * z + sqrt(.40) * perpendicular
  psi <- c(1, -1, 0, 0, 0) / sqrt(3 / 2)
  truth <- c(nu1 = p$mu[["1"]], nu2 = p$mu[["2"]], delta12 = p$mu[["1"]] - p$mu[["2"]],
    theta_U = p$mu[["1"]] - p$mu[["0"]], theta_A = p$mu[["1"]] - p$mu[["0"]])
  targets <- lapply(p$target_versions, function(version) {
    b0 <- p$prognostic * phi + (if (version == "main") - p$modifier else p$audit_modifier) * psi
    b2 <- p$prognostic * phi - p$modifier * psi
    g0 <- (p$Sigma %*% b0)[1:2]
    g2 <- (p$Sigma %*% b2)[1:2]
    v0 <- 1 + as.numeric(crossprod(b0, p$Sigma %*% b0))
    v2 <- 1 + as.numeric(crossprod(b2, p$Sigma %*% b2))
    S <- rbind(cbind(p$Sigma[1:2, 1:2], g0, g2), c(g0, v0 / p$target_probability, 0),
      c(g2, 0, v2 / (1 - p$target_probability)))
    dimnames(S) <- list(c("L1", "L2", "mu0", "mu2"), c("L1", "L2", "mu0", "mu2"))
    list(Sigma0 = S, correlation = stats::cov2cor(S), marginal_variance = diag(S),
      outcome_variance = c(mu0 = v0, mu2 = v2), g0 = setNames(g0, names(eta)), g2 = setNames(g2,
      names(eta)))
  })
  names(targets) <- p$target_versions
  list(truth = truth, eta = eta, Sigma_h = p$Sigma[1:2, 1:2], targets = targets,
    score_coefficients = list(phi = phi, psi = psi), E_r2 = exp(8 * p$d^2 / 3),
    ESS_fraction = exp(-8 * p$d^2 / 3), moment_method = "analytic Gaussian linear moments",
    numerical_integrals = 0L)
}

# Missing observed target arms remain unavailable; only pertinent blocks survive.
continuous_target_release <- function(target, version, population = continuous_population()) {
  if (!version %in% names(target$Y)) stop("Unknown target version.")
  n <- nrow(target$h)
  Y <- target$Y[[version]]
  A <- target$A
  eta <- colMeans(target$h)
  counts <- setNames(tabulate(match(A, c(0L, 2L)), 2L), c("0", "2"))
  point <- c(eta, mu0 = if (counts[["0"]]) mean(Y[A == 0L]) else NA_real_,
    mu2 = if (counts[["2"]]) mean(Y[A == 2L]) else NA_real_)
  rows <- matrix(NA_real_, n, 4L, dimnames = list(rownames(target$h), names(point)))
  rows[, 1:2] <- sweep(target$h, 2L, eta, "-")
  for (arm in c("0", "2")) if (counts[[arm]] > 0L) {
    column <- paste0("mu", arm)
    rows[, column] <- 0
    take <- A == as.integer(arm)
    rows[take, column] <- (Y[take] - point[[column]]) / (counts[[arm]] / n)
  }
  Sigma <- crossprod(rows) / n
  status <- setNames(ifelse(is.finite(point), "ok", "empty_target_arm"), names(point))
  answer <- list(point = point, point_status = status, Sigma_empirical = Sigma,
    Sigma_known = population$targets[[version]]$Sigma0, arm_counts = counts,
    diagnostics = list(covariance_scale = "sqrt_n_target", divisor = n,
      row_means = colMeans(rows), correlation = .maic_cov_correlation(Sigma),
      marginal_variance = diag(Sigma),
      provenance = "Observed target arm means; realized arm fractions; crossprod/n"))
  answer
}

# The three outcome models use the same five raw covariates.
CONTINUOUS_LEARNERS <- list(
  predictors = paste0("L", 1:5),
  OLS = list(formula = "Y ~ 1 + L1 + L2 + L3 + L4 + L5", qr_tolerance = 1e-10, weighting = "none"),
  GAM = list(formula = paste("Y ~",
  paste(sprintf('s(L%d, bs = "cr", k = 4)', 1:5), collapse = " + ")),
    knots = rep(list(c(-2, -2 / 3, 2 / 3, 2)), 5L), family = "gaussian", link = "identity",
    method = "REML",
    optimizer = c("outer", "newton"), select = FALSE, gamma = 1, nthreads = 1L, qr_tolerance = 1e-10,
    nominal_columns = 16L, weighting = "none"),
  RF = list(num_trees = 500L, mtry = 3L, min_node_size = 5L, min_bucket = 5L, replace = TRUE,
    sample_fraction = 1, splitrule = "variance", num_threads = 1L, weighting = "none"))
names(CONTINUOUS_LEARNERS$GAM$knots) <- CONTINUOUS_LEARNERS$predictors

# Stop the run on resource exhaustion or interruption.
.continuous_resource_error <- function(message) {
  is.character(message) && length(message) == 1L && grepl(
    "cannot allocate|bad_alloc|out of memory|memory exhausted|error reading from connection|SIGPIPE|interrupted",
    message, ignore.case = TRUE)
}

# OLS and GAM use all rows in the training arm. Only RF uses held-out folds.
continuous_learner <- function(method, X, Y, A, pi, folds = NULL, seed = NULL) {
  if (!method %in% c("OLS", "GAM", "RF")) stop("Select OLS, GAM or RF.")
  settings <- CONTINUOUS_LEARNERS[[method]]
  if (!identical(colnames(X), CONTINUOUS_LEARNERS$predictors))
    stop("Learners require raw ordered L1-L5.")
  data <- .augmentation_inputs(X, Y, A, pi)
  calls <- list()
  fit_fun <- function(train) {
    .learner_training(train)
    call_id <- length(calls) + 1L
    calls[[call_id]] <<- list(arm = train$arm, n_train = nrow(train$X),
      predictors = colnames(train$X),
      attempted = FALSE, completed = FALSE, warnings = character())
    warnings <- character()
    capture_warning <- function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      calls[[call_id]]$warnings <<- unique(warnings)
      invokeRestart("muffleWarning")
    }
    if (method == "OLS") {
      terms <- stats::delete.response(stats::terms(stats::as.formula(settings$formula)))
      Z <- stats::model.matrix(terms, as.data.frame(train$X))
      if (nrow(Z) < ncol(Z)) stop("insufficient_training: fewer observations than OLS coefficients.")
      calls[[call_id]]$attempted <<- TRUE
      fit <- withCallingHandlers(stats::lm.fit(Z, train$Y, tol = settings$qr_tolerance,
        singular.ok = FALSE), warning = capture_warning)
      if (fit$rank < ncol(Z) || any(!is.finite(fit$coefficients))) stop("rank_deficient_OLS")
      model <- list(coefficients = fit$coefficients, terms = terms,
        predictor_names = colnames(train$X),
        training_row_id = train$row_id, diagnostics = list(rank = fit$rank,
        coefficients = fit$coefficients,
          weighting = "none", formula = settings$formula, warnings = unique(warnings)))
    } else if (method == "GAM") {
      if (!requireNamespace("mgcv", quietly = TRUE)) stop("Package mgcv is required.")
      if (nrow(train$X) < settings$nominal_columns ||
        any(apply(train$X, 2L, function(x) length(unique(x))) < 4L))
        stop("insufficient_training: fixed GAM basis lacks sample size or covariate support.")
      frame <- as.data.frame(train$X)
      frame$Y <- unname(train$Y)
      formula <- stats::as.formula(settings$formula, env = asNamespace("mgcv"))
      calls[[call_id]]$attempted <<- TRUE
      fit <- withCallingHandlers(mgcv::gam(formula, data = frame,
        family = stats::gaussian(link = settings$link),
        method = settings$method, optimizer = settings$optimizer, knots = settings$knots,
        select = settings$select, gamma = settings$gamma,
        control = mgcv::gam.control(nthreads = settings$nthreads),
        na.action = stats::na.fail), warning = capture_warning)
      model_matrix <- stats::predict(fit, newdata = frame, type = "lpmatrix")
      model_rank <- qr(model_matrix, tol = settings$qr_tolerance)$rank
      details <- list(backend = "mgcv",
        version = as.character(numeric_version(getNamespaceVersion(loadNamespace("mgcv")))),
        method = fit$method, optimizer = fit$optimizer, converged = fit$converged,
        outer = fit$outer.info$conv,
        rank = fit$rank, design_rank = model_rank, columns = ncol(model_matrix), edf = sum(fit$edf),
        edf_by_coefficient = fit$edf, sp = fit$sp, knots = lapply(fit$smooth, function(s) s$xp),
        penalty_rank = vapply(fit$smooth, function(s) s$rank, numeric(1L)),
        null_space = vapply(fit$smooth, function(s) s$null.space.dim, numeric(1L)),
        warnings = unique(warnings), weighting = "none")
      calls[[call_id]]$diagnostics <<- details
      if (!isTRUE(fit$converged) ||
        (!is.null(fit$outer.info$conv) &&
        fit$outer.info$conv != "full convergence")) stop("GAM_nonconvergence")
      if (any(!is.finite(stats::coef(fit))) || any(!is.finite(fit$edf)) ||
        ncol(model_matrix) != settings$nominal_columns || model_rank < ncol(model_matrix) ||
        fit$rank < ncol(model_matrix))
        stop("rank_deficient_or_nonfinite_GAM")
      model <- list(fit = fit, predictor_names = colnames(train$X), training_row_id = train$row_id,
        diagnostics = details)
    } else {
      if (!requireNamespace("ranger", quietly = TRUE) ||
        !"min.bucket" %in% names(formals(ranger::ranger)))
        stop("Installed ranger must support min.bucket.")
      if (nrow(train$X) < settings$min_bucket)
        stop("insufficient_training: fewer rows than RF min_bucket.")
      calls[[call_id]]$attempted <<- TRUE
      fit <- withCallingHandlers(ranger::ranger(x = train$X, y = unname(train$Y),
        num.trees = settings$num_trees, mtry = settings$mtry, min.node.size = settings$min_node_size,
        min.bucket = settings$min_bucket, replace = settings$replace,
        sample.fraction = settings$sample_fraction,
        splitrule = settings$splitrule, num.threads = settings$num_threads, seed = seed,
        write.forest = TRUE, keep.inbag = FALSE, oob.error = FALSE, importance = "none",
        verbose = FALSE, na.action = "na.fail"), warning = capture_warning)
      if (is.null(fit$forest)) stop("ranger returned no forest.")
      forest <- new.env(parent = emptyenv())
      forest$fit <- fit
      model <- list(forest = forest, predictor_names = colnames(train$X),
        training_row_id = train$row_id,
        num_threads = settings$num_threads, diagnostics = list(backend = "ranger",
        version = as.character(numeric_version(getNamespaceVersion(loadNamespace("ranger")))),
          seed = seed, warnings = unique(warnings), weighting = "none"))
    }
    calls[[call_id]]$completed <<- TRUE
    if (is.null(calls[[call_id]]$diagnostics)) calls[[call_id]]$diagnostics <<- model$diagnostics
    model
  }
  predict_fun <- function(model, new_X) {
    .learner_prediction(model, new_X)
    if (method == "OLS")
      return(drop(stats::model.matrix(model$terms, as.data.frame(new_X)) %*% model$coefficients))
    if (method == "GAM")
      return(as.numeric(stats::predict(model$fit, newdata = as.data.frame(new_X), type = "response")))
    # Release each forest after predicting its held-out fold.
    on.exit(rm("fit", envir = model$forest), add = TRUE)
    as.numeric(predict(model$forest$fit, data = new_X,
      num.threads = settings$num_threads)$predictions)
  }
  if (method == "RF") {
    if (is.null(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 1) stop("RF requires a fixed positive seed.")
    answer <- crossfit_augmentation(X, Y, A, pi, folds, fit_fun, predict_fun)
  } else {
    predictions <- matrix(NA_real_, data$n, 2L, dimnames = list(data$row_id, data$arms))
    statuses <- setNames(rep("ok", 2L), data$arms)
    messages <- character()
    for (j in 1:2) {
      training <- data$A == data$arms[j]
      if (!any(training)) {
        statuses[j] <- "empty_training_arm"
        messages <- c(messages, paste("No training observations in arm", data$arms[j]))
        next
      }
      result <- .augmentation_fit_predict(data, training, rep(TRUE, data$n), j, fit_fun, predict_fun)
      if (!result$ok) {
        if (.continuous_resource_error(result$message)) stop(result$message)
        statuses[j] <- result$status
        messages <- c(messages, result$message)
      } else {
        predictions[, j] <- result$predictions
      }
    }
    answer <- list(success = all(statuses == "ok"), status = if (all(statuses == "ok"))
      "ok" else "learner_failed",
      message = paste(messages, collapse = "; "), regime = "full_sample", predictions = predictions,
      row_id = data$row_id, arms = data$arms, diagnostics = list(arm_status = statuses))
  }
  if (!answer$success && .continuous_resource_error(answer$message)) stop(answer$message)
  answer$diagnostics$fit <- list(learner = method, settings = settings,
    planned = if (method == "RF") 2L * folds$K else 2L,
    attempted = sum(vapply(calls, function(x) isTRUE(x$attempted), logical(1L))),
    completed = sum(vapply(calls, function(x) isTRUE(x$completed), logical(1L))), calls = calls,
    availability_contract =
    "Core augmentation and source covariance require joint arm success; other methods remain independent")
  answer$models <- NULL
  answer
}

# Calibrate once and reuse each source fit for both target releases.
continuous_replication <- function(n, replication_id, seed, population) {
  p <- continuous_parameters()
  old_kind <- RNGkind()
  old_seed <- if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) get(".Random.seed",
    .GlobalEnv) else NULL
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)
  data <- continuous_sample(n, replication_id, seed)
  targets <- setNames(lapply(p$target_versions, function(version)
    continuous_target_release(data$target, version, population)), p$target_versions)

  # Both targets have the same calibration margins.
  calibration <- maic_calibrate(data$source$h, targets$main$point[c("L1", "L2")])

  folds <- external_folds(data$fold_id, rownames(data$source$L), p$K,
    provenance = "One externally generated individual iid uniform fold vector, shared across source allocations")
  allocations <- list()
  for (allocation in names(p$allocation)) {
    prob <- p$allocation[[allocation]]
    A <- setNames(rand_A1(rep(prob, n), uniforms = data$uniforms)$A, rownames(data$source$L))
    pi <- cbind(`1` = rep(prob, n), `2` = rep(1 - prob, n))
    rownames(pi) <- names(A)
    Y <- setNames(data$source$Y_potential[cbind(seq_len(n), as.integer(A))], names(A))
    design <- maic_design(pi, setNames(rep("all", n), names(A)), route = "car", strata = "all",
      V_Delta = matrix(prob * (1 - prob), 1L, dimnames = list("all", "all")),
      V_Delta_provenance = "One-group homogeneous iid Bernoulli; exact p*(1-p)")
    # All fitted learners receive only observed source data and exact margins.
    learned <- list()
    for (learner in c("OLS", "GAM", "RF")) {
      learned[[learner]] <- continuous_learner(learner, data$source$L, Y, A, pi,
        folds = if (learner == "RF") folds else NULL,
        seed = if (learner == "RF") data$rf_seeds[[allocation]] else NULL)
    }

    common <- maic_inference_common(calibration, Y, A, design)
    points <- list(MAIC = maic_estimate(calibration, Y, A, design),
      TMAIC_OLS = maic_estimate(calibration, Y, A, design, learned$OLS),
      TMAIC_GAM = maic_estimate(calibration, Y, A, design, learned$GAM),
      TMAIC_RF = maic_estimate(calibration, Y, A, design, learned$RF),
      TMAIC_oracle = maic_estimate(calibration, Y, A, design,
      data$source$scores$m[, c("1", "2"), drop = FALSE]))
    source <- lapply(points, maic_source_inference, common = common)
    methods <- setNames(vector("list", length(p$methods)), p$methods)
    for (method in p$methods) {
      point <- points[[method]]
      s <- source[[method]]
      missing_source <- matrix(NA_real_, 2L, 2L, dimnames = list(c("nu1", "nu2"), c("nu1", "nu2")))
      missing_loading <- matrix(NA_real_, 2L, 2L, dimnames = list(c("nu1", "nu2"), c("L1", "L2")))
      learner_name <- sub("TMAIC_", "", method, fixed = TRUE)
      learner <- learned[[learner_name]]
      diagnostics <- if (is.null(learner)) list(status = "not_fitted", message = "", fit = NULL) else
        c(list(status = learner$status, message = learner$message), learner$diagnostics)
      # Keep learner diagnostics at the arm and fold level.
      diagnostics$folds <- NULL
      prediction_error <- setNames(rep(NA_real_, 2L), c("1", "2"))
      if (calibration$success && all(point$point_status == "ok")) prediction_error[] <- colMeans(
        (point$augmentation - data$source$scores$m[, c("1", "2")])^2 * calibration$r^2 * (1 -
        pi) / pi)
      methods[[method]] <- list(point = point$estimate, point_status = point$point_status,
        Omega = if (is.null(s$Omega)) missing_source else s$Omega,
        Omega_fo = if (is.null(s$Omega_fo)) missing_source else s$Omega_fo,
        D = if (is.null(s$target_loading)) missing_loading else s$target_loading,
        source_status = s$inference_status, fo_status = s$fo_inference_status,
        diagnostics = list(learner = diagnostics, prediction_error = prediction_error,
          point = point$diagnostics, source = s$diagnostics))
    }
    n_train <- vapply(c("1", "2"), function(arm) vapply(seq_len(p$K), function(k)
      sum(data$fold_id != k & A == arm), integer(1L)), integer(p$K))
    rownames(n_train) <- as.character(seq_len(p$K))
    allocations[[allocation]] <- list(p = prob, arm_counts = setNames(tabulate(as.integer(A), 2L),
      c("1", "2")),
      n_train = n_train, methods = methods)
    rm(learned, points, source)
  }
  weights <- calibration$r
  weight_summary <- if (!length(weights) || any(!is.finite(weights))) c(ESS = NA_real_,
    min = NA_real_, max = NA_real_) else
    c(ESS = sum(weights)^2 / sum(weights^2), min = min(weights), max = max(weights))
  answer <- list(schema = 1L, n = as.integer(n), replication_id = as.integer(replication_id),
    seed = as.integer(seed),
    rng_states = data$rng_states, rf_seeds = data$rf_seeds,
    calibration = list(status = calibration$status, message = calibration$message,
    coefficients = calibration$beta,
      diagnostics = calibration$diagnostics, weight_summary = weight_summary),
    fold_counts = setNames(tabulate(data$fold_id, nbins = p$K), as.character(seq_len(p$K))),
    targets = targets,
    allocations = allocations[names(p$allocation)])
  answer
}

# Check scientific completeness while allowing failed fits and missing arms.
validate_replica <- function(x, config, id) {
  scientific <- continuous_parameters()
  n <- config$n
  tryCatch({
    arms <- c("nu1", "nu2")
    target_names <- c("L1", "L2", "mu0", "mu2")
    status <- function(z) is.character(z) && !anyNA(z) && all(nzchar(z))
    mat <- function(z, rows, columns) is.matrix(z) && is.numeric(z) &&
      identical(dimnames(z), list(rows, columns))
    whole <- function(z) is.numeric(z) && !anyNA(z) && all(is.finite(z) & z >= 0 & z == floor(z))
    if (!is.list(x) || !identical(x$schema, 1L) || !is.null(x$debug) ||
      !identical(x$n, as.integer(n)) ||
      !identical(x$replication_id, as.integer(id)) || !identical(x$seed, config$seed) ||
      !identical(names(x$targets), scientific$target_versions) ||
      !identical(names(x$allocations), names(scientific$allocation)) ||
      !whole(x$fold_counts) || length(x$fold_counts) != scientific$K ||
      sum(x$fold_counts) != n) return(FALSE)
    if (!identical(names(x$rng_states), c("source", "target", "source_errors", "target_errors",
      "target_assignment", "folds", "uniforms", "rf")) ||
      !all(vapply(x$rng_states, function(z) is.integer(z) && length(z) == 7L &&
      !anyNA(z), logical(1L))) ||
      !identical(names(x$rf_seeds), names(scientific$allocation)) || !whole(x$rf_seeds) ||
      any(x$rf_seeds < 1L)) return(FALSE)
    for (target in x$targets) {
      if (!identical(names(target$point), target_names) ||
        !identical(names(target$point_status), target_names) ||
        !status(target$point_status) || any(target$point_status == "ok" & !is.finite(target$point)) ||
        !mat(target$Sigma_empirical, target_names, target_names) ||
        !mat(target$Sigma_known, target_names, target_names) ||
        !identical(is.na(target$Sigma_empirical), is.na(t(target$Sigma_empirical))) ||
        any(!is.finite(target$Sigma_known)) || !whole(target$arm_counts) ||
        sum(target$arm_counts) != n ||
        !is.null(target$rows)) return(FALSE)
    }
    for (name in names(x$allocations)) {
      a <- x$allocations[[name]]
      if (!identical(a$p, scientific$allocation[[name]]) || !whole(a$arm_counts) ||
        sum(a$arm_counts) != n ||
        !identical(names(a$methods), scientific$methods) ||
        !mat(a$n_train, as.character(seq_len(scientific$K)), c("1", "2")) ||
        !whole(a$n_train)) return(FALSE)
      for (m in a$methods) {
        if (!is.numeric(m$point) || !identical(names(m$point), arms) ||
          !identical(names(m$point_status), arms) ||
          !status(m$point_status) || any(m$point_status == "ok" & !is.finite(m$point)) ||
          !mat(m$Omega, arms, arms) || !mat(m$Omega_fo, arms, arms) ||
          !mat(m$D, arms, c("L1", "L2")) ||
          !status(m$source_status) || length(m$source_status) != 1L || !status(m$fo_status) ||
          length(m$fo_status) != 1L) return(FALSE)
        if (m$source_status == "ok" && (any(!is.finite(m$Omega)) || any(!is.finite(m$D))))
          return(FALSE)
        if (m$fo_status == "ok" && any(!is.finite(m$Omega_fo))) return(FALSE)
        fit <- m$diagnostics$learner$fit
        if (!is.null(fit) && (!whole(c(fit$planned, fit$attempted, fit$completed)) ||
          fit$completed > fit$attempted || fit$attempted > fit$planned)) return(FALSE)
      }
    }
    TRUE
  }, error = function(e) FALSE)
}
