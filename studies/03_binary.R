# Study 3. Binary outcomes
#
# A logistic-normal model gives the specified marginal risks. Each profile
# uses paired allocations, shared folds and a separate stream per sample size.
# A failed learner in one arm leaves the other arm available for inference.

# Compute the population quantities once per configuration. Only the returned
# function draws data, and it draws one source-target pair for the supplied ID.
make_replica <- function(config) {
  p <- binary_parameters()
  if (!is.numeric(config$n) || length(config$n) != 1L || !config$n %in% p$n_grid ||
      !identical(config$seed, 20260910L)) {
    stop("Invalid sample size or seed for study 3.")
  }
  if (!is.character(config$profile) || length(config$profile) != 1L ||
      !config$profile %in% p$profiles) {
    stop("Specify one of the two event profiles.")
  }
  population <- binary_population()
  function(id) {
    if (!is.numeric(id) || length(id) != 1L || !is.finite(id) ||
        id < 1L || id > 5000L || id != floor(id)) {
      stop("Expected a single replication ID from 1 to 5000.")
    }
    x <- binary_replication(config$profile, config$n, id, config$seed, population)
    if (!validate_replica(x, config, id)) stop("Incomplete binary record for ID ", id)
    x
  }
}

binary_parameters <- function() {
  Sigma <- matrix(c(
    1, .25, 0, 0, 0,
    .25, 1, 0, 0, 0,
    0, 0, 1, .30, .09,
    0, 0, .30, 1, .30,
    0, 0, .09, .30, 1
  ), 5L, dimnames = list(paste0("L", 1:5), paste0("L", 1:5)))
  list(d = .40, Sigma = Sigma, profiles = c("more_frequent", "less_frequent"),
    profile_labels = c(more_frequent = "More frequent events",
    less_frequent = "Less frequent events"),
    mu = list(more_frequent = c(`0` = 9 / 23, `1` = 6 / 13, `2` = 3 / 10),
    less_frequent = c(`0` = 1 / 7, `1` = 2 / 11, `2` = 1 / 10)),
    prognostic = .90, modifier = .40, n_grid = c(100L, 200L, 400L, 800L, 1600L),
    allocation = c(`1:1` = 1 / 2, `1:3` = 1 / 4), target_probability = 1 / 2, K = 5L,
    methods = c("MAIC", "TMAIC_LOGISTIC", "TMAIC_GAM", "TMAIC_RF", "TMAIC_oracle"),
    coordinates = c("theta_U_id", "theta_A_id", "theta_U_logit", "theta_A_logit", "nu1", "nu2",
    "delta12"),
    binary_coupling = "conditionally independent uniforms across treatments, individuals and trials",
    rng = list(study_stream_offset = 4000L, profile_stride = 2L,
      roles = c("source", "target", "source_binary1", "source_binary2", "target_binary0",
      "target_binary2", "target_assignment", "folds", "uniforms", "rf")),
    numerical = list(integrate_rel_tol = 1e-12, integrate_abs_tol = 1e-13, subdivisions = 500L,
      root_tol = 1e-12, root_interval = c(-20, 20), gauss_nodes = 100L, risk_check_tol = 1e-10,
      moment_check_tol = 1e-8))
}

# Calibrate both profiles and independently check risks and moments.
binary_population <- function() {
  p <- binary_parameters()
  cfg <- p$numerical
  integrals <- 0L
  integrate_normal <- function(f) {
    integrals <<- integrals + 1L
    z <- stats::integrate(function(x) f(x) * stats::dnorm(x), -Inf, Inf,
      rel.tol = cfg$integrate_rel_tol, abs.tol = cfg$integrate_abs_tol,
      subdivisions = cfg$subdivisions, stop.on.error = TRUE)
    if (!identical(z$message, "OK") || !is.finite(z$value)) stop("Population integration failed.")
    z$value
  }
  # Golub-Welsch for standard normal: the off-diagonal recurrence is sqrt(j).
  J <- matrix(0, cfg$gauss_nodes, cfg$gauss_nodes)
  j <- seq_len(cfg$gauss_nodes - 1L)
  J[cbind(j, j + 1L)] <- J[cbind(j + 1L, j)] <- sqrt(j)
  eig <- eigen(J, symmetric = TRUE)
  nodes <- eig$values
  weights <- eig$vectors[1L,]^2
  z <- c(0, 0, .60, .40, 0) / sqrt(.664)
  rho <- .174 / sqrt(.664)
  perpendicular <- (c(0, 0, 0, 0, 1) - rho * z) / sqrt(1 - rho^2)
  phi <- sqrt(.20) * c(1, 1, 0, 0, 0) / sqrt(5 / 2) + sqrt(.40) * z + sqrt(.40) * perpendicular
  psi <- c(1, -1, 0, 0, 0) / sqrt(3 / 2)
  eta <- c(L1 = p$d, L2 = -p$d)
  beta <- cbind(`0` = p$prognostic * phi - p$modifier * psi,
    `1` = p$prognostic * phi + p$modifier * psi,
    `2` = p$prognostic * phi - p$modifier * psi)
  rownames(beta) <- colnames(p$Sigma)
  stopifnot(abs(drop(crossprod(phi, p$Sigma %*% phi)) - 1) < 1e-12,
    abs(drop(crossprod(psi, p$Sigma %*% psi)) - 1) < 1e-12,
    abs(drop(crossprod(phi, p$Sigma %*% psi))) < 1e-12)
  sd_predictor <- sqrt(.97)
  profiles <- stats::setNames(vector("list", length(p$profiles)), p$profiles)
  for (profile in p$profiles) {
    mu <- p$mu[[profile]]
    alpha <- adaptive <- gaussian <- derivative <- gaussian_derivative <- first_moment <-
      stats::setNames(numeric(3L), names(mu))
    for (arm in names(mu)) {
      risk <- function(a) integrate_normal(function(x) stats::plogis(a + sd_predictor * x))
      alpha[[arm]] <- stats::uniroot(function(a) risk(a) - mu[[arm]], interval = cfg$root_interval,
        tol = cfg$root_tol, check.conv = TRUE)$root
      adaptive[[arm]] <- risk(alpha[[arm]])
      values <- stats::plogis(alpha[[arm]] + sd_predictor * nodes)
      gaussian[[arm]] <- sum(weights * values)
      derivative[[arm]] <- integrate_normal(function(x) {
        q <- stats::plogis(alpha[[arm]] + sd_predictor * x)
        q * (1 - q)
      })
      gaussian_derivative[[arm]] <- sum(weights * values * (1 - values))
      first_moment[[arm]] <- sum(weights * nodes * values) / sd_predictor
    }
    if (any(abs(adaptive - mu) > cfg$risk_check_tol) ||
      any(abs(gaussian - mu) > cfg$risk_check_tol) ||
      any(abs(derivative - gaussian_derivative) > cfg$moment_check_tol * (1 + abs(derivative))) ||
      any(abs(derivative - first_moment) > cfg$moment_check_tol *
      (1 + abs(derivative)))) stop("Independent population check failed.")
    # Stein identity: Cov(h,m_x) = Cov(h,beta_x'L) E[m_x(1-m_x)].
    cov_linear <- (p$Sigma %*% beta)[1:2, , drop = FALSE]
    cross <- sweep(cov_linear, 2L, derivative, "*")
    cross_check <- sweep(cov_linear, 2L, first_moment, "*")
    S <- rbind(cbind(p$Sigma[1:2, 1:2], cross[, "0"], cross[, "2"]),
      c(cross[, "0"], mu[["0"]] * (1 - mu[["0"]]) / p$target_probability, 0),
      c(cross[, "2"], 0, mu[["2"]] * (1 - mu[["2"]]) / (1 - p$target_probability)))
    dimnames(S) <- list(c("L1", "L2", "mu0", "mu2"), c("L1", "L2", "mu0", "mu2"))
    truth <- c(theta_U_id = mu[["1"]] - mu[["0"]], theta_A_id = mu[["1"]] - mu[["0"]],
      theta_U_logit = log(4 / 3), theta_A_logit = log(4 / 3), nu1 = mu[["1"]], nu2 = mu[["2"]],
      delta12 = mu[["1"]] - mu[["2"]])
    profiles[[profile]] <- list(profile = profile, label = p$profile_labels[[profile]], mu = mu,
      alpha = alpha, truth = truth,
      eta = eta, Sigma0 = S, correlation = stats::cov2cor(S), marginal_variance = diag(S),
      cross_blocks = cross,
      source_logit_intercept = alpha - 2 * p$d * c(`0` = -p$modifier, `1` = p$modifier,
      `2` = -p$modifier) / sqrt(3 / 2),
      numerical = list(adaptive_risks = adaptive, gaussian_risks = gaussian, residual = adaptive - mu,
        independent_residual = gaussian - mu, derivative = derivative,
        gaussian_derivative = gaussian_derivative,
        standardized_first_moment = first_moment, cross_block_independent_error = cross - cross_check,
        tolerances = cfg,
        method = "Adaptive Gaussian integration and uniroot; independent 100-node Golub-Welsch normal quadrature; Stein derivative versus Gaussian first moment"),
      covariance_provenance =
      "Observed Bernoulli target arm means: root-n covariance; exclusive centered influence indicators imply outcome cross-covariance zero")
  }
  result <- list(specification = p, profiles = profiles, eta = eta, Sigma_h = p$Sigma[1:2, 1:2],
    score_coefficients = list(phi = phi, psi = psi, outcome = beta), E_r2 = exp(8 * p$d^2 / 3),
    ESS_fraction = exp(-8 * p$d^2 / 3),
    moment_method = "Deterministic logistic-normal integration with independent quadrature verification", numerical_integrals = integrals)
  result
}

binary_scores <- function(L, profile, population) {
  p <- binary_parameters()
  if (!profile %in% p$profiles || !is.matrix(L) || !is.numeric(L) || any(!is.finite(L)) ||
    !identical(colnames(L), colnames(p$Sigma))) stop("Supply a valid profile and finite named L1-L5.")
  ref <- population$profiles[[profile]]
  if (is.null(ref) || !identical(population$specification, p))
    stop("Incompatible deterministic population reference.")
  plus <- (L[, "L1"] + L[, "L2"]) / sqrt(5 / 2)
  psi <- (L[, "L1"] - L[, "L2"] - 2 * p$d) / sqrt(3 / 2)
  Z <- (.60 * L[, "L3"] + .40 * L[, "L4"]) / sqrt(.664)
  rho <- .174 / sqrt(.664)
  perpendicular <- (L[, "L5"] - rho * Z) / sqrt(1 - rho^2)
  phi <- sqrt(.20) * plus + sqrt(.40) * Z + sqrt(.40) * perpendicular
  m <- cbind(`0` = stats::plogis(ref$alpha[["0"]] + p$prognostic * phi - p$modifier * psi),
    `1` = stats::plogis(ref$alpha[["1"]] + p$prognostic * phi + p$modifier * psi),
    `2` = stats::plogis(ref$alpha[["2"]] + p$prognostic * phi - p$modifier * psi))
  rownames(m) <- rownames(L)
  list(xi_plus = plus, xi_delta_d = psi, psi = psi, Z = Z, rho = rho, L5_perp = perpendicular,
    phi = phi, m = m,
    r = exp(-4 * p$d^2 / 3 + (4 * p$d / 3) * (L[, "L1"] - L[, "L2"])))
}

# Profile and sample size select a stream. The ID and role select its substreams.
binary_sample <- function(profile, n, replication_id, seed = 20260910L, population) {
  p <- binary_parameters()
  if (!is.character(profile) || length(profile) != 1L || !profile %in% p$profiles ||
    any(!vapply(list(n, replication_id, seed), function(x) is.numeric(x) && length(x) == 1L &&
      is.finite(x) && x >= 1 && x == floor(x) && x <= .Machine$integer.max, logical(1L))) ||
      !n %in% p$n_grid) stop("Invalid binary DGP coordinates.")
  n <- as.integer(n)
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, .GlobalEnv)
  }, add = TRUE)
  stream_index <- p$rng$study_stream_offset + p$rng$profile_stride * n + match(profile, p$profiles)
  states <- sim_rng_states(stream_index, as.integer(replication_id), as.integer(seed), p$rng$roles)
  assign(".Random.seed", states$source, .GlobalEnv)
  L <- matrix(stats::rnorm(n * 5L), n, 5L) %*% chol(p$Sigma)
  dimnames(L) <- list(paste0("s", seq_len(n)), colnames(p$Sigma))
  assign(".Random.seed", states$target, .GlobalEnv)
  L0 <- sweep(matrix(stats::rnorm(n * 5L), n, 5L) %*% chol(p$Sigma), 2L, c(p$d, -p$d, 0, 0, 0), "+")
  dimnames(L0) <- list(paste0("t", seq_len(n)), colnames(p$Sigma))
  scores <- binary_scores(L, profile, population)
  scores0 <- binary_scores(L0, profile, population)
  potentials <- function(probabilities, roles) {
    ans <- matrix(0L, n, length(roles), dimnames = dimnames(probabilities))
    for (j in seq_along(roles)) {
      assign(".Random.seed", states[[roles[j]]], .GlobalEnv)
      ans[, j] <- as.integer(stats::runif(n) < probabilities[, j])
    }
    ans
  }
  Y <- potentials(scores$m[, c("1", "2"), drop = FALSE], c("source_binary1", "source_binary2"))
  Y0 <- potentials(scores0$m[, c("0", "2"), drop = FALSE], c("target_binary0", "target_binary2"))
  assign(".Random.seed", states$target_assignment, .GlobalEnv)
  A0 <- stats::setNames(rand_A1(rep(p$target_probability, n), labels = c(0L, 2L))$A, rownames(L0))
  observed <- stats::setNames(Y0[cbind(seq_len(n), match(A0, colnames(Y0)))], rownames(L0))
  assign(".Random.seed", states$folds, .GlobalEnv)
  fold_id <- stats::setNames(sample.int(p$K, n, replace = TRUE), rownames(L))
  assign(".Random.seed", states$uniforms, .GlobalEnv)
  uniforms <- stats::setNames(stats::runif(n), rownames(L))
  assign(".Random.seed", states$rf, .GlobalEnv)
  rf_seeds <- stats::setNames(sample.int(.Machine$integer.max, length(p$allocation)),
    names(p$allocation))
  list(profile = profile, n = n, replication_id = as.integer(replication_id), seed = as.integer(seed),
    rng_states = states,
    source = list(L = L, h = L[, c("L1", "L2"), drop = FALSE], scores = scores, Y_potential = Y),
    target = list(L = L0, h = L0[, c("L1", "L2"), drop = FALSE], scores = scores0, Y_potential = Y0,
    A = A0, Y = observed),
    fold_id = fold_id, uniforms = uniforms, rf_seeds = rf_seeds)
}

# Empty arms invalidate only their own release coordinate and covariance row/column.
binary_target_release <- function(target, profile, population) {
  ref <- population$profiles[[profile]]
  if (is.null(ref)) stop("Unknown target profile.")
  n <- nrow(target$h)
  Y <- target$Y
  A <- target$A
  if (length(Y) != n || length(A) != n || anyNA(Y) || any(!Y %in% c(0, 1)) ||
    any(!A %in% c(0L, 2L))) stop("Invalid observed binary target.")
  eta <- colMeans(target$h)
  counts <- stats::setNames(tabulate(match(A, c(0L, 2L)), 2L), c("0", "2"))
  point <- c(eta, mu0 = if (counts[["0"]]) mean(Y[A == 0L]) else NA_real_, mu2 = if (counts[["2"]])
    mean(Y[A == 2L]) else NA_real_)
  rows <- matrix(NA_real_, n, 4L, dimnames = list(rownames(target$h), names(point)))
  rows[, 1:2] <- sweep(target$h, 2L, eta, "-")
  events <- stats::setNames(integer(2L), names(counts))
  for (arm in names(counts)) if (counts[[arm]]) {
    take <- A == as.integer(arm)
    column <- paste0("mu", arm)
    rows[, column] <- 0
    rows[take, column] <- (Y[take] - point[[column]]) / (counts[[arm]] / n)
    events[[arm]] <- sum(Y[take])
  }
  S <- crossprod(rows) / n
  d <- sqrt(diag(S))
  correlation <- S / outer(d, d)
  correlation[!is.finite(correlation)] <- NA_real_
  reasons <- matrix("ok", 4L, 4L, dimnames = dimnames(S))
  reasons[!is.finite(S)] <- "unavailable_covariance"
  reasons[is.finite(S) & (!is.finite(outer(d, d)) | outer(d, d) == 0)] <-
    "zero_or_unavailable_marginal_variance"
  answer <- list(point = point,
    point_status = stats::setNames(ifelse(is.finite(point), "ok", "empty_target_arm"), names(point)),
    Sigma_empirical = S, Sigma_known = ref$Sigma0, arm_counts = counts, events = events,
    non_events = counts - events,
    diagnostics = list(covariance_scale = "sqrt_n_target", divisor = n, row_means = colMeans(rows),
    correlation = correlation,
      correlation_status = reasons, marginal_variance = diag(S),
      provenance = "Observed target arm means; realized arm fractions; crossprod/n; no-event nonempty arm retains mean zero"))
  answer
}

# The separation test and the binary learners use the raw covariates.
BINARY_LEARNERS <- list(predictors = paste0("L", 1:5),
  separation = list(backend = "lpSolve", qr_tolerance = 1e-10, feasibility_tolerance = 1e-8,
    zero_objective = 1e-8, positive_objective = 1e-7, scale = 196L, presolve = 0L, timeout = 0L,
    column_scaling = "divide by max(1, max(abs(column)))",
    normalization = "L1 coefficient norm <= 1"),
  LOGISTIC = list(formula = "Y ~ 1 + L1 + L2 + L3 + L4 + L5", family = "binomial", link = "logit",
    control = list(epsilon = 1e-8, maxit = 100L, trace = FALSE), qr_tolerance = 1e-10,
    weighting = "none"),
  GAM = list(formula = paste("Y ~",
  paste(sprintf('s(L%d, bs = "cr", k = 4)', 1:5), collapse = " + ")),
    knots = stats::setNames(rep(list(c(-2, -2 / 3, 2 / 3, 2)), 5L), paste0("L", 1:5)),
    family = "binomial", link = "logit", method = "REML", optimizer = c("outer", "newton"),
    select = FALSE, gamma = 1,
    nominal_columns = 16L, null_columns = 6L, qr_tolerance = 1e-10, nullspace_tolerance = 1e-8,
    weighting = "none",
    control = list(nthreads = 1L, ncv.threads = 1L, irls.reg = 0, epsilon = 1e-7, maxit = 200L,
    mgcv.tol = 1e-7,
      mgcv.half = 15L, trace = FALSE, rank.tol = .Machine$double.eps^.5, nlm = list(), optim = list(),
      newton = list(),
      idLinksBases = TRUE, scalePenalty = TRUE, efs.lspmax = 15, efs.tol = .1, keepData = FALSE,
      scale.est = "fletcher", edge.correct = FALSE)),
  RF = list(probability = TRUE, num_trees = 500L, mtry = 3L, splitrule = "gini", min_node_size = 5L,
  min_bucket = 5L,
    replace = TRUE, sample_fraction = 1, case_weights = NULL, class_weights = NULL,
    importance = "none", oob_error = FALSE,
    keep_inbag = FALSE, write_forest = TRUE, num_threads = 1L, levels = c("0", "1"), event = "1",
    weighting = "none"))

.binary_resource_error <- function(message) is.character(message) && length(message) == 1L && grepl(
  "cannot allocate|bad_alloc|out of memory|memory exhausted|error reading from connection|SIGPIPE|interrupted",
  message, ignore.case = TRUE)

# The linear program checks for separation. Prediction uses the fitted model.
.binary_separation <- function(design, response) {
  cfg <- BINARY_LEARNERS$separation
  if (!is.matrix(design) || !is.numeric(design) || any(!is.finite(design)) ||
    length(response) != nrow(design) ||
    anyNA(response) || any(!response %in% c(0, 1))) stop("Invalid separation inputs.")
  if (!requireNamespace("lpSolve", quietly = TRUE)) stop("Package lpSolve is required.")
  q <- ncol(design)
  n <- nrow(design)
  rank <- qr(design, tol = cfg$qr_tolerance)$rank
  if (rank < q) return(list(status = "rank_deficient", separated = NA, subtype = "not_tested",
    rank = rank, backend_calls = 0L))
  scale <- pmax(1, apply(abs(design), 2L, max))
  Z <- sweep(design, 2L, scale, "/") * (2 * response - 1)
  signed <- cbind(Z, -Z)
  solve_lp <- function(complete = FALSE) {
    objective <- if (complete) c(rep(0, 2L * q), 1) else c(colSums(Z), -colSums(Z)) / n
    A <- if (complete) rbind(cbind(signed, -1), c(rep(1, 2L * q), 0)) else rbind(signed,
      rep(1, 2L * q))
    fit <- lpSolve::lp(direction = "max", objective.in = objective, const.mat = A,
      const.dir = c(rep(">=", n), "<="), const.rhs = c(rep(0, n), 1), transpose.constraints = TRUE,
      presolve = cfg$presolve, compute.sens = 0, all.int = FALSE, all.bin = FALSE, scale = cfg$scale,
      timeout = cfg$timeout)
    solution <- fit$solution
    if (fit$status != 0L || length(solution) != length(objective) || any(!is.finite(solution)) ||
      !is.finite(fit$objval))
      return(list(valid = FALSE, solver_status = fit$status, objective = fit$objval,
      reason = "solver_not_certified"))
    direction <- solution[seq_len(q)] - solution[q + seq_len(q)]
    margins <- drop(Z %*% direction)
    delta <- if (complete) solution[length(solution)] else 0
    value <- if (complete) delta else mean(margins)
    residual <- max(0, -min(solution), sum(solution[seq_len(2L * q)]) - 1,
      -min(margins - delta), abs(value - fit$objval))
    list(valid = is.finite(residual) && residual <= cfg$feasibility_tolerance,
      solver_status = fit$status,
      objective = fit$objval, recomputed_objective = value, certificate_residual = residual,
      minimum_margin = min(margins), maximum_margin = max(margins),
      split_L1 = sum(solution[seq_len(2L * q)]),
      direction = stats::setNames(direction / scale, colnames(design)))
  }
  weak <- tryCatch(solve_lp(), error = function(e) {
    if (.binary_resource_error(conditionMessage(e))) stop(e)
    list(valid = FALSE, reason = conditionMessage(e))
  })
  answer <- list(status = "separation_inconclusive", separated = NA, subtype = "inconclusive",
    rank = rank,
    column_scale = scale, backend = "lpSolve",
    version = as.character(numeric_version(getNamespaceVersion(loadNamespace("lpSolve")))),
    backend_calls = 1L, settings = cfg, weak = weak,
    interpretation =
    "Numerical LP diagnosis at prespecified tolerances, not an exact arithmetic certificate")
  if (!isTRUE(weak$valid)) return(answer)
  if (abs(weak$objective) <= cfg$zero_objective) {
    answer$status <- "overlap"
    answer$separated <- FALSE
    answer$subtype <- "none"
    return(answer)
  }
  if (weak$objective <= cfg$positive_objective) return(answer)
  answer$status <- "separation"
  answer$separated <- TRUE
  answer$subtype <- "complete_or_quasi"
  full <- tryCatch(solve_lp(TRUE), error = function(e) {
    if (.binary_resource_error(conditionMessage(e))) stop(e)
    list(valid = FALSE, reason = conditionMessage(e))
  })
  answer$complete <- full
  answer$backend_calls <- 2L
  if (isTRUE(full$valid)) {
    if (full$objective > cfg$positive_objective) answer$subtype <- "complete"
    else if (abs(full$objective) <= cfg$zero_objective) answer$subtype <- "quasi"
  }
  answer
}

# Check that the unpenalized GAM space spans the linear predictors.
.binary_gam_nullspace <- function(setup, linear_design) {
  cfg <- BINARY_LEARNERS$GAM
  X <- setup$X
  q <- ncol(X)
  S <- matrix(0, q, q)
  if (q != cfg$nominal_columns || length(setup$S) != 5L ||
    length(setup$off) != 5L) stop("GAM_basis_dimension_mismatch")
  for (j in seq_along(setup$S)) {
    at <- seq.int(setup$off[j], length.out = nrow(setup$S[[j]]))
    S[at, at] <- S[at, at] + setup$S[[j]]
  }
  eig <- eigen(S, symmetric = TRUE)
  cut <- cfg$qr_tolerance * max(1, max(abs(eig$values)))
  if (any(eig$values < -cut)) stop("GAM_penalty_not_nonnegative")
  null <- which(eig$values <= cut)
  positive <- which(eig$values > cut)
  X0 <- X %*% eig$vectors[, null, drop = FALSE]
  rank <- qr(X0, tol = cfg$qr_tolerance)$rank
  joined <- qr(cbind(X0, linear_design), tol = cfg$qr_tolerance)$rank
  remainder <- qr.resid(qr(linear_design, tol = cfg$qr_tolerance), X0)
  residual <- max(abs(remainder)) / max(1, max(abs(X0)))
  penalty_rows <- sweep(t(eig$vectors[, positive, drop = FALSE]), 1L, sqrt(eig$values[positive]), "*")
  augmented_rank <- qr(rbind(X, penalty_rows), tol = cfg$qr_tolerance)$rank
  if (length(null) != cfg$null_columns || rank != cfg$null_columns || joined != cfg$null_columns ||
    residual > cfg$nullspace_tolerance ||
    augmented_rank != q) stop("GAM_nullspace_or_penalized_rank_unverified")
  list(columns = q, design_rank = qr(X, tol = cfg$qr_tolerance)$rank, penalized_rank = augmented_rank,
    null_columns = length(null), null_rank = rank, joined_linear_rank = joined,
    linear_span_residual = residual,
    penalty_eigenvalues = eig$values, penalty_nullspace = "span(1,L1,L2,L3,L4,L5)")
}

# The explicit arm/fold loop retains the other arm when one vector is unavailable.
binary_learner <- function(method, X, Y, A, pi, folds = NULL, seed = NULL, separation = NULL) {
  if (!method %in% c("LOGISTIC", "GAM", "RF")) stop("Select LOGISTIC, GAM or RF.")
  if (!identical(colnames(X), BINARY_LEARNERS$predictors)) stop("Learners require raw ordered L1-L5.")
  data <- .augmentation_inputs(X, Y, A, pi)
  if (any(!data$Y %in% c(0, 1))) stop("Binary learner outcomes must be numeric 0/1.")
  cfg <- BINARY_LEARNERS[[method]]
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, .GlobalEnv)
  }, add = TRUE)
  if (method == "RF") {
    folds <- .augmentation_validate_folds(folds, data$row_id)
    if (folds$K != 5L || is.null(seed) || length(seed) != 1L || !is.finite(seed) || seed < 1 ||
      seed != floor(seed)) stop("RF requires five external iid folds and a positive seed.")
    set.seed(as.integer(seed), kind = "L'Ecuyer-CMRG", normal.kind = "Inversion",
      sample.kind = "Rejection")
    seeds <- matrix(sample.int(.Machine$integer.max, 2L * folds$K), folds$K, 2L,
      dimnames = list(as.character(1:5), data$arms))
    K <- folds$K
  } else {
    K <- 1L
    seeds <- matrix(NA_integer_, 1L, 2L, dimnames = list("full", data$arms))
  }
  predictions <- matrix(NA_real_, data$n, 2L, dimnames = list(data$row_id, data$arms))
  statuses <- stats::setNames(rep("ok", 2L), data$arms)
  sep_cache <- stats::setNames(vector("list", 2L), data$arms)
  calls <- list()
  for (k in seq_len(K)) for (j in seq_along(data$arms)) {
    arm <- data$arms[j]
    validation <- if (method == "RF") folds$fold_id == k else rep(TRUE, data$n)
    training <- data$A == arm & if (method == "RF") !validation else rep(TRUE, data$n)
    y <- data$Y[training]
    call_id <- length(calls) + 1L
    call <- list(arm = arm, fold = if (method == "RF") k else 0L, n_train = length(y),
      events = sum(y), non_events = sum(y == 0),
      n_validation = sum(validation), attempted = FALSE, backend_returned = FALSE, completed = FALSE,
      prediction_completed = FALSE,
      status = "pending", message = "", warnings = character(), seed = unname(seeds[k, j]),
      predictors = colnames(X))
    calls[[call_id]] <- call
    reject <- function(status, message = status) {
      calls[[call_id]]$status <<- status
      calls[[call_id]]$message <<- message
      if (!startsWith(status, "skipped")) statuses[j] <<- status
      invisible(NULL)
    }
    if (!any(validation)) {
      reject("skipped_empty_validation_fold")
      next
    }
    if (statuses[j] != "ok") {
      reject("skipped_arm_unavailable")
      next
    }
    if (!length(y)) {
      reject("empty_training_arm")
      next
    }
    if (all(y == 0) || all(y == 1)) {
      reject(if (all(y == 0)) "one_class_zero" else "one_class_one")
      next
    }
    train_X <- X[training, , drop = FALSE]
    new_X <- X[validation, , drop = FALSE]
    frame <- as.data.frame(train_X)
    frame$Y <- unname(y)
    warnings <- character()
    capture <- function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
    result <- tryCatch(withCallingHandlers({
      Z <- cbind(`(Intercept)` = 1, train_X)
      if (method != "RF") {
        if (qr(Z, tol = BINARY_LEARNERS$separation$qr_tolerance)$rank < ncol(Z))
          stop("rank_deficient")
        cached <- if (!is.null(separation)) separation[[arm]] else NULL
        if (!is.null(cached) && identical(cached$design, Z) && identical(cached$response, y)) {
          sep <- cached$result
          reused <- TRUE
        } else {
          sep <- .binary_separation(Z, y)
          reused <- FALSE
        }
        sep_cache[[arm]] <- list(design = Z, response = y, result = sep)
        calls[[call_id]]$separation <- sep
        calls[[call_id]]$separation_reused <- reused
        calls[[call_id]]$separation_backend_calls <- if (reused) 0L else sep$backend_calls
      }
      if (method == "LOGISTIC") {
        if (!identical(sep$status, "overlap")) stop(if (isTRUE(sep$separated))
          paste0("separation_", sep$subtype) else sep$status)
        calls[[call_id]]$attempted <- TRUE
        fit <- stats::glm.fit(x = Z, y = unname(y), family = stats::binomial(link = cfg$link),
          control = do.call(stats::glm.control, cfg$control), intercept = TRUE, singular.ok = FALSE)
        calls[[call_id]]$backend_returned <- TRUE
        calls[[call_id]]$diagnostics <- list(backend = "stats::glm.fit", rank = fit$rank,
          columns = ncol(Z),
          converged = fit$converged, iterations = fit$iter, boundary = fit$boundary,
          coefficients = fit$coefficients, control = cfg$control)
        if (!isTRUE(fit$converged)) stop("LOGISTIC_nonconvergence")
        if (fit$rank < ncol(Z)) stop("rank_deficient")
        if (any(!is.finite(fit$coefficients))) stop("nonfinite_coefficients")
        calls[[call_id]]$completed <- TRUE
        pred <- stats::plogis(drop(cbind(`(Intercept)` = 1, new_X) %*% fit$coefficients))
      } else if (method == "GAM") {
        if (!requireNamespace("mgcv", quietly = TRUE)) stop("Package mgcv is required.")
        formula <- stats::as.formula(cfg$formula, env = asNamespace("mgcv"))
        control <- do.call(mgcv::gam.control, cfg$control)

        setup <- mgcv::gam(formula, data = frame, family = stats::binomial(link = cfg$link),
          knots = cfg$knots,
          method = cfg$method, optimizer = cfg$optimizer, select = cfg$select, gamma = cfg$gamma,
          control = control,
          na.action = stats::na.fail, fit = FALSE)
        nullspace <- .binary_gam_nullspace(setup, Z)
        calls[[call_id]]$nullspace <- nullspace
        if (!identical(sep$status, "overlap")) stop(if (isTRUE(sep$separated))
          paste0("unpenalized_separation_", sep$subtype) else sep$status)
        calls[[call_id]]$attempted <- TRUE
        fit <- mgcv::gam(G = setup, method = cfg$method, optimizer = cfg$optimizer, gamma = cfg$gamma,
          control = control)
        calls[[call_id]]$backend_returned <- TRUE
        calls[[call_id]]$diagnostics <- list(backend = "mgcv",
          version = as.character(numeric_version(getNamespaceVersion(loadNamespace("mgcv")))),
          method = fit$method, optimizer = fit$optimizer, converged = fit$converged,
          outer = fit$outer.info$conv,
          rank = fit$rank, design = nullspace, edf = sum(fit$edf), edf_by_coefficient = fit$edf,
          sp = fit$sp,
          knots = lapply(fit$smooth, function(s) s$xp), penalty_rank = vapply(fit$smooth, function(s)
          s$rank, numeric(1L)),
          null_space = vapply(fit$smooth, function(s) s$null.space.dim, numeric(1L)),
          control = control, weighting = "none")
        if (!isTRUE(fit$converged) ||
          (!is.null(fit$outer.info$conv) &&
          fit$outer.info$conv != "full convergence")) stop("GAM_nonconvergence")
        if (any(!is.finite(stats::coef(fit))) || any(!is.finite(fit$edf)) ||
          any(!is.finite(fit$sp))) stop("nonfinite_GAM_coefficients_or_smoothing")
        if (fit$rank < cfg$nominal_columns) stop("GAM_penalized_rank_deficient")
        calls[[call_id]]$completed <- TRUE
        pred <- as.numeric(stats::predict(fit, newdata = as.data.frame(new_X), type = "response"))
      } else {
        if (!requireNamespace("ranger", quietly = TRUE) ||
          !"min.bucket" %in% names(formals(ranger::ranger))) stop("Installed ranger with min.bucket is required.")
        calls[[call_id]]$attempted <- TRUE
        fit <- ranger::ranger(x = train_X, y = factor(as.character(y), levels = cfg$levels),
          probability = cfg$probability,
          num.trees = cfg$num_trees, mtry = cfg$mtry, splitrule = cfg$splitrule,
          min.node.size = cfg$min_node_size,
          min.bucket = cfg$min_bucket, replace = cfg$replace, sample.fraction = cfg$sample_fraction,
          case.weights = cfg$case_weights, class.weights = cfg$class_weights,
          importance = cfg$importance,
          oob.error = cfg$oob_error, keep.inbag = cfg$keep_inbag, write.forest = cfg$write_forest,
          num.threads = cfg$num_threads, seed = unname(seeds[k, j]), verbose = FALSE,
          na.action = "na.fail")
        calls[[call_id]]$backend_returned <- TRUE
        if (is.null(fit$forest)) stop("RF_missing_forest")
        calls[[call_id]]$completed <- TRUE
        probability <- stats::predict(fit, data = new_X, num.threads = cfg$num_threads,
          seed = unname(seeds[k, j]))$predictions
        if (!is.matrix(probability) || !cfg$event %in% colnames(probability))
          stop("RF_event_probability_missing")
        pred <- as.numeric(probability[, cfg$event])
        calls[[call_id]]$diagnostics <- list(backend = "ranger",
          version = as.character(numeric_version(getNamespaceVersion(loadNamespace("ranger")))),
          probability = TRUE, event_column = cfg$event, columns = colnames(probability),
          treetype = fit$treetype,
          num_trees = fit$num.trees, num_threads = cfg$num_threads,
          prediction_seed = unname(seeds[k, j]), weighting = "none")
        rm(fit, probability)
      }
      if (!is.numeric(pred) || length(pred) != sum(validation) ||
        any(!is.finite(pred))) stop("nonfinite_or_misaligned_predictions")
      if (any(pred < 0 | pred > 1)) stop("predictions_outside_probability_range")
      # Numerical boundary warnings remain visible after certified overlap and
      # successful convergence. Every other warning makes this procedure unavailable.
      allowed <- grepl("fitted probabilities numerically 0 or 1 occurred", warnings, fixed = TRUE)
      if (length(warnings) && any(!allowed)) stop("unclassified_backend_warning")
      list(ok = TRUE, predictions = pred)
    }, warning = capture), error = function(e) {
      if (.binary_resource_error(conditionMessage(e))) stop(e)
      list(ok = FALSE, message = conditionMessage(e))
    })
    calls[[call_id]]$warnings <- unique(warnings)
    if (!result$ok) {
      reject(result$message, result$message)
      next
    }
    predictions[validation, j] <- result$predictions
    calls[[call_id]]$prediction_completed <- TRUE
    calls[[call_id]]$status <- "ok"
  }
  for (j in seq_along(statuses)) if (statuses[j] == "ok" &&
    any(!is.finite(predictions[, j]))) statuses[j] <- "incomplete_prediction_vector"
  attempted <- vapply(calls, function(x) isTRUE(x$attempted), logical(1L))
  completed <- vapply(calls, function(x) isTRUE(x$completed), logical(1L))
  skipped <- vapply(calls, function(x) startsWith(x$status, "skipped"), logical(1L))
  answer <- list(success = all(statuses == "ok"), status = if (all(statuses == "ok"))
    "ok" else "learner_partial_or_failed",
    message = paste(unique(statuses[statuses != "ok"]), collapse = "; "), regime = if (method == "RF")
    "cross_fitted" else "full_sample",
    predictions = predictions, row_id = data$row_id, arms = data$arms, arm_status = statuses,
    separation = sep_cache,
    diagnostics = list(arm_status = statuses, fold_sizes = if (method == "RF")
    tabulate(folds$fold_id, 5L) else NULL,
      fit = list(learner = method, settings = cfg, planned = 2L * K, attempted = sum(attempted),
      completed = sum(completed),
        excluded = sum(!attempted & !skipped), backend_failed = sum(attempted & !completed),
        skipped = sum(skipped), calls = calls,
        availability_contract =
        "A complete finite prediction vector is required per arm; other arms remain independent; no zero fallback")))
  answer
}

# Estimate outcomes and source covariances arm by arm when needed.
# The core joint validator rejects partial augmentation. This local marginal
# adapter preserves its two-ratio formula without replacing a failed arm by zero.
.binary_estimate <- function(fit, Y, A, design, augmentation = NULL) {
  checked <- .maic_source_inputs(fit, Y, A, design)
  Y <- checked$Y
  A <- checked$A
  n <- fit$n_source
  ids <- fit$row_id
  arms <- c("nu1", "nu2")
  a <- if (is.null(augmentation)) matrix(0, n, 2L, dimnames = list(ids, c("1", "2"))) else
    if (is.list(augmentation)) augmentation$predictions else augmentation
  if (!is.matrix(a) || !is.numeric(a) || !identical(dimnames(a), list(ids, c("1", "2"))))
    stop("Augmentation rows/arms differ.")
  if (all(is.finite(a))) return(maic_estimate(fit, Y, A, design, if (is.null(augmentation))
    NULL else a))
  nu <- N <- den <- alpha <- setNames(rep(NA_real_, 2L), arms)
  status <- setNames(rep("ok", 2L), arms)
  for (j in 1:2) {
    if (!isTRUE(fit$success)) {
      status[j] <- "calibration_failed"
      next
    }
    if (any(!is.finite(a[, j]))) {
      status[j] <- "augmentation_failed"
      next
    }
    w <- fit$r * (A == as.character(j)) / design$pi[, j]
    N[j] <- mean(w * (Y - a[, j]))
    den[j] <- mean(w)
    alpha[j] <- mean(fit$r * a[, j])
    if (!all(is.finite(c(N[j], den[j], alpha[j])))) status[j] <- "nonfinite_components" else
      if (den[j] == 0) status[j] <- "empty_arm" else {
        nu[j] <- N[j] / den[j] + alpha[j] / mean(fit$r)
        if (!is.finite(nu[j])) {
        nu[j] <- NA_real_
        status[j] <- "nonfinite_estimate"
      }
    }
  }
  list(estimate = nu, point_status = status, success = all(status == "ok"), method = "TMAIC_Hajek",
    normalization = "hajek", fit = fit, Y = Y, A = A, design = design, augmentation = a, n_source = n,
    row_id = ids,
    diagnostics = list(N = N, D = den, alpha = alpha,
    denominator_convention = "Two ratios; unavailable arms remain NA, without row deletion"))
}

# For partial records, keep the observable columns of the same one-group
# Bernoulli influence functions used for complete records.
.binary_source <- function(e, common) {
  arms <- c("nu1", "nu2")
  missing <- matrix(NA_real_, 2L, 2L, dimnames = list(arms, arms))
  if (all(e$point_status == "ok")) {
    out <- maic_source_inference(e, common)
    out$inference_status <- setNames(rep(out$inference_status, 2L), arms)
    out$fo_inference_status <- setNames(rep(out$fo_inference_status, 2L), arms)
    if (is.null(out$Omega)) out$Omega <- missing
    if (is.null(out$Omega_fo)) out$Omega_fo <- missing
    if (is.null(out$target_loading)) out$target_loading <- matrix(NA_real_, 2L, 2L,
      dimnames = list(arms, c("L1", "L2")))
    return(out)
  }
  if (!identical(common$fit, e$fit) || !identical(common$Y, e$Y) || !identical(common$A, e$A) ||
    !identical(common$pi, e$design$pi)) stop("Stale common source inputs.")
  design <- e$design
  n <- e$n_source
  if (!identical(design$route, "car") || !identical(design$strata, "all") ||
    any(design$pi != rep(design$pi[1L,], each = n)) ||
    length(design$V_Delta) != 1L) stop("Partial adapter requires homogeneous one-group Bernoulli.")
  out <- list(Omega = missing, Omega_fo = missing,
    target_loading = matrix(NA_real_, 2L, 2L, dimnames = list(arms, c("L1", "L2"))),
    inference_status = setNames(rep("point_unavailable", 2L), arms),
    fo_inference_status = setNames(rep("point_unavailable", 2L), arms),
    covariance_scale = "sqrt_n_source", route = "car", n_source = n,
    diagnostics = list(partial_adapter =
    "Selected columns of core Hajek Bernoulli rows; no zero substitution"))
  selected <- which(e$point_status == "ok")
  if (!length(selected)) return(out)
  r <- e$fit$r
  a <- e$augmentation[, selected, drop = FALSE]
  nu <- e$estimate[selected]
  b <- nu - colMeans(a * r)
  iw <- sapply(selected, function(j) as.numeric(e$A == as.character(j)) / design$pi[, j])
  residual <- (matrix(e$Y, n, length(selected)) - sweep(a, 2L, b, "+")) * r
  phi0 <- sweep(a, 2L, b - nu, "+") * r + iw * residual
  lambda <- vapply(seq_along(selected), function(k)
    mean(residual[e$A == as.character(selected[k]), k]), numeric(1L))
  loading <- lambda / design$pi[1L, selected] * ifelse(selected == 1L, 1, -1)
  cov_rows <- function(phi) {
    chi <- phi - sweep(iw - 1, 2L, lambda, "*")
    centered <- sweep(chi, 2L, colMeans(chi), "-")
    value <- crossprod(centered) / n + tcrossprod(loading) * as.numeric(design$V_Delta)
    dimnames(value) <- list(arms[selected], arms[selected])
    if (any(!is.finite(value))) return(NULL)
    checked <- tryCatch({
      .maic_effect_psd(value, "partial source covariance")
      TRUE
    }, error = function(e) FALSE)
    if (!checked) return(NULL)
    value
  }
  V0 <- cov_rows(phi0)
  out$fo_inference_status[selected] <- if (is.null(V0)) "invalid_computed_covariance" else "ok"
  if (!is.null(V0)) out$Omega_fo[selected, selected] <- V0
  out$phi_fo <- phi0
  out$residual <- residual
  out$lambda <- lambda
  if (!isTRUE(common$success)) {
    out$inference_status[selected] <- common$inference_status
    return(out)
  }
  calibration_rows <- sweep(e$fit$H * r, 2L, c(1, e$fit$eta), "-")
  phi <- sweep(sweep(a, 2L, b, "+") * r, 2L, nu, "-") - calibration_rows %*% t(common$B[selected, ,
    drop = FALSE]) + iw * residual
  V <- cov_rows(phi)
  out$inference_status[selected] <- if (is.null(V)) "invalid_computed_covariance" else "ok"
  if (!is.null(V)) out$Omega[selected, selected] <- V
  out$target_loading[selected,] <- common$B[selected, c("L1", "L2"), drop = FALSE]
  out$phi <- phi
  out$b <- b
  out
}

# Fit logistic regression first so the GAM can reuse its separation test.
binary_replication <- function(profile, n, replication_id, seed, population) {
  p <- binary_parameters()
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, .GlobalEnv)
  }, add = TRUE)
  data <- binary_sample(profile, n, replication_id, seed, population)
  target <- binary_target_release(data$target, profile, population)
  # The population covariance is available from binary_population().
  target$Sigma_known <- NULL
  calibration <- maic_calibrate(data$source$h, target$point[c("L1", "L2")])
  folds <- external_folds(data$fold_id, rownames(data$source$L), p$K,
    provenance = "Individual iid uniform labels independent of all sample and assignment roles; common across allocations")
  allocations <- list()
  for (allocation in names(p$allocation)) {
    prob <- p$allocation[[allocation]]
    A <- setNames(rand_A1(rep(prob, n), uniforms = data$uniforms)$A, rownames(data$source$L))
    pi <- cbind(`1` = rep(prob, n), `2` = rep(1 - prob, n))
    rownames(pi) <- names(A)
    Y <- setNames(data$source$Y_potential[cbind(seq_len(n), as.integer(A))], names(A))
    design <- maic_design(pi, setNames(rep("all", n), names(A)), route = "car", strata = "all",
      V_Delta = matrix(prob * (1 - prob), 1L, dimnames = list("all", "all")),
      V_Delta_provenance = "One-group homogeneous iid Bernoulli; p*(1-p)")
    learned <- list()
    for (learner in c("LOGISTIC", "GAM", "RF")) {
      learned[[learner]] <- binary_learner(learner, data$source$L, Y, A, pi,
        folds = if (learner == "RF") folds else NULL,
        seed = if (learner == "RF") data$rf_seeds[[allocation]] else NULL,
        separation = if (learner == "GAM") learned$LOGISTIC$separation else NULL)
    }
    common <- maic_inference_common(calibration, Y, A, design)
    points <- list(MAIC = .binary_estimate(calibration, Y, A, design),
      TMAIC_LOGISTIC = .binary_estimate(calibration, Y, A, design, learned$LOGISTIC),
      TMAIC_GAM = .binary_estimate(calibration, Y, A, design, learned$GAM),
      TMAIC_RF = .binary_estimate(calibration, Y, A, design, learned$RF),
      TMAIC_oracle = .binary_estimate(calibration, Y, A, design,
      data$source$scores$m[, c("1", "2"), drop = FALSE]))
    source <- lapply(points, .binary_source, common = common)
    methods <- setNames(vector("list", length(p$methods)), p$methods)
    for (method in p$methods) {
      point <- points[[method]]
      s <- source[[method]]
      learner <- learned[[sub("TMAIC_", "", method, fixed = TRUE)]]
      diagnostics <- if (is.null(learner)) list(status = "not_fitted", message = "", fit = NULL) else
        c(list(status = learner$status, message = learner$message), learner$diagnostics)
      diagnostics$folds <- NULL
      prediction_error <- setNames(rep(NA_real_, 2L), c("1", "2"))
      if (calibration$success) for (j in 1:2) if (all(is.finite(point$augmentation[, j])))
        prediction_error[j] <-
        mean((point$augmentation[, j] - data$source$scores$m[, as.character(j)])^2 * calibration$r^2 *
        (1 - pi[, j]) / pi[, j])
      methods[[method]] <- list(point = point$estimate, point_status = point$point_status,
        Omega = s$Omega, Omega_fo = s$Omega_fo, D = s$target_loading,
        source_status = s$inference_status, fo_status = s$fo_inference_status,
        diagnostics = list(learner = diagnostics, prediction_error = prediction_error,
        point = point$diagnostics, source = s$diagnostics))
    }
    n_train <- vapply(c("1", "2"), function(arm)
      vapply(seq_len(p$K), function(k) sum(data$fold_id != k & A == arm), integer(1L)), integer(p$K))
    rownames(n_train) <- as.character(seq_len(p$K))
    events <- setNames(vapply(c("1", "2"), function(arm) sum(Y[A == arm]), numeric(1L)), c("1", "2"))
    counts <- setNames(tabulate(as.integer(A), 2L), c("1", "2"))
    allocations[[allocation]] <- list(p = prob, arm_counts = counts, events = events,
      non_events = counts - events, n_train = n_train, methods = methods)
    rm(learned, points, source)
  }
  weights <- calibration$r
  weight_summary <- if (!length(weights) || any(!is.finite(weights))) c(ESS = NA_real_,
    min = NA_real_, max = NA_real_) else
    c(ESS = sum(weights)^2 / sum(weights^2), min = min(weights), max = max(weights))
  answer <- list(schema = 1L, profile = profile, n = as.integer(n),
    replication_id = as.integer(replication_id), seed = as.integer(seed),
    rng_states = data$rng_states, rf_seeds = data$rf_seeds,
    calibration = list(status = calibration$status, message = calibration$message,
    coefficients = calibration$beta, diagnostics = calibration$diagnostics,
    weight_summary = weight_summary),
    fold_counts = setNames(tabulate(data$fold_id, nbins = p$K), as.character(seq_len(p$K))),
    targets = list(observed = target),
    allocations = allocations[names(p$allocation)])
  answer
}

# Check scientific completeness while allowing failed fits and missing arms.
validate_replica <- function(x, config, id) {
  scientific <- binary_parameters()
  n <- config$n
  tryCatch({
    arms <- c("nu1", "nu2")
    target_names <- c("L1", "L2", "mu0", "mu2")
    status <- function(z) is.character(z) && !anyNA(z) && all(nzchar(z))
    mat <- function(z, rows, columns) is.matrix(z) && is.numeric(z) &&
      identical(dimnames(z), list(rows, columns))
    whole <- function(z) is.numeric(z) && !anyNA(z) && all(is.finite(z) & z >= 0 & z == floor(z))
    if (!is.list(x) || !identical(x$schema, 1L) || !is.null(x$debug) ||
      !identical(x$profile, config$profile) || !identical(x$n, as.integer(n)) ||
      !identical(x$replication_id, as.integer(id)) || !identical(x$seed, config$seed) ||
      !identical(names(x$targets), "observed") ||
      !identical(names(x$allocations), names(scientific$allocation)) ||
      !whole(x$fold_counts) || length(x$fold_counts) != scientific$K ||
      sum(x$fold_counts) != n) return(FALSE)
    if (!identical(names(x$rng_states), scientific$rng$roles) ||
      !all(vapply(x$rng_states, function(z) is.integer(z) && length(z) == 7L &&
      !anyNA(z), logical(1L))) ||
      !identical(names(x$rf_seeds), names(scientific$allocation)) || !whole(x$rf_seeds) ||
      any(x$rf_seeds < 1L)) return(FALSE)
    for (target in x$targets) {
      if (!identical(names(target$point), target_names) ||
        !identical(names(target$point_status), target_names) ||
        !status(target$point_status) || any(target$point_status == "ok" & !is.finite(target$point)) ||
        !mat(target$Sigma_empirical, target_names, target_names) || !is.null(target$Sigma_known) ||
        !identical(is.na(target$Sigma_empirical), is.na(t(target$Sigma_empirical))) ||
        !whole(target$arm_counts) || sum(target$arm_counts) != n ||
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
          !status(m$source_status) || !identical(names(m$source_status), arms) ||
          !status(m$fo_status) || !identical(names(m$fo_status), arms)) return(FALSE)
        for (j in which(m$source_status == "ok")) if (!is.finite(m$Omega[j, j]) ||
          any(!is.finite(m$D[j,]))) return(FALSE)
        for (j in which(m$fo_status == "ok")) if (!is.finite(m$Omega_fo[j, j])) return(FALSE)
        fit <- m$diagnostics$learner$fit
        if (!is.null(fit) && (!whole(c(fit$planned, fit$attempted, fit$completed)) ||
          fit$completed > fit$attempted || fit$attempted > fit$planned)) return(FALSE)
      }
    }
    TRUE
  }, error = function(e) FALSE)
}
