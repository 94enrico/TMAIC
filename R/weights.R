# Exact MAIC calibration.
# Profiled-intercept BFGS followed by ordinary damped Newton steps.
# No clipping, ridge, or pseudoinverse.

.maic_calibration_control <- function(control, p) {
  defaults <- list(balance_tolerance = 1e-8, rank_tolerance = 1e-10,
                   coefficient_start = rep(0, p), maxit = 1000L,
                   newton_maxit = 25L, reltol = 1e-12)
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || anyNA(names(control)) ||
       any(!nzchar(names(control))) || anyDuplicated(names(control))))) {
    stop("control must be a list with unique nonempty names.", call. = FALSE)
  }
  if (length(setdiff(names(control), names(defaults)))) {
    stop("Unknown calibration control field.", call. = FALSE)
  }
  for (key in names(control)) defaults[[key]] <- control[[key]]
  for (key in c("balance_tolerance", "rank_tolerance", "reltol")) {
    value <- defaults[[key]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value <= 0) {
      stop(paste0("control$", key, " must be one finite positive number."), call. = FALSE)
    }
  }
  for (key in c("maxit", "newton_maxit")) {
    value <- defaults[[key]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < as.integer(key == "maxit") || value != floor(value) ||
        value > .Machine$integer.max) {
      stop(paste0("control$", key, " must be a valid iteration count."), call. = FALSE)
    }
  }
  if (!is.numeric(defaults$coefficient_start) ||
      length(defaults$coefficient_start) != p ||
      any(!is.finite(defaults$coefficient_start))) {
    stop("control$coefficient_start must contain one finite slope per h column.", call. = FALSE)
  }
  defaults
}

# h contains only the non-intercept balance functions and explicit row labels.
# eta is the released vector of target moments, with the same names AND order.
# On success, r has mean one and beta parameterizes exp(H %*% beta).
# Invalid input raises an error; a sample/numerical failure returns success=FALSE
# and NA weights, so that failed calibration cannot silently enter estimation.
maic_calibrate <- function(h, eta, control = list()) {
  if (!is.matrix(h) || !is.numeric(h) || nrow(h) < 1L || any(!is.finite(h))) {
    stop("h must be a nonempty finite numeric matrix.", call. = FALSE)
  }
  n <- nrow(h)
  p <- ncol(h)
  labels <- colnames(h)
  if (p && (is.null(labels) || anyNA(labels) || any(!nzchar(labels)) ||
            anyDuplicated(labels))) {
    stop("h must have unique nonempty column names.", call. = FALSE)
  }
  if (any(labels %in% c("(Intercept)", "intercept", "Intercept", "h_0"))) {
    stop("h must exclude the intercept; calibration adds it once.", call. = FALSE)
  }
  row_id <- .maic_ids(rownames(h), n)
  if (!is.numeric(eta) || !is.null(dim(eta)) || length(eta) != p ||
      any(!is.finite(eta)) || (p && !identical(names(eta), labels))) {
    stop("eta must be finite and have names/order identical to colnames(h).", call. = FALSE)
  }
  if (!p) eta <- stats::setNames(numeric(0), character(0))
  ctl <- .maic_calibration_control(control, p)
  H <- cbind("(Intercept)" = 1, h)
  eta_full <- c("(Intercept)" = 1, eta)
  diagnostics <- list(balance_tolerance = ctl$balance_tolerance,
                      rank_tolerance = ctl$rank_tolerance,
                      reltol = ctl$reltol, regularization = "none")
  result <- function(success, status, message, r = rep(NA_real_, n),
                     beta = rep(NA_real_, p + 1L)) {
    list(success = success, status = status, message = message,
         r = stats::setNames(r, row_id),
         beta = stats::setNames(beta, colnames(H)), H = H, h = h,
         eta = eta, eta_full = eta_full, row_id = row_id, n_source = n,
         diagnostics = diagnostics)
  }
  if (!p) {
    diagnostics$balance_residual <- c("(Intercept)" = 0)
    diagnostics$max_abs_balance <- 0
    diagnostics$ess <- n
    diagnostics$optimizer_convergence <- 0L
    return(result(TRUE, "ok", "Exact intercept-only calibration.", rep(1, n), 0))
  }

  # Centering at eta and scaling columns changes coordinates only. It avoids
  # cancellation in logmeanexp(h alpha) - eta alpha and improves rank checks.
  centered <- sweep(h, 2L, eta, "-")
  scale <- apply(abs(centered), 2L, max)
  if (any(!is.finite(centered)) || any(!is.finite(scale))) {
    return(result(FALSE, "numerical_failure", "Centering the basis overflowed."))
  }
  if (any(scale == 0)) {
    return(result(FALSE, "rank_deficient", "The basis contains a constant column."))
  }
  z <- sweep(centered, 2L, scale, "/")
  augmented_rank <- qr(cbind(1, z), tol = ctl$rank_tolerance)$rank
  diagnostics$augmented_rank <- augmented_rank
  diagnostics$coordinate_scale <- stats::setNames(scale, labels)
  if (augmented_rank < p + 1L) {
    return(result(FALSE, "rank_deficient", "The intercept-augmented basis is rank deficient."))
  }
  # A finite positive tilt cannot put a nonconstant moment on or beyond either
  # coordinate boundary. This is a necessary check, not a general hull solver.
  if (any(eta <= apply(h, 2L, min) | eta >= apply(h, 2L, max))) {
    return(result(FALSE, "infeasible_target", "A target moment is on or outside the source coordinate boundary."))
  }

  profiled <- function(slope) {
    predictor <- drop(z %*% slope)
    if (any(!is.finite(predictor))) return(NULL)
    maximum <- max(predictor)
    scaled <- exp(predictor - maximum)
    scaled_mean <- mean(scaled)
    list(r = scaled / scaled_mean, log_mean_exp = maximum + log(scaled_mean))
  }
  objective <- function(slope) {
    values <- profiled(slope)
    if (is.null(values)) return(.Machine$double.xmax / 100)
    values$log_mean_exp
  }
  gradient <- function(slope) {
    values <- profiled(slope)
    if (is.null(values)) return(rep(.Machine$double.xmax / 100, p))
    colMeans(z * values$r)
  }
  warnings <- character(0)
  optimizer <- tryCatch(withCallingHandlers(
    stats::optim(ctl$coefficient_start * scale, objective, gradient, method = "BFGS",
                 control = list(maxit = ctl$maxit, reltol = ctl$reltol)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) e)
  diagnostics$optimizer_warnings <- unique(warnings)
  if (inherits(optimizer, "error")) {
    return(result(FALSE, "optimizer_failure", conditionMessage(optimizer)))
  }
  diagnostics$optimizer_convergence <- optimizer$convergence
  if (optimizer$convergence != 0L) {
    return(result(FALSE, "optimizer_failure", "BFGS did not converge."))
  }

  slope <- optimizer$par
  newton_iterations <- 0L
  newton_message <- "No refinement requested."
  refinement_target <- max(10 * .Machine$double.eps,
                           min(1e-12, ctl$balance_tolerance / (10 * max(scale))))
  for (iteration in seq_len(ctl$newton_maxit)) {
    values <- profiled(slope)
    if (is.null(values)) break
    score <- colMeans(z * values$r)
    if (max(abs(score)) <= refinement_target) {
      newton_message <- "Moment refinement converged."
      break
    }
    z_centered <- sweep(z, 2L, score, "-")
    hessian <- crossprod(z_centered, z_centered * values$r) / n
    step <- tryCatch(solve(hessian, score, tol = ctl$rank_tolerance),
                     error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step))) {
      newton_message <- "Singular or nonfinite Newton system."
      break
    }
    accepted <- FALSE
    step_scale <- 1
    for (line_search in seq_len(25L)) {
      candidate <- slope - step_scale * step
      candidate_values <- profiled(candidate)
      if (!is.null(candidate_values) &&
          max(abs(colMeans(z * candidate_values$r))) < max(abs(score))) {
        slope <- candidate
        accepted <- TRUE
        break
      }
      step_scale <- step_scale / 2
    }
    if (!accepted) {
      newton_message <- "No improving Newton step found."
      break
    }
    newton_iterations <- iteration
    newton_message <- "Maximum Newton iterations reached."
  }
  diagnostics$newton_iterations <- newton_iterations
  diagnostics$newton_message <- newton_message
  values <- profiled(slope)
  if (is.null(values)) {
    return(result(FALSE, "numerical_failure", "Nonfinite profiled weights."))
  }
  r <- values$r
  beta_slope <- slope / scale
  beta <- c(-values$log_mean_exp - sum(eta * beta_slope), beta_slope)
  balance <- colMeans(H * r) - eta_full
  score <- colMeans(z * r)
  z_centered <- sweep(z, 2L, score, "-")
  hessian <- crossprod(z_centered, z_centered * r) / n
  diagnostics$profiled_hessian_rcond <- rcond(hessian)
  diagnostics$balance_residual <- balance
  diagnostics$max_abs_balance <- max(abs(balance))
  diagnostics$mean_r <- mean(r)
  diagnostics$range_r <- range(r)
  diagnostics$ess <- sum(r)^2 / sum(r^2)
  diagnostics$objective <- values$log_mean_exp
  if (any(!is.finite(beta)) || any(!is.finite(r)) || any(r <= 0) ||
      !is.finite(diagnostics$profiled_hessian_rcond) ||
      diagnostics$profiled_hessian_rcond <= ctl$rank_tolerance) {
    return(result(FALSE, "numerical_failure", "Nonpositive weights, nonfinite coefficients, or numerically singular profiled Hessian."))
  }
  if (!is.finite(diagnostics$max_abs_balance) ||
      diagnostics$max_abs_balance > ctl$balance_tolerance) {
    return(result(FALSE, "balance_failure", "Calibration did not attain the required absolute moment tolerance."))
  }
  result(TRUE, "ok", "Calibration converged with positive weights and verified moment balance.", r, beta)
}

# Competitors use separate bases and combined weights. The exact design pi is
# metadata for the original homogeneous equations, never a second IPW factor.
.maic_competitor_basis <- function(x, ids, label) {
  if (is.null(x)) return(matrix(numeric(0), length(ids), 0L,
                              dimnames = list(ids, character(0))))
  if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x)) ||
      !identical(rownames(x), ids) || (ncol(x) &&
      (is.null(colnames(x)) || anyNA(colnames(x)) || any(!nzchar(colnames(x))) ||
       anyDuplicated(colnames(x)) || any(colnames(x) %in%
         c("(Intercept)", "intercept", "Intercept", "h_0")))))
    stop(paste(label, "must be an aligned numeric basis without intercept."), call. = FALSE)
  x
}

.maic_competitor_design <- function(A, design, ids) {
  .maic_vector(A, ids, "A", numeric = FALSE)
  if (any(!as.character(A) %in% c("1", "2")))
    stop("A labels must be source arms 1 and 2.", call. = FALSE)
  if (!is.list(design) || !identical(design$row_id, ids))
    stop("design rows do not align with the weight fit.", call. = FALSE)
  .maic_matrix(design$pi, ids, c("1", "2"), "design$pi")
  if (any(design$pi <= 0 | design$pi >= 1) ||
      any(abs(rowSums(design$pi) - 1) > 1e-12))
    stop("Invalid exact design margins.", call. = FALSE)
  setNames(as.character(A), ids)
}

# A necessary finite-sample span check accompanies the population assumption:
# the supplied fixed basis must represent the known margin function on its
# entire support, not merely on the rows currently observed.
.maic_competitor_span <- function(x, y, tolerance = 1e-10) {
  q <- qr(x, tol = tolerance)
  residual <- qr.resid(q, y)
  max(abs(residual)) <= tolerance * max(1, abs(y))
}

# Chen equations (11)--(13). G_C is additional balance,
# distinct from design$G. design_offset explicitly extends log w_x by
# -log pi_x(G), guaranteeing r/pi_x is represented whenever log r is in H.
fit_chen_weights <- function(h, eta, A, design, G_C = NULL,
                             margin_model = c("original", "design_offset"),
                             control = list()) {
  margin_model <- match.arg(margin_model)
  ids <- .maic_ids(rownames(h), nrow(h))
  h <- .maic_competitor_basis(h, ids, "h")
  if (!is.numeric(eta) || !is.null(dim(eta)) || length(eta) != ncol(h) ||
      any(!is.finite(eta)) || (length(eta) && !identical(names(eta), colnames(h))))
    stop("eta must have names/order identical to h.", call. = FALSE)
  if (!length(eta)) eta <- setNames(numeric(0), character(0))
  G_C <- .maic_competitor_basis(G_C, ids, "G_C")
  A <- .maic_competitor_design(A, design, ids)
  H <- cbind("(Intercept)" = 1, h)
  n <- nrow(H); q <- ncol(H); k <- ncol(G_C); d <- 2L * q + k
  zero <- H * 0
  C1 <- cbind(H, zero, G_C); C2 <- cbind(zero, H, -G_C)
  parameter_names <- c(paste0("lambda1:", colnames(H)),
                       paste0("lambda2:", colnames(H)),
                       if (k) paste0("gamma:", colnames(G_C)) else character(0))
  colnames(C1) <- colnames(C2) <- parameter_names
  C <- C1; C[A == "2", ] <- C2[A == "2", , drop = FALSE]
  offset <- if (margin_model == "design_offset") -log(design$pi) else design$pi * 0
  observed_offset <- offset[cbind(seq_len(n), as.integer(A))]
  target <- c(1, eta, 1, eta, rep(0, k))
  represented <- margin_model == "design_offset" ||
    .maic_competitor_span(rbind(C1, C2), c(-log(design$pi[, 1]), -log(design$pi[, 2])))
  ctl <- .maic_calibration_control(control, d)
  ans <- list(success = FALSE, status = "not_fitted", message = "", method = "Chen",
              h = h, H = H, eta = eta, eta_full = c("(Intercept)" = 1, eta),
              G_C = G_C, A = A, pi = design$pi, row_id = ids, n_source = n,
              margin_model = margin_model, margin_represented = represented,
              offset = offset, coefficient = setNames(rep(NA_real_, d), parameter_names),
              arm_weights = matrix(NA_real_, n, 2L, dimnames = list(ids, c("1", "2"))),
              C1 = C1, C2 = C2, diagnostics = list(regularization = "none",
                margin_condition = "log(r) in span(H); design margin offset or population span representation"))
  fail <- function(status, message) { ans$status <- status; ans$message <- message; ans }
  if (qr(C, tol = ctl$rank_tolerance)$rank < d)
    return(fail("rank_deficient", "Chen joint balance basis lacks rank; no basis dropped."))
  scale <- apply(abs(C), 2L, max)
  Cs <- sweep(C, 2L, scale, "/"); ts <- target / scale
  objective <- function(b) {
    w <- exp(drop(Cs %*% b) + observed_offset)
    if (any(!is.finite(w))) return(.Machine$double.xmax / 100)
    mean(w) - sum(ts * b)
  }
  gradient <- function(b) colMeans(Cs * exp(drop(Cs %*% b) + observed_offset)) - ts
  start <- ctl$coefficient_start
  # Arm intercepts give unit weighted totals before balancing other moments.
  if (all(start == 0)) for (j in 1:2)
    start[(j - 1L) * q + 1L] <- -log(mean((A == as.character(j)) * exp(observed_offset)))
  opt <- tryCatch(stats::optim(start * scale, objective, gradient, method = "BFGS",
                              control = list(maxit = ctl$maxit, reltol = ctl$reltol)),
                  error = function(e) e)
  if (inherits(opt, "error")) return(fail("optimizer_failure", conditionMessage(opt)))
  ans$diagnostics$optimizer_convergence <- opt$convergence
  if (opt$convergence != 0L) return(fail("optimizer_failure", "Chen BFGS did not converge."))
  b <- opt$par
  for (iteration in seq_len(ctl$newton_maxit)) {
    w <- exp(drop(Cs %*% b) + observed_offset)
    score <- colMeans(Cs * w) - ts
    if (max(abs(score * scale)) < min(1e-11, ctl$balance_tolerance / 10)) break
    step <- tryCatch(solve(crossprod(Cs, Cs * w) / n, score,
                           tol = ctl$rank_tolerance), error = function(e) NULL)
    if (is.null(step)) break
    improved <- FALSE
    for (ls in 0:24) {
      candidate <- b - step / 2^ls
      gs <- gradient(candidate)
      if (all(is.finite(gs)) && max(abs(gs)) < max(abs(score))) {
        b <- candidate; improved <- TRUE; break
      }
    }
    if (!improved) break
  }
  beta <- setNames(b / scale, parameter_names)
  W <- cbind(exp(drop(C1 %*% beta) + offset[, 1]),
             exp(drop(C2 %*% beta) + offset[, 2]))
  dimnames(W) <- list(ids, c("1", "2"))
  w <- W[cbind(seq_len(n), as.integer(A))]
  residual <- colMeans(C * w) - target
  ans$diagnostics$balance_residual <- setNames(residual, parameter_names)
  ans$diagnostics$max_abs_balance <- max(abs(residual))
  ans$diagnostics$range_weights <- range(W)
  ans$diagnostics$extreme_weights <- max(W) / min(W) > 1e6
  if (any(!is.finite(W)) || any(W <= 0) || any(!is.finite(beta)))
    return(fail("numerical_failure", "Nonfinite or nonpositive Chen weights; no clipping."))
  J <- crossprod(Cs, Cs * w) / n
  ans$diagnostics$jacobian_rcond <- rcond(J)
  if (!is.finite(rcond(J)) || rcond(J) <= ctl$rank_tolerance)
    return(fail("singular_entropy_jacobian", "Chen entropy Jacobian is numerically singular."))
  if (max(abs(residual)) > ctl$balance_tolerance)
    return(fail("balance_failure", "Chen balance tolerance was not attained."))
  ans$coefficient <- beta; ans$arm_weights <- W; ans$success <- TRUE; ans$status <- "ok"
  ans$message <- "Chen entropy equations solved; combined weights require no further 1/pi."
  ans
}

# The transport fit is supplied once; Z excludes its intercept. The explicit
# extension uses logit(pi_1(G)) as known offset with a free unpenalized Z slope.
fit_remiro_azocar_weights <- function(transport_fit, A, design, Z = NULL,
                                     margin_model = c("original", "design_offset"),
                                     control = list()) {
  margin_model <- match.arg(margin_model)
  if (!is.list(transport_fit) || is.null(transport_fit$row_id))
    stop("transport_fit must be a maic_calibrate result.", call. = FALSE)
  f <- transport_fit; ids <- .maic_ids(f$row_id, f$n_source)
  A <- .maic_competitor_design(A, design, ids)
  Z <- cbind("(Intercept)" = 1, .maic_competitor_basis(Z, ids, "Z"))
  if (length(intersect(names(control), c("coefficient_start", "newton_maxit"))))
    stop("2SMAIC control supports balance_tolerance, rank_tolerance, maxit and reltol.", call. = FALSE)
  ctl <- .maic_calibration_control(control, ncol(Z))
  offset <- if (margin_model == "design_offset") stats::qlogis(design$pi[, 1]) else rep(0, length(ids))
  represented <- margin_model == "design_offset" ||
    .maic_competitor_span(Z, stats::qlogis(design$pi[, 1]))
  ans <- list(success = FALSE, status = "transport_failed", message = "Transport calibration failed.",
              method = "Remiro_Azocar", transport_fit = f, H = f$H, h = f$h,
              eta = f$eta, eta_full = f$eta_full, row_id = ids, n_source = f$n_source,
              A = A, pi = design$pi, Z = Z, offset = offset,
              margin_model = margin_model, margin_represented = represented,
              coefficient = setNames(rep(NA_real_, ncol(Z)), colnames(Z)), propensity = NULL,
              arm_weights = matrix(NA_real_, length(ids), 2L, dimnames = list(ids, c("1", "2"))),
              diagnostics = list(regularization = "none", treatment_fit_weights = "unweighted",
                margin_condition = "log(r) in span(H); true logit(pi) in offset plus span(Z)"))
  fail <- function(status, message) { ans$status <- status; ans$message <- message; ans }
  if (!isTRUE(f$success)) return(ans)
  .maic_vector(f$r, ids, "transport_fit$r")
  if (any(f$r <= 0) || abs(mean(f$r) - 1) > 1e-10)
    stop("transport_fit weights must be positive with mean one.", call. = FALSE)
  if (qr(Z, tol = ctl$rank_tolerance)$rank < ncol(Z))
    return(fail("rank_deficient", "Propensity basis lacks rank; no columns dropped."))
  warnings <- character(0)
  model <- tryCatch(withCallingHandlers(stats::glm.fit(Z, as.numeric(A == "1"),
    family = stats::binomial(), offset = offset,
    control = stats::glm.control(epsilon = ctl$reltol, maxit = ctl$maxit)),
    warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) e)
  ans$diagnostics$warnings <- unique(warnings)
  if (inherits(model, "error")) return(fail("logistic_failure", conditionMessage(model)))
  e <- stats::plogis(drop(Z %*% model$coefficients) + offset)
  K <- crossprod(Z, Z * (e * (1 - e))) / f$n_source
  ans$diagnostics$converged <- model$converged
  ans$diagnostics$boundary <- model$boundary
  ans$diagnostics$range_propensity <- range(e)
  ans$diagnostics$extreme_propensity <- any(pmin(e, 1 - e) < 1e-6)
  ans$diagnostics$jacobian_rcond <- rcond(K)
  if (!isTRUE(model$converged) || isTRUE(model$boundary) || any(!is.finite(e)) ||
      any(e <= 0 | e >= 1) || any(!is.finite(model$coefficients)) ||
      any(grepl("0 or 1|did not converge|separat", warnings)))
    return(fail("logistic_failure", "Nonregular logistic fit (convergence, boundary or separation); no fallback."))
  if (!is.finite(rcond(K)) || rcond(K) <= ctl$rank_tolerance)
    return(fail("singular_propensity_jacobian", "Propensity information matrix is numerically singular."))
  score <- colMeans(Z * (as.numeric(A == "1") - e))
  ans$diagnostics$max_abs_score <- max(abs(score))
  if (max(abs(score)) > ctl$balance_tolerance)
    return(fail("logistic_score_failure", "Logistic score tolerance was not attained."))
  W <- cbind("1" = f$r / e, "2" = f$r / (1 - e)); rownames(W) <- ids
  if (any(!is.finite(W))) return(fail("nonfinite_weights", "Combined weights overflowed."))
  ans$coefficient <- model$coefficients; ans$propensity <- setNames(e, ids)
  ans$arm_weights <- W; ans$success <- TRUE; ans$status <- "ok"
  ans$message <- "Unpenalized two-stage weights fitted; exact design pi remains separate."
  ans
}
