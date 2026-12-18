# Raw-IPW calibration sensitivity independent of a.
# Kept separate so methods using the SAME data, pi, and fit reuse J/M/B.
maic_inference_common <- function(fit, Y, A, design) {
  checked <- .maic_source_inputs(fit, Y, A, design)
  Y <- checked$Y
  A <- checked$A
  ans <- list(success = FALSE, inference_status = "calibration_failed", B = NULL,
              J = NULL, M = NULL, fit = fit, Y = Y, A = A, pi = design$pi,
              row_id = fit$row_id, n_source = fit$n_source, eta = fit$eta)
  if (!isTRUE(fit$success)) return(ans)
  H <- fit$H
  r <- fit$r
  J <- crossprod(H, H * r) / fit$n_source
  iw <- cbind(A == "1", A == "2") / design$pi
  M <- crossprod(iw * as.numeric(r * Y), H) / fit$n_source
  dimnames(M) <- list(c("nu1", "nu2"), colnames(H))
  ans$J <- J
  ans$M <- M
  B <- tryCatch(t(solve(J, t(M))), error = function(e) NULL)
  if (is.null(B) || any(!is.finite(B))) {
    ans$inference_status <- "singular_calibration_jacobian"
    return(ans)
  }
  dimnames(B) <- dimnames(M)
  ans$B <- B
  ans$success <- TRUE
  ans$inference_status <- "ok"
  ans
}

# Software CAR extension of K, using the ENTIRE joint score vector F.
# a_xg=E(F|A=x,G=g), L_g=a_1g-a_2g, F^c=F-(I_1-pi_1)L_G.
# Under conditional randomization, a centered-score CLT independent of the
# allocation-imbalance CLT gives Cov(F^c)+L V_Delta L'. Apply -R J^-1 only
# after this decomposition; entropy/propensity scores are not working-iid.
.maic_competitor_score_cov <- function(score, A, design) {
  ans <- list(success = FALSE, status = "missing_strata")
  if (is.null(design$G)) { ans$status <- "missing_strata"; return(ans) }
  if (design$route != "car") {
    ans$status <- "competitor_requires_car_components"; return(ans)
  }
  if (is.null(design$V_Delta)) { ans$status <- "missing_V_Delta"; return(ans) }
  n <- nrow(score); d <- ncol(score); strata <- design$strata
  L <- matrix(NA_real_, d, length(strata), dimnames = list(colnames(score), strata))
  counts <- matrix(0L, 2L, length(strata), dimnames = list(c("1", "2"), strata))
  cell_means <- array(NA_real_, c(d, 2L, length(strata)),
                      dimnames = list(colnames(score), c("1", "2"), strata))
  for (g in strata) for (j in 1:2) {
    ix <- design$G == g & A == as.character(j)
    counts[j, g] <- sum(ix)
    if (any(ix)) cell_means[, j, g] <- colMeans(score[ix, , drop = FALSE])
  }
  ans$cell_counts <- counts; ans$cell_means <- cell_means
  if (any(counts == 0L)) { ans$status <- "empty_arm_stratum"; return(ans) }
  for (g in strata) L[, g] <- cell_means[, 1, g] - cell_means[, 2, g]
  centered_score <- score - (as.numeric(A == "1") - design$pi[, 1]) *
    t(L[, match(design$G, strata), drop = FALSE])
  centered <- sweep(centered_score, 2L, colMeans(centered_score), "-")
  contribution <- L %*% design$V_Delta %*% t(L)
  covariance <- crossprod(centered) / n + contribution
  if (any(!is.finite(covariance))) { ans$status <- "nonfinite_covariance"; return(ans) }
  ans$success <- TRUE; ans$status <- "ok"; ans$covariance <- covariance
  ans$chi <- centered_score; ans$loading <- L
  ans$design_contribution <- contribution
  ans
}

# All empirical derivatives below differentiate the actual joint equations.
# target_derivative=d P(F)/d eta; parameter_map=-R J^-1. Consequently the
# release loading is parameter_map %*% target_derivative, not an assumed B.
.maic_competitor_equations <- function(e) {
  f <- e$fit; n <- e$n_source; H <- f$H; q <- ncol(H); p <- length(f$eta)
  I <- cbind(e$A == "1", e$A == "2")
  W <- f$arm_weights
  outcome_score <- I * W * sweep(matrix(e$Y, n, 2L), 2L, e$estimate, "-")
  D <- colMeans(I * W)
  Eeta <- rbind(matrix(0, 1L, p), diag(p))
  if (e$method == "Chen") {
    C <- f$C1; C[e$A == "2", ] <- f$C2[e$A == "2", , drop = FALSE]
    w <- W[cbind(seq_len(n), as.integer(e$A))]
    k <- ncol(f$G_C); d <- ncol(C)
    score <- sweep(C * w, 2L, c(f$eta_full, f$eta_full, rep(0, k)), "-")
    Jn <- crossprod(C, C * w) / n
    M <- rbind(colMeans(f$C1 * outcome_score[, 1]),
               colMeans(f$C2 * outcome_score[, 2]))
    Tn <- rbind(-Eeta, -Eeta, matrix(0, k, p))
    nuisance_names <- names(f$coefficient)
    parameters <- f$coefficient
  } else {
    r <- f$transport_fit$r; Z <- f$Z; propensity <- f$propensity; k <- ncol(Z); d <- q + k
    score <- cbind(sweep(H * r, 2L, f$eta_full, "-"),
                   Z * (as.numeric(e$A == "1") - propensity))
    Jn <- matrix(0, d, d)
    Jn[seq_len(q), seq_len(q)] <- crossprod(H, H * r) / n
    iz <- q + seq_len(k)
    Jn[iz, iz] <- -crossprod(Z, Z * (propensity * (1 - propensity))) / n
    M <- cbind(rbind(colMeans(H * outcome_score[, 1]), colMeans(H * outcome_score[, 2])),
               rbind(colMeans(Z * (-outcome_score[, 1] * (1 - propensity))),
                     colMeans(Z * (outcome_score[, 2] * propensity))))
    Tn <- rbind(-Eeta, matrix(0, k, p))
    nuisance_names <- c(paste0("beta:", colnames(H)), paste0("alpha:", colnames(Z)))
    parameters <- c(f$transport_fit$beta, f$coefficient)
  }
  pn <- c(nuisance_names, "nu1", "nu2")
  J <- matrix(0, d + 2L, d + 2L, dimnames = list(pn, pn))
  J[seq_len(d), seq_len(d)] <- Jn
  J[d + 1:2, seq_len(d)] <- M
  J[d + 1:2, d + 1:2] <- -diag(D, 2L)
  score <- cbind(score, outcome_score); dimnames(score) <- list(e$row_id, pn)
  T <- rbind(Tn, matrix(0, 2L, p)); dimnames(T) <- list(pn, names(f$eta))
  R <- matrix(0, 2L, d + 2L, dimnames = list(c("nu1", "nu2"), pn))
  R[, d + 1:2] <- diag(2L)
  list(score = score, jacobian = J, target_derivative = T, selector = R,
       parameters = setNames(c(parameters, e$estimate), pn),
       fo_rows = sweep(outcome_score, 2L, D, "/"))
}

.maic_competitor_source_inference <- function(estimate, method) {
  if (!is.list(estimate) || !identical(estimate$method, method))
    stop(paste("estimate must be the", method, "point result."), call. = FALSE)
  e <- estimate; f <- e$fit
  ans <- list(Omega = NULL, Omega_fo = NULL, target_loading = NULL,
              point_reference = e, n_source = e$n_source, eta = f$eta,
              route = e$design$route,
              V_Delta_provenance = e$design$V_Delta_provenance,
              covariance_scale = "sqrt_n_source", success = FALSE,
              inference_status = "point_unavailable", fo_inference_status = "point_unavailable",
              fo_convention = if (method == "Chen")
                "Unrestricted arm ratios; lambda1,lambda2,gamma fixed, including intercepts" else
                "Unrestricted arm ratios; transport beta and propensity alpha fixed, including intercepts",
              diagnostics = list())
  if (!all(e$point_status == "ok")) return(ans)
  if (!isTRUE(f$margin_represented)) {
    ans$inference_status <- ans$fo_inference_status <- "design_margin_not_represented"
    return(ans)
  }
  system <- .maic_competitor_equations(e)
  ans$score_rows <- system$score; ans$jacobian <- system$jacobian
  ans$target_derivative <- system$target_derivative; ans$parameters <- system$parameters
  ans$selector <- system$selector
  colnames(system$fo_rows) <- c("nu1", "nu2")
  ans$phi_fo <- system$fo_rows
  fo <- .maic_competitor_score_cov(system$fo_rows, e$A, e$design)
  ans$fo_inference_status <- fo$status
  if (fo$success) {
    ans$Omega_fo <- fo$covariance; ans$chi_fo <- fo$chi; ans$Lambda_fo <- fo$loading
  }
  mapping <- tryCatch(-t(solve(t(system$jacobian), t(system$selector))),
                      error = function(e) NULL)
  if (is.null(mapping) || any(!is.finite(mapping))) {
    ans$inference_status <- "singular_joint_jacobian"; return(ans)
  }
  ans$parameter_map <- mapping
  ans$target_loading <- mapping %*% system$target_derivative
  ans$phi <- system$score %*% t(mapping)
  ans$diagnostics$joint_score_mean <- colMeans(system$score)
  ans$diagnostics$jacobian_condition <- kappa(system$jacobian, exact = TRUE)
  joint <- .maic_competitor_score_cov(system$score, e$A, e$design)
  ans$diagnostics$cell_counts <- joint$cell_counts
  ans$inference_status <- joint$status
  if (!joint$success) return(ans)
  ans$score_chi <- joint$chi; ans$score_loading <- joint$loading
  ans$score_cell_means <- joint$cell_means; ans$score_covariance <- joint$covariance
  ans$chi <- joint$chi %*% t(mapping); ans$Lambda <- mapping %*% joint$loading
  Omega <- mapping %*% joint$covariance %*% t(mapping)
  Omega <- (Omega + t(Omega)) / 2
  if (any(!is.finite(Omega))) { ans$inference_status <- "nonfinite_covariance"; return(ans) }
  checked <- tryCatch(.maic_psd(Omega, c("nu1", "nu2"), "Omega"), error = function(e) e)
  if (inherits(checked, "error")) {
    ans$inference_status <- "invalid_computed_covariance"
    ans$diagnostics$covariance_error <- conditionMessage(checked); return(ans)
  }
  ans$Omega <- Omega; ans$inference_status <- "ok"; ans$success <- TRUE
  ans$diagnostics$design_contribution <- ans$Lambda %*% e$design$V_Delta %*% t(ans$Lambda)
  ans
}

chen_source_inference <- function(estimate) {
  .maic_competitor_source_inference(estimate, "Chen")
}

remiro_azocar_source_inference <- function(estimate) {
  .maic_competitor_source_inference(estimate, "Remiro_Azocar")
}

# Covariance of a specified observable transport row and its own assignment
# residual. Shared algebra only: H and HT must first construct different rows.
.maic_transport_rows_cov <- function(phi, residual, estimate) {
  e <- estimate
  design <- e$design
  ans <- list(Omega = NULL, chi = NULL, lambda = NULL, Lambda = NULL,
              inference_status = "ok", diagnostics = list())
  fail <- function(status) {
    ans$inference_status <- status
    ans
  }
  if (any(!is.finite(phi)) || any(!is.finite(residual)))
    return(fail("nonfinite_influence_rows"))
  if (is.null(design$G)) return(fail("missing_strata"))
  if (any(tabulate(match(e$A, c("1", "2")), nbins = 2L) == 0L))
    return(fail("empty_arm_information"))
  n <- e$n_source
  if (identical(design$route, "universal")) {
    Omega <- crossprod(phi) / n
  } else if (identical(design$route, "car")) {
    if (is.null(design$V_Delta)) return(fail("missing_V_Delta"))
    strata <- design$strata
    lambda <- matrix(NA_real_, 2L, length(strata),
                     dimnames = list(c("nu1", "nu2"), strata))
    counts <- matrix(0L, 2L, length(strata), dimnames = dimnames(lambda))
    for (g in strata) for (j in 1:2) {
      ix <- design$G == g & e$A == as.character(j)
      counts[j, g] <- sum(ix)
      if (any(ix)) lambda[j, g] <- mean(residual[ix, j])
    }
    ans$lambda <- lambda
    ans$diagnostics$cell_counts <- counts
    if (any(counts == 0L)) return(fail("empty_arm_stratum"))
    Lambda <- lambda / design$pi_g
    Lambda[2L, ] <- -Lambda[2L, ]
    iw <- cbind(e$A == "1", e$A == "2") / design$pi
    chi <- phi - (iw - 1) * t(lambda[, match(design$G, strata), drop = FALSE])
    centered <- sweep(chi, 2L, colMeans(chi), "-")
    contribution <- Lambda %*% design$V_Delta %*% t(Lambda)
    Omega <- crossprod(centered) / n + contribution
    ans$chi <- chi
    ans$Lambda <- Lambda
    ans$diagnostics$design_contribution <- contribution
    ans$diagnostics$chi_mean <- colMeans(chi)
  } else stop("Invalid inference route.", call. = FALSE)
  if (any(!is.finite(Omega))) return(fail("nonfinite_covariance"))
  checked <- tryCatch(.maic_psd(Omega, c("nu1", "nu2"), "Omega"), error = function(e) e)
  if (inherits(checked, "error")) {
    ans$diagnostics$covariance_error <- conditionMessage(checked)
    return(fail("invalid_computed_covariance"))
  }
  ans$Omega <- Omega
  ans$diagnostics$Omega <- checked
  ans
}

.maic_check_normalization <- function(estimate, kind) {
  if (!is.list(estimate) || is.null(estimate$point_status) || is.null(estimate$fit))
    stop("estimate must be a transport point result.", call. = FALSE)
  actual <- if (is.null(estimate$normalization)) "hajek" else estimate$normalization
  if (!identical(actual, kind))
    stop(paste("Use the source inference entry for normalization", actual), call. = FALSE)
}

# Feasible influence rows and covariance under covariate-adaptive randomization.
# Universal H requires E[r{Y(x)-a_x-b_x}|G]=0 plus the fitting, empirical-row
# and CLT conditions. CAR instead requires the conditional imbalance law.
# FO freezes beta but preserves BOTH ratio derivatives:
# phi_H^(0) = r*(a+b-nu) + (I/pi)*r*(Y-a-b).
# Full H differs from FO by nu*(r-1)-B(rH-eta_bar).
maic_source_inference <- function(estimate, common = NULL) {
  .maic_check_normalization(estimate, "hajek")
  e <- estimate; design <- e$design
  ans <- list(Omega = NULL, B = NULL, n_source = e$n_source, eta = e$fit$eta,
              point_reference = e, route = design$route,
              inference_status = "point_unavailable", success = FALSE,
              phi = NULL, chi = NULL, lambda = NULL, Lambda = NULL, b = NULL,
              V_Delta_provenance = design$V_Delta_provenance,
              covariance_scale = "sqrt_n_source", diagnostics = list(),
              fo_inference_status = "point_unavailable",
              fo_convention = "beta fixed; residual arm ratio and full-source augmentation ratio retained",
              normalization = "hajek")
  if (!all(e$point_status == "ok")) return(ans)
  if (is.null(common)) common <- maic_inference_common(e$fit, e$Y, e$A, design)
  if (!identical(common$fit, e$fit) || !identical(common$Y, e$Y) ||
      !identical(common$A, e$A) || !identical(common$pi, design$pi))
    stop("common inference quantities are stale or misaligned.", call. = FALSE)
  ans$B <- common$B
  if (!is.null(ans$B)) ans$target_loading <- ans$B[, names(e$fit$eta), drop = FALSE]
  r <- e$fit$r; a <- e$augmentation; nu <- e$estimate
  b <- nu - colMeans(a * r)
  iw <- cbind(e$A == "1", e$A == "2") / design$pi
  residual <- (matrix(e$Y, e$n_source, 2L) - sweep(a, 2L, b, "+")) * r
  phi_fo <- sweep(a, 2L, b - nu, "+") * r + iw * residual
  dimnames(phi_fo) <- list(e$row_id, c("nu1", "nu2"))
  fo <- .maic_transport_rows_cov(phi_fo, residual, e)
  ans$phi_fo <- phi_fo; ans$Omega_fo <- fo$Omega; ans$chi_fo <- fo$chi
  ans$fo_inference_status <- fo$inference_status
  if (!isTRUE(common$success)) {
    ans$inference_status <- common$inference_status
    ans$diagnostics$fo <- fo$diagnostics
    return(ans)
  }
  calibration_rows <- sweep(e$fit$H * r, 2L, c(1, e$fit$eta), "-")
  phi <- sweep(sweep(a, 2L, b, "+") * r, 2L, nu, "-") -
    calibration_rows %*% t(common$B) + iw * residual
  dimnames(phi) <- list(e$row_id, c("nu1", "nu2"))
  full <- .maic_transport_rows_cov(phi, residual, e)
  ans$b <- setNames(b, c("nu1", "nu2")); ans$phi <- phi
  # Keep the public NULL components and field order, including failed inference.
  components <- c("Omega", "chi", "lambda", "Lambda")
  ans[components] <- full[components]
  ans$diagnostics <- c(list(phi_mean = colMeans(phi),
                           J_condition = kappa(common$J, exact = TRUE)),
    full$diagnostics[intersect(c("cell_counts", "chi_mean", "design_contribution"),
                               names(full$diagnostics))])
  if (!is.null(full$chi)) ans$diagnostics$strata <- design$strata
  ans$diagnostics <- c(ans$diagnostics,
    full$diagnostics[intersect(c("covariance_error", "Omega"), names(full$diagnostics))])
  ans$diagnostics$fo <- fo$diagnostics
  ans$inference_status <- full$inference_status
  ans$success <- identical(full$inference_status, "ok")
  ans
}

# Weighted moments below distinguish a probability measure from the density
# ratio. In source benchmarks mass integrates Q1 and r is NEVER absorbed into
# mass; in target transport only, normalized mass*r integrates the fitted Q0.
.maic_cov_mass <- function(x, mass) {
  centered <- sweep(x, 2L, colSums(x * mass), "-")
  crossprod(centered, centered * mass)
}

.maic_moment_input <- function(h, r, mass = NULL) {
  if (!is.matrix(h) || !is.numeric(h) || !nrow(h) || any(!is.finite(h)) ||
      is.null(colnames(h)) || anyDuplicated(colnames(h)) ||
      any(!nzchar(colnames(h))) || any(colnames(h) %in% c("mu0", "mu1_dagger", "mu2", "(Intercept)")))
    stop("h must be a finite, named covariate matrix.", call. = FALSE)
  ids <- .maic_ids(rownames(h), nrow(h))
  .maic_vector(r, ids, "r")
  if (any(r <= 0)) stop("r must contain positive transport weights.", call. = FALSE)
  if (is.null(mass)) mass <- setNames(rep(1 / nrow(h), nrow(h)), ids)
  .maic_vector(mass, ids, "mass")
  if (any(mass < 0) || abs(sum(mass) - 1) > 1e-10)
    stop("mass must be nonnegative Q1 probabilities summing to one.", call. = FALSE)
  list(ids = ids, mass = mass)
}

.maic_cov_correlation <- function(Sigma) {
  d <- sqrt(diag(Sigma))
  ans <- Sigma / outer(d, d)
  ans[!is.finite(ans)] <- NA_real_
  ans
}

# Transport raw source moments, then apply the actual independent Bernoulli
# target release law. The observed branch cannot identify cross-potential
# residual covariance. Such raw entries stay NA even when two marginal laws
# are assumed equivalent. The mu0/mu2 release covariance is nevertheless zero:
# I(A0=0) I(A0=2)=0 for the two centered Hajek influence rows.
#
# Domain: r is a correct density ratio, h is a covariate-mean release, and the
# relevant centered outcome moments transport to the target. A treatment_map
# substitution asserts the required centered-moment equivalence, not equality
# of treatment means. Full-data input additionally requires joint-moment transport.
# These population assumptions cannot be certified from the supplied sample.
# target_pi is the population release margin, not the realized source margin.
# Supplying potential_outcomes selects full data and excludes Y/A/source_pi.
# The source full-data branch is explicitly oracle-only. No target outcomes,
# target covariance reference or scientific DGP constants enter this function.
transport_target_covariance <- function(r, h, Y = NULL, A = NULL,
                                        source_pi = NULL,
                                        target_pi = c("0" = .5, "2" = .5),
                                        treatment_map = NULL,
                                        potential_outcomes = NULL,
                                        provenance = NULL,
                                        target_law = "bernoulli_independent") {
  checked <- .maic_moment_input(h, r)
  ids <- checked$ids; n <- nrow(h); hn <- colnames(h)
  yn <- c("mu0", "mu1_dagger", "mu2")
  if (!identical(target_law, "bernoulli_independent"))
    stop("Only the independent Bernoulli 0/2 target release law is supported.", call. = FALSE)
  if (!is.numeric(target_pi) || !identical(names(target_pi), c("0", "2")) ||
      any(!is.finite(target_pi)) || any(target_pi <= 0 | target_pi >= 1) ||
      abs(sum(target_pi) - 1) > 1e-12)
    stop("target_pi must name positive population margins in 0,2 order.", call. = FALSE)
  if (!is.character(treatment_map) || !identical(names(treatment_map), yn) ||
      anyNA(treatment_map) || any(!nzchar(treatment_map)))
    stop("Supply treatment_map in mu0,mu1_dagger,mu2 order explicitly.", call. = FALSE)
  oracle_only <- !is.null(potential_outcomes)
  if (!is.character(provenance) || length(provenance) != 1L || is.na(provenance) || !nzchar(provenance))
    stop("Supply nonempty transport provenance.", call. = FALSE)
  nm <- c(hn, yn); q <- length(hn)
  raw <- matrix(NA_real_, length(nm), length(nm), dimnames = list(nm, nm))
  weight_total <- sum(r)
  if (!is.finite(weight_total)) stop("Transport weight total overflowed.", call. = FALSE)
  pw <- r / weight_total
  hbar <- colSums(h * pw)
  raw[hn, hn] <- .maic_cov_mass(h, pw)
  proxy_mean <- setNames(rep(NA_real_, 3L), yn)
  totals <- setNames(rep(NA_real_, 3L), yn)
  counts <- setNames(rep(NA_integer_, 3L), yn)
  status <- "ok"
  if (oracle_only) {
    if (anyDuplicated(treatment_map))
      stop("Oracle joint moments require a one-to-one treatment map.", call. = FALSE)
    if (!is.null(Y) || !is.null(A) || !is.null(source_pi))
      stop("The oracle branch accepts potential_outcomes, not an observed-data mixture.", call. = FALSE)
    if (!is.matrix(potential_outcomes) || !is.numeric(potential_outcomes) ||
        !identical(rownames(potential_outcomes), ids) || any(!is.finite(potential_outcomes)) ||
        !all(treatment_map %in% colnames(potential_outcomes)))
      stop("oracle potential_outcomes must align with h and the treatment_map.", call. = FALSE)
    yp <- potential_outcomes[, treatment_map, drop = FALSE]
    colnames(yp) <- yn
    raw <- .maic_cov_mass(cbind(h, yp), pw)
    proxy_mean <- colSums(yp * pw)
    totals[] <- sum(r) / n; counts[] <- n
  } else {
    .maic_vector(Y, ids, "Y")
    .maic_vector(A, ids, "A", numeric = FALSE)
    if (!is.matrix(source_pi) || !is.numeric(source_pi) ||
        !identical(rownames(source_pi), ids) || any(!is.finite(source_pi)) ||
        is.null(colnames(source_pi)) || anyDuplicated(colnames(source_pi)) ||
        any(source_pi <= 0 | source_pi >= 1) || any(abs(rowSums(source_pi) - 1) > 1e-12) ||
        !all(as.character(A) %in% colnames(source_pi)) ||
        !all(treatment_map %in% colnames(source_pi)))
      stop("source_pi must supply aligned exact observed-arm margins.", call. = FALSE)
    for (z in yn) {
      arm <- treatment_map[[z]]
      w <- r * (as.character(A) == arm) / source_pi[, arm]
      if (any(!is.finite(w)) || !is.finite(sum(w)))
        stop("Inverse-probability transport weights overflowed.", call. = FALSE)
      totals[z] <- sum(w) / n; counts[z] <- sum(as.character(A) == arm)
      if (!any(w > 0)) { status <- "empty_source_arm"; next }
      w <- w / sum(w)
      proxy_mean[z] <- sum(w * Y)
      dy <- Y - proxy_mean[z]
      raw[z, z] <- sum(w * dy^2)
      raw[hn, z] <- colSums(sweep(h, 2L, hbar, "-") * (w * dy))
      raw[z, hn] <- raw[hn, z]
    }
  }
  Sigma <- raw
  Sigma["mu0", "mu0"] <- raw["mu0", "mu0"] / target_pi[["0"]]
  Sigma["mu2", "mu2"] <- raw["mu2", "mu2"] / target_pi[["2"]]
  # Cov(h, I_x/p_x*(Yx-mux))=Cov(h,Yx); the full-sample
  # dagger row retains raw variance and raw covariance with each observed arm.
  Sigma["mu0", "mu2"] <- Sigma["mu2", "mu0"] <- 0
  observed_names <- c(hn, "mu0", "mu2")
  observed <- Sigma[observed_names, observed_names, drop = FALSE]
  covariance_check <- NULL
  if (!anyNA(observed)) {
    covariance_check <- tryCatch(.maic_psd(observed, observed_names, "transported observed covariance"),
                                 error = function(e) list(error = conditionMessage(e)))
    if (!is.null(covariance_check$error)) status <- "invalid_transported_covariance"
  }
  list(Sigma0_plus = Sigma, observed_covariance = observed, raw_covariance = raw,
       correlation = .maic_cov_correlation(Sigma),
       raw_correlation = .maic_cov_correlation(raw),
       marginal_variance = diag(Sigma), order = nm,
       covariance_scale = "sqrt_n_target", origin = "transported",
       covariance_kind = "estimated", covariance_validity = "consistent",
       oracle_only = oracle_only,
       provenance = provenance, target_law = target_law, target_pi = target_pi,
       treatment_map = treatment_map,
       estimation_method = if (oracle_only) "normalized r-weighted source full-data central moments; Bernoulli release map" else
         "normalized r covariate moments and normalized r*I/source_pi arm central moments; Bernoulli release map",
       status = status, success = identical(status, "ok"),
       diagnostics = list(weight_mean = mean(r), arm_weight_mean = totals,
                          arm_counts = counts, proxy_centering_means = proxy_mean,
                          covariate_center = hbar, covariance_check = covariance_check,
                          unavailable = which(is.na(Sigma), arr.ind = TRUE),
                          zero_02_reason = "Mutually exclusive centered Hajek target influence rows; not independence of potential outcomes"))
}

# Full-data source benchmark. These are Q1
# moments of S and e and retain r^2, including the cross-potential outcome
# entries before their possible cancellation. No target transport is involved.
# mass supports deterministic population quadrature; empirical use leaves it
# NULL. B can retain the raw-IPW observed derivative from the point's design.
maic_source_benchmark <- function(h, r, potential_outcomes, augmentation,
                                  nu, eta, pi, G, V_Delta = NULL,
                                  route = "car", B = NULL, mass = NULL,
                                  provenance = NULL,
                                  keep_rows = FALSE) {
  checked <- .maic_moment_input(h, r, mass)
  ids <- checked$ids; mass <- checked$mass; n <- nrow(h)
  if (!is.character(provenance) || length(provenance) != 1L || is.na(provenance) || !nzchar(provenance))
    stop("Supply the full-data source provenance.", call. = FALSE)
  if (!is.matrix(potential_outcomes) || !is.numeric(potential_outcomes) ||
      !identical(rownames(potential_outcomes), ids) || any(!is.finite(potential_outcomes)) ||
      !all(c("1", "2") %in% colnames(potential_outcomes)))
    stop("potential_outcomes must align with h and include columns 1,2.", call. = FALSE)
  yp <- potential_outcomes[, c("1", "2"), drop = FALSE]
  .maic_matrix(augmentation, ids, c("1", "2"), "augmentation")
  .maic_matrix(pi, ids, c("1", "2"), "pi")
  if (any(pi <= 0 | pi >= 1) || any(abs(rowSums(pi) - 1) > 1e-12))
    stop("pi must contain exact positive margins summing to one.", call. = FALSE)
  .maic_vector(G, ids, "G", numeric = FALSE)
  G <- as.character(G)
  if (!is.numeric(nu) || length(nu) != 2L || any(!is.finite(nu)))
    stop("nu must contain two finite centering means.", call. = FALSE)
  if (!is.numeric(eta) || !identical(names(eta), colnames(h)) || any(!is.finite(eta)))
    stop("eta must match the h column order.", call. = FALSE)
  if (!route %in% c("car", "universal") || length(route) != 1L)
    stop("Select car or universal explicitly.", call. = FALSE)
  H <- cbind("(Intercept)" = 1, h)
  mn <- c("nu1", "nu2")
  J <- crossprod(H, H * (mass * r))
  M <- crossprod(yp, H * (mass * r))
  dimnames(M) <- list(mn, colnames(H))
  provided_B <- !is.null(B)
  if (is.null(B)) B <- tryCatch(t(solve(J, t(M))), error = function(e) NULL)
  if (is.null(B) || !is.matrix(B) || !identical(dim(B), c(2L, ncol(H))) ||
      any(!is.finite(B)) || !identical(colnames(B), colnames(H)))
    stop("A finite nonsingular calibration derivative B is required.", call. = FALSE)
  rownames(B) <- mn
  b <- as.numeric(nu) - colSums(augmentation * (mass * r))
  e <- sweep(yp - augmentation, 2L, b, "-") * r
  cal <- sweep(H * r, 2L, c(1, eta), "-")
  S <- sweep(yp * r, 2L, nu, "-") - cal %*% t(B)
  S0 <- sweep(yp, 2L, nu, "-") * r
  colnames(S) <- colnames(S0) <- colnames(e) <- mn
  Omega_S <- .maic_cov_mass(S, mass)
  Omega_S_fo <- .maic_cov_mass(S0, mass)
  strata <- if (is.null(V_Delta)) sort(unique(G)) else colnames(V_Delta)
  if (is.null(strata) || !all(G %in% strata))
    stop("V_Delta must name and order all G strata.", call. = FALSE)
  lambda <- matrix(NA_real_, 2L, length(strata), dimnames = list(mn, strata))
  pi_g <- lambda; pg <- setNames(numeric(length(strata)), strata)
  joint_e <- array(NA_real_, c(2L, 2L, length(strata)), dimnames = list(mn, mn, strata))
  Gamma <- matrix(0, 2L, 2L, dimnames = list(mn, mn))
  Gamma_U <- Gamma
  for (g in strata) {
    ix <- G == g; pg[g] <- sum(mass[ix])
    if (pg[g] <= 0) stop("Full-data moments unavailable for an empty stratum.", call. = FALSE)
    pi_g[, g] <- pi[which(ix)[1L], ]
    if (max(abs(sweep(pi[ix, , drop = FALSE], 2L, pi_g[, g], "-"))) > 1e-12)
      stop("pi must be constant within each supplied stratum.", call. = FALSE)
    pm <- mass[ix] / pg[g]
    eg <- e[ix, , drop = FALSE]
    lambda[, g] <- colSums(eg * pm)
    joint_e[, , g] <- .maic_cov_mass(eg, pm)
    factor <- diag(1 / pi_g[, g], 2L) - 1
    Gamma <- Gamma + pg[g] * factor * joint_e[, , g]
    Gamma_U <- Gamma_U + pg[g] * factor * crossprod(eg, eg * pm)
  }
  Lambda <- lambda / pi_g; Lambda[2L, ] <- -Lambda[2L, ]
  contribution <- matrix(0, 2L, 2L, dimnames = list(mn, mn))
  if (route == "car") {
    if (is.null(V_Delta)) stop("The car benchmark requires explicit V_Delta.", call. = FALSE)
    .maic_psd(V_Delta, strata, "V_Delta")
    contribution <- Lambda %*% V_Delta %*% t(Lambda)
    assignment <- Gamma + contribution
  } else assignment <- Gamma_U
  Omega <- Omega_S + assignment
  Omega_fo <- Omega_S_fo + assignment
  .maic_psd(Omega, mn, "benchmark Omega")
  .maic_psd(Omega_fo, mn, "benchmark Omega_fo")
  ans <- list(Omega = Omega, Omega_fo = Omega_fo, Omega_S = Omega_S,
              Omega_S_fo = Omega_S_fo, Gamma_centered = Gamma,
              Gamma_universal = Gamma_U, Gamma_assignment = assignment,
              lambda = lambda, Lambda = Lambda, design_contribution = contribution,
              residual_covariance_by_stratum = joint_e,
              B = B, target_loading = B[, names(eta), drop = FALSE], J = J, M = M,
              derivative_origin = if (provided_B) "B supplied by caller; M/J retained separately as full-data moments" else
                "B calculated from full-data source M/J",
              b = setNames(b, mn), eta = eta, n_source = n, route = route,
              covariance_scale = "sqrt_n_source", source_measure = "Q1",
              oracle_only = TRUE, provenance = provenance,
              inference_status = "ok", fo_inference_status = "ok", success = TRUE,
              fo_convention = "Hajek sampling r*(Ypot-nu); beta frozen; same centered assignment residual",
              diagnostics = list(stratum_probability = pg, pi_g = pi_g,
                                 weight_mass = sum(mass * r), sampling_mean = colSums(S * mass),
                                 sampling_fo_mean = colSums(S0 * mass),
                                 joint_residual_raw = crossprod(e, e * mass)))
  if (isTRUE(keep_rows)) { ans$sampling_rows <- S; ans$sampling_rows_fo <- S0; ans$assignment_residual <- e }
  ans
}
