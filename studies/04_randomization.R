# Study 4. Randomization designs and the limiting variance of the contrast.
# Quadrature supplies the population reference once per configuration.
# Each call then uses one pair of trials for all six designs and three methods.
make_replica <- function(config) {
  n <- config$n
  seed <- config$seed
  if (!is.numeric(n) || length(n) != 1L || !n %in% randomization_parameters()$n_grid ||
      !identical(seed, 20260906L))
    stop("Invalid sample size or seed for Study 4.", call. = FALSE)
  population <- randomization_population()
  function(id) {
    if (!is.numeric(id) || length(id) != 1L || !is.finite(id) ||
        id != floor(id) || id < 1L || id > 5000L)
      stop("A single replication ID from 1 through 5000 is required.", call. = FALSE)
    x <- randomization_replication(as.integer(n), as.integer(id), population, seed)
    if (!validate_replica(x, config, id)) stop("Incomplete randomization record for ID ", id)
    x
  }
}

# Model coefficients are shared by score construction and quadrature.
# phi combines three standardized scores through square roots of their shares.
# m0/m2 have slope -outcome_psi and m1 +outcome_psi; outcome_phi is common.
# Sigma, rho and the six structural normalizers are fixed by the protocol;
# quadrature checks them before using independent coordinates. Both generation
# and quadrature use the explicit phi shares, outcome slopes, d, mu and errors.
randomization_model_parameters <- function() {
  list(xi_plus_variance = 5 / 2, xi_delta_variance = 3 / 2,
       Z_L3 = .60, Z_L4 = .40, Z_variance = .664, L5_Z_covariance = .174,
       phi_xi_share = .20, phi_Z_share = .40, phi_L5_share = .40,
       outcome_phi = .90, outcome_psi = .40)
}

# DGP distributions, target shift and outcome levels.
randomization_parameters <- function() {
  model <- randomization_model_parameters()
  Sigma <- diag(5)
  Sigma[1, 2] <- Sigma[2, 1] <- .25
  Sigma[3, 4] <- Sigma[4, 3] <- .30
  Sigma[3, 5] <- Sigma[5, 3] <- .09
  Sigma[4, 5] <- Sigma[5, 4] <- .30
  dimnames(Sigma) <- list(paste0("L", 1:5), paste0("L", 1:5))
  list(d = .40, Sigma = Sigma, error_covariance = .5 * diag(3) + .5,
       mu = c(`0` = .20 * sqrt(1.97), `1` = .50 * sqrt(1.97), `2` = 0),
       rho = model$L5_Z_covariance / sqrt(model$Z_variance),
       n_grid = c(100L, 200L, 400L, 800L, 1600L),
       designs = c("A1", "A2", "A3", "A4", "B1", "B2"))
}

# Exact arm-1 margins in G=0/G=1 order and the LIMITING covariance of
# Delta=(M-pi*Ng)/sqrt(n_source). The FINITE covariance depends on realized
# stratum counts and is constructed separately in the DGP.
# A4 has a common symmetric sign. Its limiting imbalance is the two-point
# distribution on (-1, 1) and (1, -1), with the covariance V below.
randomization_design_parameters <- function() {
  list(
    A1 = list(prob = c(.5, .5), V = diag(1 / 8, 2L)),
    A2 = list(prob = c(.5, .5), V = matrix(0, 2L, 2L)),
    A3 = list(prob = c(.5, .5), V = matrix(c(1, -1, -1, 1), 2L) / 8),
    A4 = list(prob = c(.5, .5), V = outer(c(-1, 1), c(-1, 1))),
    B1 = list(prob = c(.25, .75), V = diag(3 / 32, 2L)),
    B2 = list(prob = c(.25, .75), V = matrix(0, 2L, 2L))
  )
}

# Superpopulation truth from independent Gaussian quadrature, split at Z=0.
randomization_population <- function(rel.tol = 1e-10) {
  p <- randomization_parameters(); model <- randomization_model_parameters()
  design_parameters <- randomization_design_parameters()
  structural <- c("xi_plus_variance", "xi_delta_variance", "Z_L3", "Z_L4",
                  "Z_variance", "L5_Z_covariance")
  # These are preconditions of this quadrature derivation, not another set of
  # editable model defaults. Changing a structural coefficient must fail here.
  fixed_model <- list(xi_plus_variance=5/2,xi_delta_variance=3/2,
    Z_L3=.60,Z_L4=.40,Z_variance=.664,L5_Z_covariance=.174)
  fixed_Sigma <- diag(5)
  fixed_Sigma[cbind(c(1,2,3,4,3,5,4,5),c(2,1,4,3,5,3,5,4))] <-
    c(.25,.25,.30,.30,.09,.09,.30,.30)
  dimnames(fixed_Sigma) <- list(paste0("L",1:5),paste0("L",1:5))
  if (!identical(model[structural], fixed_model[structural]) ||
      !identical(p$Sigma, fixed_Sigma) ||
      !identical(p$rho, .174/sqrt(.664)))
    stop("Study 4 quadrature requires the protocol's Sigma, rho and structural normalizers.",
         call. = FALSE)
  if (!is.numeric(rel.tol) || length(rel.tol) != 1L || !is.finite(rel.tol) ||
      rel.tol <= 0 || rel.tol >= .01) stop("Invalid quadrature tolerance.", call. = FALSE)
  errors <- numeric()
  quad <- function(fun, lower = -Inf, upper = Inf) {
    out <- integrate(fun, lower, upper, rel.tol = rel.tol,
      abs.tol = rel.tol / 10, subdivisions = 1000L, stop.on.error = TRUE)
    errors <<- c(errors, out$abs.error)
    out$value
  }
  cshift <- 2 * p$d / sqrt(model$xi_delta_variance)
  zm <- lapply(0:1, function(g) vapply(0:2, function(j)
    quad(function(z) z^j * dnorm(z), if (g == 0) -Inf else 0,
      if (g == 0) 0 else Inf), numeric(1L)))
  normal_m <- vapply(0:2, function(j) quad(function(x) x^j * dnorm(x)), numeric(1L))
  # q=(1,xi_plus,w=(L1-L2)/sqrt(1.5),Z,L5_perp,eps0,eps1,eps2).
  # The four covariate coordinates are independent Gaussian variables.
  # Errors retain covariance .5; only their known moments are integrated.
  labels <- c("1", "u", "w", "Z", "t", "eps0", "eps1", "eps2")
  qmoment <- function(population, power, g) {
    center <- if (population == "target") cshift else 0
    wm <- vapply(0:2, function(j) quad(function(w) w^j *
      exp(power * (-4 * p$d^2 / 3 + (4 * p$d / 3) * sqrt(model$xi_delta_variance) * w) -
        .5 * (w - center)^2) / sqrt(2 * pi)), numeric(1L))
    z <- zm[[g + 1L]]
    mass <- wm[1L] * z[1L]
    means <- c(1, normal_m[2L] / normal_m[1L], wm[2L] / wm[1L],
      z[2L] / z[1L], normal_m[2L] / normal_m[1L], 0, 0, 0)
    cov <- diag(c(0, normal_m[3L] / normal_m[1L] - means[2L]^2,
      wm[3L] / wm[1L] - means[3L]^2, z[3L] / z[1L] - means[4L]^2,
      normal_m[3L] / normal_m[1L] - means[5L]^2, 1, 1, 1))
    cov[6:8, 6:8] <- p$error_covariance
    second <- mass * (cov + outer(means, means))
    dimnames(second) <- list(labels, labels)
    list(mass = mass, first = setNames(mass * means, labels), second = second)
  }
  moments <- list(source = lapply(0:2, function(k) lapply(0:1, function(g) qmoment("source", k, g))),
    target = list(lapply(0:1, function(g) qmoment("target", 0, g))))
  hcoef <- rbind(L1 = c(0, sqrt(model$xi_plus_variance) / 2,
                       sqrt(model$xi_delta_variance) / 2, rep(0, 5)),
    L2 = c(0, sqrt(model$xi_plus_variance) / 2,
           -sqrt(model$xi_delta_variance) / 2, rep(0, 5)))
  Hcoef <- rbind(`(Intercept)` = c(1, rep(0, 7)), hcoef)
  Ycoef <- rbind(
    `0` = c(p$mu["0"] + model$outcome_psi * cshift,
            model$outcome_phi * sqrt(model$phi_xi_share), -model$outcome_psi,
            model$outcome_phi * sqrt(model$phi_Z_share),
            model$outcome_phi * sqrt(model$phi_L5_share), 1, 0, 0),
    `1` = c(p$mu["1"] - model$outcome_psi * cshift,
            model$outcome_phi * sqrt(model$phi_xi_share), model$outcome_psi,
            model$outcome_phi * sqrt(model$phi_Z_share),
            model$outcome_phi * sqrt(model$phi_L5_share), 0, 1, 0),
    `2` = c(p$mu["2"] + model$outcome_psi * cshift,
            model$outcome_phi * sqrt(model$phi_xi_share), -model$outcome_psi,
            model$outcome_phi * sqrt(model$phi_Z_share),
            model$outcome_phi * sqrt(model$phi_L5_share), 0, 0, 1))
  colnames(Hcoef) <- colnames(hcoef) <- colnames(Ycoef) <- labels
  E1 <- function(k) Reduce(`+`, lapply(moments$source[[k + 1L]], `[[`, "first"))
  E2 <- function(k) Reduce(`+`, lapply(moments$source[[k + 1L]], `[[`, "second"))
  raw <- function(population) {
    mm <- moments[[population]][[1L]]
    one <- Reduce(`+`, lapply(mm, `[[`, "first"))
    two <- Reduce(`+`, lapply(mm, `[[`, "second"))
    coef <- rbind(hcoef, Ycoef)
    rownames(coef) <- c("L1", "L2", "Y0", "Y1", "Y2")
    avg <- drop(coef %*% one)
    V <- coef %*% two %*% t(coef) - outer(avg, avg)
    list(mean = avg, covariance = V, correlation = cov2cor(V),
      marginal_variance = diag(V), scale = "raw participant covariance", oracle_only = TRUE)
  }
  raw_source <- raw("source")
  raw_target <- raw("target")
  scorecoef <- rbind(xi_plus = c(0, 1, rep(0, 6)),
    psi = c(-cshift, 0, 1, rep(0, 5)),
    Z = c(rep(0, 3), 1, rep(0, 4)), L5_perp = c(rep(0, 4), 1, rep(0, 3)),
    phi = c(0, sqrt(model$phi_xi_share), 0, sqrt(model$phi_Z_share),
            sqrt(model$phi_L5_share), rep(0, 3)))
  score_moments <- lapply(moments, function(pop) {
    one <- Reduce(`+`, lapply(pop[[1L]], `[[`, "first"))
    two <- Reduce(`+`, lapply(pop[[1L]], `[[`, "second"))
    avg <- drop(scorecoef %*% one)
    list(mean = avg, covariance = scorecoef %*% two %*% t(scorecoef) - outer(avg, avg))
  })
  eta <- setNames(raw_target$mean[1:2], c("L1", "L2"))
  nu <- setNames(raw_target$mean[c("Y1", "Y2")], c("1", "2"))
  Y12 <- Ycoef[c("1", "2"), , drop = FALSE]
  J <- Hcoef %*% E2(1) %*% t(Hcoef)
  M <- Y12 %*% E2(1) %*% t(Hcoef)
  B <- M %*% solve(J)
  S <- Y12 - B %*% Hcoef
  Smean <- drop(S %*% E1(1))
  OmegaS <- S %*% E2(2) %*% t(S) - outer(Smean, Smean)
  Sfo <- Y12
  Sfo[, 1L] <- Sfo[, 1L] - nu
  Sfomean <- drop(Sfo %*% E1(1))
  OmegaSfo <- Sfo %*% E2(2) %*% t(Sfo) - outer(Sfomean, Sfomean)
  Splus <- raw_target$covariance
  Splus["Y0", "Y0"] <- Splus["Y0", "Y0"] / .5
  Splus["Y2", "Y2"] <- Splus["Y2", "Y2"] / .5
  # The two observed target-arm indicators are mutually exclusive.
  Splus["Y0", "Y2"] <- Splus["Y2", "Y0"] <- 0
  dimnames(Splus) <- list(c("L1", "L2", "mu0", "mu1_dagger", "mu2"),
    c("L1", "L2", "mu0", "mu1_dagger", "mu2"))
  source <- setNames(vector("list", 6L), p$designs)
  for (id in p$designs) {
    pi <- design_parameters[[id]]$prob
    V <- design_parameters[[id]]$V
    dimnames(V) <- list(c("0", "1"), c("0", "1"))
    source[[id]] <- list()
    for (method in c("maic", "oracle")) {
      ecoef <- if (method == "maic") Sfo else {
        e <- matrix(0, 2L, 8L, dimnames = list(c("1", "2"), labels))
        e[1L, 7L] <- e[2L, 8L] <- 1
        e
      }
      Lambda <- matrix(0, 2L, 2L, dimnames = list(c("1", "2"), c("0", "1")))
      residual_mean <- Lambda
      Gamma_centered <- Gamma_universal <- matrix(0, 2L, 2L,
        dimnames = list(c("1", "2"), c("1", "2")))
      residual_second <- residual_covariance <- setNames(vector("list", 2L), c("0", "1"))
      for (g in 0:1) {
        pg <- moments$source[[1L]][[g + 1L]]$mass
        lambda <- drop(ecoef %*% moments$source[[2L]][[g + 1L]]$first) / pg
        second <- ecoef %*% moments$source[[3L]][[g + 1L]]$second %*% t(ecoef) / pg
        cov <- second - outer(lambda, lambda)
        factor <- diag(1 / c(pi[g + 1L], 1 - pi[g + 1L])) - 1
        Gamma_centered <- Gamma_centered + pg * factor * cov
        Gamma_universal <- Gamma_universal + pg * factor * second
        residual_mean[, g + 1L] <- lambda
        Lambda[, g + 1L] <- c(lambda[1L] / pi[g + 1L], -lambda[2L] / (1 - pi[g + 1L]))
        residual_second[[g + 1L]] <- second
        residual_covariance[[g + 1L]] <- cov
      }
      imbalance <- Lambda %*% V %*% t(Lambda)
      Gamma <- if (method == "oracle") Gamma_universal else Gamma_centered + imbalance
      source[[id]][[method]] <- list(Omega = OmegaS + Gamma, Omega_fo = OmegaSfo + Gamma,
        Omega_S = OmegaS, Omega_S_fo = OmegaSfo, Gamma_centered = Gamma_centered,
        Gamma_universal = Gamma_universal, imbalance_component = imbalance,
        Lambda = Lambda, residual_mean = residual_mean,
        residual_second = residual_second, residual_covariance = residual_covariance,
        V_Delta = V, B = B, J = J, M = M, target_loading = B[, c("L1", "L2"), drop = FALSE],
        route = if (method == "oracle") "universal" else "car",
        normal_limit = method == "oracle" || id != "A4", scale = "sqrt_n_source",
        oracle_only = TRUE, provenance = "independent Gaussian quadrature; full potential-outcome joint moments",
        fitted_reference = if (method == "oracle") "OLS limit a*=m, not exact finite-learner covariance" else NULL)
      for (nm in c("Omega", "Omega_fo", "Omega_S", "Omega_S_fo", "Gamma_centered",
                   "Gamma_universal", "imbalance_component"))
        dimnames(source[[id]][[method]][[nm]]) <- list(c("nu1", "nu2"), c("nu1", "nu2"))
      for (nm in c("B", "M", "target_loading", "Lambda", "residual_mean"))
        rownames(source[[id]][[method]][[nm]]) <- c("nu1", "nu2")
    }
  }
  truth <- c(nu[1L], nu[2L], nu[1L] - nu[2L], nu[1L] - raw_target$mean["Y0"],
    raw_target$mean["Y2"] + nu[1L] - nu[2L] - raw_target$mean["Y0"])
  names(truth) <- c("nu1", "nu2", "delta12", "theta_U", "theta_A")
  out <- list(truth = truth, eta = eta, nu = nu, mu0 = unname(raw_target$mean["Y0"]),
    mu2 = unname(raw_target$mean["Y2"]), parameters = p,
    Sigma0_plus = Splus, correlation0_plus = cov2cor(Splus), marginal_variance0_plus = diag(Splus),
    Sigma0 = Splus[c("L1", "L2", "mu0", "mu2"), c("L1", "L2", "mu0", "mu2")],
    raw_source = raw_source, raw_target = raw_target, score_moments = score_moments, source = source,
    tilt = list(E_r = E1(1)[1L], E_r2 = E1(2)[1L], ESS_fraction = E1(1)[1L]^2 / E1(2)[1L],
      E_rH = drop(Hcoef %*% E1(1)), E_rY = drop(Ycoef %*% E1(1))),
    quadrature = list(method = "adaptive 1D Gaussian polynomial integration; independent score reduction; Z split at zero",
      rel.tol = rel.tol, abs.tol = rel.tol / 10, max_reported_abs_error = max(errors),
      integral_count = length(errors),
      source_G_probability = vapply(moments$source[[1L]], `[[`, numeric(1L), "mass")),
    scale = list(Sigma0_plus = "sqrt_n_target", Omega = "sqrt_n_source",
      total = "Omega/n1 + target quadratic form/n0"))
  out
}

# A fixed set of ten RNG roles gives each design its own substream.
.randomization_rng_states <- function(n, replication_id, seed) {
  sim_rng_states(n, replication_id, seed,
    roles = c("source", "target", "target_assignment", "folds",
              "A1", "A2", "A3", "A4", "B1", "B2"))
}

# Orthogonal scores, stratum G=1(Z>0) and conditional means m0/m1/m2.
# r is the known target/source density ratio, used only in benchmarks.
randomization_scores <- function(L) {
  p <- randomization_parameters(); model <- randomization_model_parameters()
  xi_plus <- (L[, 1] + L[, 2]) / sqrt(model$xi_plus_variance)
  psi <- (L[, 1] - L[, 2] - 2 * p$d) / sqrt(model$xi_delta_variance)
  Z <- (model$Z_L3 * L[, 3] + model$Z_L4 * L[, 4]) / sqrt(model$Z_variance)
  L5_perp <- (L[, 5] - p$rho * Z) / sqrt(1 - p$rho^2)
  phi <- sqrt(model$phi_xi_share) * xi_plus + sqrt(model$phi_Z_share) * Z +
    sqrt(model$phi_L5_share) * L5_perp
  m <- cbind(`0` = p$mu["0"] + model$outcome_phi * phi - model$outcome_psi * psi,
             `1` = p$mu["1"] + model$outcome_phi * phi + model$outcome_psi * psi,
             `2` = p$mu["2"] + model$outcome_phi * phi - model$outcome_psi * psi)
  rownames(m) <- rownames(L)
  list(xi_plus = xi_plus, xi_delta_d = psi, Z = Z, L5_perp = L5_perp,
       phi = phi, psi = psi, G = setNames(as.integer(Z > 0), rownames(L)), m = m,
       r = setNames(exp(-4 * p$d^2 / 3 + (4 * p$d / 3) * (L[, 1] - L[, 2])), rownames(L)))
}

generate_randomization_pair <- function(n, replication_id, seed = 20260906L,
                     design_order = randomization_parameters()$designs) {
  valid_integer <- function(x) is.numeric(x) && length(x) == 1L &&
    is.finite(x) && x == as.integer(x) && x >= 1 && x <= .Machine$integer.max
  if (!valid_integer(n) || !valid_integer(replication_id) || !valid_integer(seed))
    stop("n, replication_id and seed must be positive integer scalars.", call. = FALSE)
  p <- randomization_parameters(); design_parameters <- randomization_design_parameters()
  if (!setequal(design_order, p$designs) || length(design_order) != 6L)
    stop("design_order must be a permutation of the six designs.", call. = FALSE)
  old_kind <- RNGkind()
  old_seed <- if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
    get(".Random.seed", .GlobalEnv) else NULL
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)
  states <- .randomization_rng_states(as.integer(n), as.integer(replication_id), as.integer(seed))
  use_role <- function(role) assign(".Random.seed", states[[role]], envir = .GlobalEnv)
  draw_trial <- function(role, target = FALSE) {
    use_role(role)
    ids <- paste0(if (target) "t" else "s", seq_len(n))
    L <- matrix(rnorm(n * 5L), n, 5L) %*% chol(p$Sigma)
    if (target) L <- sweep(L, 2L, c(p$d, -p$d, 0, 0, 0), "+")
    dimnames(L) <- list(ids, paste0("L", 1:5))
    scores <- randomization_scores(L)
    errors <- matrix(rnorm(n * 3L), n, 3L) %*% chol(p$error_covariance)
    dimnames(errors) <- list(ids, c("0", "1", "2"))
    list(L = L, h = L[, 1:2, drop = FALSE], m = scores$m,
         Y_potential = scores$m + errors, G = scores$G,
         r_true = scores$r, scores = scores, errors = errors)
  }
  # Two independent trials with Gaussian covariates and correlated errors.
  # Each trial's potential outcomes are shared across the six randomizations.
  source <- draw_trial("source")
  target <- draw_trial("target", TRUE)
  # One target assignment to arms 0/2, using the same Bernoulli kernel as A1.
  use_role("target_assignment")
  target$A <- setNames(rand_A1(prob = rep(.5, n), labels = c(0L, 2L))$A, rownames(target$L))
  target$observed_Y <- setNames(target$Y_potential[cbind(seq_len(n),
    match(target$A, c(0L, 1L, 2L)))], rownames(target$L))
  use_role("folds")
  folds <- setNames(sample.int(5L, n, replace = TRUE), rownames(source$L))
  G <- source$G
  lists <- lapply(0:1, function(g) which(G == g))
  Ng <- setNames(lengths(lists), c("0", "1"))
  # Generators receive the same participants/strata in enrollment order.
  # Each design has its own RNG role, so reordering the loop preserves A.
  assignments <- setNames(vector("list", 6L), design_order)
  for (id in design_order) {
    use_role(id)
    prob <- design_parameters[[id]]$prob
    generated <- switch(id,
      A1 = rand_A1(prob = prob[G + 1L]),
      A2 = rand_A2(G = G, prob_by_stratum = prob),
      A3 = rand_A3(G = G),
      A4 = rand_A4(G = G),
      B1 = rand_B1(prob = prob[G + 1L]),
      B2 = rand_B2(G = G, prob_by_stratum = prob))
    A <- generated$A
    signed <- if (id == "A4") generated else NULL
    names(A) <- names(G)
    pi1 <- setNames(prob[G + 1L], names(G))
    pi <- cbind(`1` = pi1, `2` = 1 - pi1)
    V <- design_parameters[[id]]$V
    # Covariance given G and n, including terminal blocks and cross-stratum pairs.
    finite <- diag(Ng * prob * (1 - prob) / n, 2L)
    if (id %in% c("A2", "B2")) {
      terminal <- Ng %% 4L
      finite <- diag(terminal * prob * (1 - prob) * (4 - terminal) / (3 * n), 2L)
    }
    if (id == "A3") finite[1, 2] <- finite[2, 1] <- -min(Ng) / (4 * n)
    if (id == "A4") finite <- (outer(c(-1, 1) * signed$dg,
      c(-1, 1) * signed$dg) + diag(.25 * (Ng %% 2L), 2L)) / n
    dimnames(V) <- dimnames(finite) <- list(c("0", "1"), c("0", "1"))
    M <- setNames(vapply(lists, function(idx) sum(A[idx] == 1L), integer(1L)), c("0", "1"))
    assignments[[id]] <- list(A = A, pi = pi, pi1 = pi1, pi2 = 1 - pi1,
      V_Delta = V, Delta = (M - prob * Ng) / sqrt(n), counts = cbind(N = Ng, arm1 = M, arm2 = Ng - M),
      normal_limit = id != "A4", imbalance_law = if (id == "A4") "two_point" else "gaussian",
      finite_imbalance_cov = finite, finite_covariance_conditioning = "given G and n",
      signed_imbalance = if (id == "A4") signed[c("sign", "rounding", "dg")] else NULL)
  }
  # Observable release: L1/L2 means and outcomes from target arms 0/2.
  # mu1_dagger remains full-data and is not passed to the learner or release.
  eta <- colMeans(target$h)
  frac <- c(`0` = mean(target$A == 0L), `2` = mean(target$A == 2L))
  mu0 <- if (frac["0"] > 0) mean(target$observed_Y[target$A == 0L]) else NA_real_
  mu2 <- if (frac["2"] > 0) mean(target$observed_Y[target$A == 2L]) else NA_real_
  mu1dagger <- mean(target$Y_potential[, "1"])
  zeta <- c(eta, mu0 = unname(mu0), mu1_dagger = mu1dagger, mu2 = unname(mu2))
  Tplus <- cbind(sweep(target$h, 2L, eta, "-"),
    mu0 = if (frac["0"] > 0) as.numeric(target$A == 0L) / frac["0"] *
      (target$Y_potential[, "0"] - mu0) else rep(NA_real_, n),
    mu1_dagger = target$Y_potential[, "1"] - mu1dagger,
    mu2 = if (frac["2"] > 0) as.numeric(target$A == 2L) / frac["2"] *
      (target$Y_potential[, "2"] - mu2) else rep(NA_real_, n))
  # Sigma0_plus is on the sqrt(n_target) scale; release variance is divided by n.
  # Plug-in rows use the actually observed arm fractions.
  Splus <- crossprod(Tplus) / n
  list(n = n, replication_id = replication_id, source = source, target = target,
       folds = folds, assignments = assignments,
       release = list(eta = eta, mu0 = unname(mu0), mu2 = unname(mu2), n_target = n,
                      status = if (all(frac > 0)) "ok" else "empty_target_arm"),
       benchmarks = list(zeta_plus = zeta, Sigma0_plus = Splus,
         correlation0_plus = if (all(frac > 0) && all(diag(Splus) > 0)) cov2cor(Splus) else Splus * NA_real_,
         marginal_variance0_plus = diag(Splus), target_fractions = frac,
         raw_source = .randomization_raw_benchmark(source$h, source$Y_potential),
         raw_target = .randomization_raw_benchmark(target$h, target$Y_potential),
         metadata = list(Sigma0_plus_scale = "sqrt_n_target", release_covariance = "Sigma0_plus/n0, first order",
           estimator = "mean outer product of plug-in influence rows; sample arm fractions",
           mu1_dagger = "full target potential-outcome mean; oracle-only, no randomized arm 1")),
       rng = list(seed = seed, n = n, replication_id = replication_id,
         algorithm = "L'Ecuyer-CMRG/Inversion/Rejection: nth stream, 10 substreams per replication in fixed role order",
         states = states))
}

# Empirical full-data moments on the participant scale (divisor n).
.randomization_raw_benchmark <- function(h, potential) {
  X <- cbind(h, potential)
  colnames(X) <- c("L1", "L2", "Y0", "Y1", "Y2")
  centered <- sweep(X, 2L, colMeans(X), "-")
  V <- crossprod(centered) / nrow(X)
  list(mean = colMeans(X), covariance = V,
       correlation = if (all(diag(V) > 0)) cov2cor(V) else V * NA_real_,
       marginal_variance = diag(V), normalization = "empirical central moment 1/n",
       scale = "raw participant covariance", oracle_only = TRUE)
}

# Inputs: observed X, Y, A, exact assignment margins pi and five external folds.
# Outputs: row-aligned predictions, fold/arm models and fitting diagnostics.

# This formula controls both training and prediction matrices. The study uses
# an intercept and L1,...,L5, with unweighted OLS on the entire arm outside each
# fold, including B1/B2. Neither calibration weights nor 1/pi enter training.
# The formula accepts an intercept and direct covariate terms. Data-dependent
# transformations need their own training/prediction implementation.
randomization_ols_formula <- Y ~ L1 + L2 + L3 + L4 + L5
randomization_ols_tolerance <- 1e-10

fit_randomization_ols <- function(X, Y, A, pi, folds) {
  if (!identical(randomization_ols_formula[[2L]], as.name("Y")))
    stop("The outcome regression response must be Y.", call. = FALSE)
  predictor_terms <- stats::delete.response(stats::terms(randomization_ols_formula))
  if (attr(predictor_terms,"intercept") != 1L ||
      !all(attr(predictor_terms,"term.labels") %in% colnames(X)))
    stop("OLS requires an intercept and direct observed covariate terms.", call. = FALSE)

  fit_fun <- function(train) {
    Z <- stats::model.matrix(predictor_terms, as.data.frame(train$X))
    if (nrow(Z) <= ncol(Z)) stop("Insufficient training rows for the OLS specification.")
    f <- stats::lm.fit(Z, train$Y, tol = randomization_ols_tolerance, singular.ok = FALSE)
    if (any(!is.finite(f$coefficients))) stop("Nonfinite OLS coefficients.")
    list(coefficients = f$coefficients, predictor_names = colnames(train$X),
         training_row_id = train$row_id, rank = f$rank, weighting = "none")
  }
  predict_fun <- function(model, new_X) {
    if (!identical(colnames(new_X), model$predictor_names)) stop("Misaligned OLS predictors.")
    drop(stats::model.matrix(predictor_terms, as.data.frame(new_X)) %*% model$coefficients)
  }

  # The shared cross-fitting routine validates folds and restricts training rows.
  ans <- crossfit_augmentation(X, Y, A, pi, folds, fit_fun, predict_fun)
  ans$diagnostics$learner <- "unweighted_OLS"
  ans$diagnostics$weighting <- "none"
  ans
}

.randomization_compact_source <- function(s) {
  wanted <- c("Omega","Omega_fo","B","target_loading","Omega_S","Omega_S_fo",
    "Gamma_centered","Gamma_universal","Gamma_assignment","lambda","Lambda",
    "design_contribution","residual_covariance_by_stratum","b","inference_status",
    "fo_inference_status","source_measure","oracle_only","provenance","message")
  s[intersect(wanted,names(s))]
}

# Inference coordinates: source uses the sqrt(n_source) scale,
# Sigma0 uses sqrt(n_target); true/E and true/T use source full data.
.randomization_codes <- function() list(design=c("A1","A2","A3","A4","B1","B2"),
  method=c("MAIC","oracle","fitted"),estimand=c("nu1","nu2","delta12","theta_U","theta_A"),
  mode=c("fo","po","cs","true"),regime=c("K","E","T"))

.randomization_try <- function(expr) tryCatch(expr,error=function(e)
  list(success=FALSE,status="covariance_error",inference_status="covariance_error",
       fo_inference_status="covariance_error",message=conditionMessage(e)))

.randomization_source_for_point <- function(component, point) {
  component$point_reference <- point
  component$n_source <- point$n_source; component$eta <- point$fit$eta
  component$route <- point$design$route
  if (is.null(component$inference_status)) component$inference_status <- if(isTRUE(component$success)) "ok" else "source_unavailable"
  if (is.null(component$fo_inference_status)) component$fo_inference_status <- component$inference_status
  component
}

# Rows: interval modes. Columns: K/E/T information.
# observed = observable source; full = source full data; K = integrated reference.
# FO/PO use direct target terms, CS marginal blocks, true the complete block.
.randomization_inference_plan <- function() {
  modes <- c(fo="fo",po="po",cs="cs",true="exact")
  source <- cbind(
    K=c(fo="K",po="K",cs="K",true="K"),
    E=c(fo="observed",po="observed",cs="observed",true="full"),
    T=c(fo="observed",po="observed",cs="observed",true="full"))
  target <- cbind(
    K=c(fo="K_direct",po="K_direct",cs="K_cs",true="K_true"),
    E=c(fo="E_direct",po="E_direct",cs="E_cs",true="E_true"),
    T=c(fo="T_direct",po="T_direct",cs="T_cs",true="T_true"))
  list(modes=modes,source=source,target=target)
}

# Prepare target covariance blocks according to the map, without additional fits.
.randomization_target_specs <- function(release,matrices,plan) {
  specs<-list();hn<-names(release$eta);coords<-c(hn,"mu0","mu2")
  for(regime in colnames(plan$target))for(mode in rownames(plan$target)) {
    key<-plan$target[mode,regime]
    if(!is.null(specs[[key]]))next
    S<-matrices[[if(regime=="T"&&mode=="true")"T_true"else regime]]
    if(is.null(S))S<-matrix(NA_real_,length(coords),length(coords),dimnames=list(coords,coords))
    else S<-S[coords,coords,drop=FALSE]
    if(mode%in%c("fo","po"))S<-S[c("mu0","mu2"),c("mu0","mu2"),drop=FALSE]
    if(mode=="cs"){S[hn,c("mu0","mu2")]<-NA_real_;S[c("mu0","mu2"),hn]<-NA_real_}
    specs[[key]]<-list(eta=release$eta,n_target=release$n_target,
      mu0=if(is.finite(release$mu0))release$mu0 else NULL,
      mu2=if(is.finite(release$mu2))release$mu2 else NULL,
      covariance=S,covariance_scale="sqrt_n_target",
      covariance_kind=if(regime=="K")"known"else"estimated",
      covariance_validity=if(regime=="K")NULL else"consistent",
      provenance=paste("Study 4",regime,if(regime=="T")"source transported conditional moments"else
        "population quadrature / empirical target release rows"))
  }
  specs
}

randomization_replication <- function(n, replication_id, population, seed) {
  design_order <- .randomization_codes()$design
  # 1. One pair, target release and iid folds shared by all six designs.
  data <- generate_randomization_pair(n,replication_id,seed,design_order=design_order)
  S <- data$source
  rel <- data$release
  ids <- rownames(S$h)
  # 2. Fit pooled calibration once, including for outcome-oracle estimation.
  fit <- maic_calibrate(S$h,rel$eta)
  folds <- external_folds(data$folds,ids,5L,provenance="Study 4 external iid five-fold stream")
  oracle <- S$m[,c("1","2"),drop=FALSE]
  # The true/T benchmark uses source potential outcomes, never latent target outcomes.
  transported_true <- if(fit$success) .randomization_try(transport_target_covariance(fit$r,S$h,
    target_pi=c("0"=.5,"2"=.5),treatment_map=c(mu0="0",mu1_dagger="1",mu2="2"),
    potential_outcomes=S$Y_potential,
    provenance="Study 4 T true: full source potential outcomes, fitted transport weights")) else
    list(success=FALSE,status="calibration_failed")
  codes <- .randomization_codes(); dn <- list(codes$method,codes$estimand,codes$mode,codes$regime)
  inference_plan<-.randomization_inference_plan()
  designs <- setNames(vector("list",6L),codes$design)
  # 3. Each design reveals its observed outcomes on the same individuals.
  for (id in design_order) {
    a <- data$assignments[[id]]; A <- a$A; pi <- a$pi
    Y <- setNames(S$Y_potential[cbind(seq_len(n),match(A,colnames(S$Y_potential)))],ids)
    design <- maic_design(pi,S$G,"car",c("0","1"),
      V_Delta=a$V_Delta,V_Delta_provenance=paste("Study 4 prescribed population imbalance limit",id),
      limiting_law=if(id=="A4") "non_gaussian" else "gaussian")
    universal <- maic_design(pi,S$G,"universal",c("0","1"),
      limiting_law="gaussian")
    # 4. Unweighted OLS: train on the entire arm outside the held-out fold.
    fitted <- fit_randomization_ols(S$L,Y,A,pi,folds)
    common <- maic_inference_common(fit,Y,A,design)
    # Observed T transport uses only observed source outcomes and exact margins.
    transported <- if(fit$success) .randomization_try(transport_target_covariance(fit$r,S$h,Y,A,pi,
      treatment_map=c(mu0="2",mu1_dagger="1",mu2="2"),
      provenance="Study 4 T observed: fitted tilt and exact source margins; target0/source2 centered-moment equivalence")) else
      list(success=FALSE,status="calibration_failed")
    point <- matrix(NA_real_,3L,5L,dimnames=dn[1:2]);point_status<-point;point_status[]<-"point_unavailable"
    variances <- array(NA_real_,c(3L,5L,4L,3L),dimnames=dn)
    source_variance <- target_variance <- variances;inference_status<-variances;inference_status[]<-"point_unavailable"
    source_components <- list();messages<-list()
    target_specs<-.randomization_target_specs(rel,list(K=population$Sigma0_plus,
      E=data$benchmarks$Sigma0_plus,T=transported$Sigma0_plus,
      T_true=transported_true$Sigma0_plus),inference_plan)
    # 5. Hajek MAIC / outcome-oracle / fitted; raw-IPW B and fitting are design-specific.
    for(method in codes$method) {
      augmentation <- switch(method,MAIC=NULL,oracle=oracle,fitted=fitted)
      ds <- if(method=="MAIC") design else universal
      p <- maic_estimate(fit,Y,A,ds,augmentation)
      point[method,1:2] <- p$estimate;point_status[method,1:2]<-p$point_status
      if(all(p$point_status=="ok")) {
        point[method,3:5] <- c(p$estimate[1]-p$estimate[2],p$estimate[1]-rel$mu0,
                              rel$mu2+p$estimate[1]-p$estimate[2]-rel$mu0)
        point_status[method,3:5] <- ifelse(is.finite(point[method,3:5]),"ok","target_mean_unavailable")
      }
      # Omega and Omega_fo are covariances on the sqrt(n_source) scale.
      observed <- maic_source_inference(p,common)
      full <- if(all(p$point_status=="ok") && common$success) .randomization_try(maic_source_benchmark(
        h=S$h,r=fit$r,potential_outcomes=S$Y_potential,augmentation=p$augmentation,
        nu=p$estimate,eta=rel$eta,pi=pi,G=S$G,V_Delta=a$V_Delta,route=ds$route,B=common$B,
        provenance="Study 4 empirical full-data Q1 sampling/assignment decomposition; observed raw-IPW B and fitted r")) else
        list(success=FALSE,inference_status="point_unavailable",fo_inference_status="point_unavailable")
      K <- population$source[[id]][[if(method=="MAIC") "maic" else "oracle"]]
      K$inference_status <- K$fo_inference_status <- "ok";K$success<-TRUE
      source_components[[method]] <- list(observed=.randomization_compact_source(observed),full_data=.randomization_compact_source(full))
      # 6. The explicit K/E/T map selects observed or full-data inputs.
      sources<-lapply(list(K=K,observed=observed,full=full),.randomization_source_for_point,point=p)
      v<-infer_effects_batch(p,sources,target_specs,inference_plan$source,inference_plan$target,
        modes=inference_plan$modes,principal_block_fallback=TRUE)
      variances[method,,,]<-v$variance;source_variance[method,,,]<-v$source_variance
      target_variance[method,,,]<-v$target_variance;inference_status[method,,,]<-v$inference_status
      for(regime in codes$regime)for(mode in codes$mode)
        if(nzchar(v$messages[mode,regime]))messages[[paste(method,mode,regime,sep="/")]]<-v$messages[mode,regime]
    }
    mse <- if(fitted$success) colMeans((fitted$predictions-oracle)^2) else setNames(c(NA_real_,NA_real_),c("1","2"))
    designs[[id]] <- list(point=point,point_status=point_status,variance=variances,
      source_variance=source_variance,target_variance=target_variance,inference_status=inference_status,
      normality=setNames(c(if(id=="A4") "wald_diagnostic_nongaussian" else "normal","normal","normal"),codes$method),
      counts=a$counts,Delta=a$Delta,V_Delta=a$V_Delta,finite_imbalance_cov=a$finite_imbalance_cov,
      prediction_error=mse,fit_status=fitted$status,fit_message=fitted$message,
      fit_diagnostics=fitted$diagnostics[intersect(c("learner","weighting","n_train",
        "failed_fold","failed_arm","fold_sizes"),names(fitted$diagnostics))],transport_observed=transported,
      source_components=source_components,messages=messages)
  }
  result <- list(n=n,replication_id=replication_id,seed=seed,release=rel,benchmarks=data$benchmarks,
    transport_true=transported_true,calibration=list(status=fit$status,message=fit$message,
      ESS=fit$diagnostics$ess,mean_r=if(fit$success)mean(fit$r) else NA_real_,
      max_balance=fit$diagnostics$max_abs_balance,beta=fit$beta),designs=designs)
  result
}

# Validate every design, method and information regime, allowing explicitly
# unavailable estimates and rejecting missing values marked as successful.
validate_replica <- function(x, config, id) {
  r <- x
  n <- as.integer(config$n)
  id <- as.integer(id)
  codes<-.randomization_codes();dn<-list(codes$method,codes$estimand,codes$mode,codes$regime)
  finite_or_na<-function(x)is.numeric(x)&&!any(is.infinite(x)|is.nan(x))
  statuses<-function(x)is.character(x)&&!anyNA(x)&&all(nzchar(x))
  matrix_ok<-function(x,axes)is.matrix(x)&&finite_or_na(x)&&identical(dimnames(x),axes)
  if(!is.list(r)||!identical(r$n,n)||!identical(r$replication_id,id)||
      !is.list(r$release)||!identical(r$release$n_target,n)||
      !identical(names(r$release$eta),c("L1","L2"))||any(!is.finite(r$release$eta))||
      !is.list(r$benchmarks)||!is.list(r$calibration)||!statuses(r$calibration$status)||
      length(r$calibration$status)!=1L||!is.list(r$transport_true)||!identical(r$seed,config$seed)||
      !identical(names(r$designs),codes$design))return(FALSE)
  bn<-c("L1","L2","mu0","mu1_dagger","mu2");rn<-c("L1","L2","Y0","Y1","Y2")
  if(!matrix_ok(r$benchmarks$Sigma0_plus,list(bn,bn))||
      !matrix_ok(r$benchmarks$raw_source$covariance,list(rn,rn))||
      !matrix_ok(r$benchmarks$raw_target$covariance,list(rn,rn)))return(FALSE)
  for(d in r$designs) {
    if(!is.list(d)||!matrix_ok(d$point,dn[1:2])||
        !identical(dimnames(d$point_status),dn[1:2])||!statuses(d$point_status)||
        any(d$point_status=="ok" & !is.finite(d$point))||
        !identical(dimnames(d$inference_status),dn)||!statuses(d$inference_status)||
        !identical(names(d$source_components),codes$method)||
        !is.list(d$transport_observed)||!statuses(d$fit_status)||
        !identical(names(d$Delta),c("0","1"))||any(!is.finite(d$Delta)))return(FALSE)
    for(field in c("variance","source_variance","target_variance"))
      if(!finite_or_na(d[[field]])||!identical(dimnames(d[[field]]),dn))return(FALSE)
    point_available<-array(d$point_status=="ok" & is.finite(d$point),dim=dim(d$variance))
    if(any(d$inference_status=="ok" & (!is.finite(d$variance)|d$variance<=0|!point_available)))return(FALSE)
  }
  TRUE
}
