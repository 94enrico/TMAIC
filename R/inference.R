# Target releases and delta-method inference, plain lists and base R only.
# The full variance estimator uses the complete loading
# q = direct target gradient + C_eta' B' source gradient.

.maic_effect_size <- function(x, label) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < 1 || x != floor(x)) stop(label, " must be a positive integer.", call. = FALSE)
  unname(x)
}

.maic_effect_names <- function(x) {
  !is.null(x) && !anyNA(x) && !anyDuplicated(x) && all(nzchar(x))
}

.maic_effect_psd <- function(x, label, tol = 1e-10) {
  if (!length(x)) return(invisible(TRUE))
  scale <- max(1, max(abs(x)))
  if (max(abs(x - t(x))) > tol * scale)
    stop(label, " is asymmetric beyond numerical tolerance.", call. = FALSE)
  ev <- eigen((x + t(x)) / 2, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < -tol * max(1, max(abs(ev))))
    stop(label, " is materially indefinite; no projection or jitter applied.", call. = FALSE)
  invisible(TRUE)
}

# covariance may be a named subset of the release covariance; symmetric NA
# entries explicitly mean unavailable. Missing entries are never zero-filled.
# sqrt_n_target: covariance of sqrt(n_target) * (release - population release).
# release: covariance of the release itself, explicitly multiplied by n_target.
# An appropriate released covariance may arise from any supported target CLT;
# this propagation interface does not impose the Bernoulli transport constructor's law.
target_release <- function(eta, n_target, mu0 = NULL, mu2 = NULL,
                           covariance = NULL, covariance_scale = NULL,
                           provenance = NULL, covariance_kind = "unspecified",
                           covariance_assumptions = NULL, covariance_validity = NULL) {
  if (!is.numeric(eta) || !is.null(dim(eta)) || any(!is.finite(eta)) ||
      (length(eta) && !.maic_effect_names(names(eta))) ||
      any(names(eta) %in% c("mu0", "mu2", "(Intercept)")))
    stop("eta must be a finite named vector with distinct nonreserved names.", call. = FALSE)
  if (!length(eta)) eta <- setNames(numeric(0), character(0))
  n_target <- .maic_effect_size(n_target, "n_target")
  for (nm in c("mu0", "mu2")) {
    x <- get(nm)
    if (!is.null(x) && (!is.numeric(x) || length(x) != 1L || !is.finite(x)))
      stop(nm, " must be NULL (not released) or one finite number.", call. = FALSE)
  }
  release_names <- c(names(eta), "mu0", "mu2")
  Sigma0 <- matrix(NA_real_, length(release_names), length(release_names),
                   dimnames = list(release_names, release_names))
  symmetry_error <- 0
  if (!is.null(covariance)) {
    if (!is.character(covariance_scale) || length(covariance_scale) != 1L ||
        is.na(covariance_scale) ||
        !covariance_scale %in% c("sqrt_n_target", "release"))
      stop("Supply covariance_scale explicitly: 'sqrt_n_target' or 'release'.", call. = FALSE)
    if (!is.matrix(covariance) || !is.numeric(covariance) ||
        nrow(covariance) != ncol(covariance) ||
        !.maic_effect_names(rownames(covariance)) ||
        !.maic_effect_names(colnames(covariance)) ||
        !setequal(rownames(covariance), colnames(covariance)) ||
        !all(rownames(covariance) %in% release_names) ||
        any(is.infinite(covariance)) || any(is.nan(covariance)))
      stop("covariance must be a named square matrix on release coordinates; only NA may denote unavailable entries.", call. = FALSE)
    covariance <- covariance[rownames(covariance), rownames(covariance), drop = FALSE]
    if (!identical(is.na(covariance), is.na(t(covariance))))
      stop("Unavailable covariance entries must have a symmetric NA pattern.", call. = FALSE)
    observed <- !is.na(covariance)
    if (any(observed)) {
      symmetry_error <- max(abs(covariance - t(covariance)), na.rm = TRUE)
      if (symmetry_error > 1e-10 * max(1, abs(covariance[observed])))
        stop("covariance is asymmetric beyond numerical tolerance.", call. = FALSE)
    }
    # Remove roundoff asymmetry only, within the documented 1e-10 tolerance.
    covariance <- (covariance + t(covariance)) / 2
    if (any(diag(covariance) < 0, na.rm = TRUE))
      stop("Released marginal variances must be nonnegative.", call. = FALSE)
    if (!anyNA(covariance)) .maic_effect_psd(covariance, "covariance")
    if (identical(covariance_scale, "release")) covariance <- n_target * covariance
    if (any(is.infinite(covariance)))
      stop("Covariance scale conversion overflowed.", call. = FALSE)
    Sigma0[rownames(covariance), colnames(covariance)] <- covariance
  } else if (!is.null(covariance_scale)) {
    stop("covariance_scale requires a supplied covariance.", call. = FALSE)
  }
  if (!is.null(provenance) && (!is.character(provenance) || length(provenance) != 1L || is.na(provenance)))
    stop("provenance must be NULL or a character scalar.", call. = FALSE)
  if (!is.character(covariance_kind) || length(covariance_kind) != 1L ||
      is.na(covariance_kind) ||
      !covariance_kind %in% c("known", "estimated", "completed", "unspecified"))
    stop("covariance_kind must be known, estimated, completed, or unspecified.", call. = FALSE)
  if (covariance_kind != "unspecified" && (is.null(provenance) || !nzchar(provenance)))
    stop("A declared covariance_kind requires nonempty provenance.", call. = FALSE)
  if (!is.null(covariance_assumptions) &&
      (!is.character(covariance_assumptions) || length(covariance_assumptions) != 1L ||
       is.na(covariance_assumptions) || !nzchar(covariance_assumptions)))
    stop("covariance_assumptions must be NULL or a nonempty character scalar.", call. = FALSE)
  if (covariance_kind == "completed" && is.null(covariance_assumptions))
    stop("A completed covariance requires explicit covariance_assumptions.", call. = FALSE)
  if (!is.null(covariance_validity) &&
      (!is.character(covariance_validity) || length(covariance_validity) != 1L ||
       is.na(covariance_validity) || !covariance_validity %in% c("consistent", "upper_bound")))
    stop("covariance_validity must be NULL, consistent, or upper_bound.", call. = FALSE)
  if (!is.null(covariance_validity) &&
      (covariance_kind == "unspecified" || is.null(provenance) || !nzchar(provenance)))
    stop("covariance_validity requires a declared covariance_kind and provenance.", call. = FALSE)
  list(eta = eta, mu0 = if (is.null(mu0)) NULL else unname(mu0),
       mu2 = if (is.null(mu2)) NULL else unname(mu2), n_target = n_target,
       Sigma0 = Sigma0, covariance_scale = "sqrt_n_target",
       input_covariance_scale = covariance_scale, provenance = provenance,
       covariance_kind = covariance_kind, covariance_assumptions = covariance_assumptions,
       covariance_validity = covariance_validity,
       diagnostics = list(symmetry_error = symmetry_error, covariance_tolerance = 1e-10))
}

.maic_effect_eval <- function(fun, x) {
  value <- tryCatch(suppressWarnings(fun(unname(x))), error = function(e) NA_real_)
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) NA_real_ else unname(value)
}

# Scalar ingredients use the root-n_target covariance scale. A component
# can instead be supplied on release scale, but only by explicit declaration.
.maic_cs_inputs <- function(components, quantities, n_target) {
  if (is.null(components)) return(setNames(vector("list", length(quantities)), quantities))
  if (!is.list(components) || !.maic_effect_names(names(components)) ||
      !all(names(components) %in% quantities))
    stop("cs_components must be a named list on the estimand coordinates.", call. = FALSE)
  result <- setNames(vector("list", length(quantities)), quantities)
  for (quantity in names(components)) {
    entries <- components[[quantity]]
    if (!is.list(entries) || !.maic_effect_names(names(entries)) ||
        !all(names(entries) %in% c("A", "C")))
      stop("Each cs_components estimand needs named A and/or C entries.", call. = FALSE)
    for (nm in names(entries)) {
      x <- entries[[nm]]
      if (!is.list(x) || !is.numeric(x$value) || length(x$value) != 1L ||
          !is.finite(x$value) || x$value < 0 ||
          !is.character(x$validity) || length(x$validity) != 1L ||
          is.na(x$validity) || !x$validity %in% c("consistent", "upper_bound") ||
          !is.character(x$provenance) || length(x$provenance) != 1L ||
          is.na(x$provenance) || !nzchar(x$provenance) ||
          !is.character(x$covariance_scale) || length(x$covariance_scale) != 1L ||
          is.na(x$covariance_scale) ||
          !x$covariance_scale %in% c("sqrt_n_target", "release"))
        stop("Each CS component requires a finite nonnegative value, validity (consistent/upper_bound), provenance and explicit covariance_scale.", call. = FALSE)
      x$input_covariance_scale <- x$covariance_scale
      if (x$covariance_scale == "release") x$value <- x$value * n_target
      if (!is.finite(x$value)) stop("CS component scale conversion overflowed.", call. = FALSE)
      x$covariance_scale <- "sqrt_n_target"
      result[[quantity]][[nm]] <- x
    }
  }
  result
}

.maic_cs_component <- function(loading, target_context, external, label) {
  if (!is.null(external)) return(c(external, list(source = "external", coordinates = character(0))))
  if (anyNA(loading)) return(list(value = NA_real_, source = "unavailable"))
  selected <- names(loading)[loading != 0]
  target <- target_context$target
  block <- target$Sigma0[selected, selected, drop = FALSE]
  if (anyNA(block)) return(list(value = NA_real_, source = "unavailable", coordinates = selected))
  .maic_effect_selected_psd(target_context, selected, label)
  value <- if (!length(selected)) 0 else as.numeric(loading[selected] %*% block %*% loading[selected])
  # A roundoff-negative quadratic form is not clipped into a claimed bound.
  if (!is.finite(value) || value < 0) return(list(value = NA_real_, source = "invalid_quadratic_form"))
  list(value = value, source = if (!length(selected)) "zero_loading" else "target_covariance",
       validity = if (!length(selected) || target$covariance_kind == "known") "known" else
         if (is.null(target$covariance_validity)) "not_declared" else target$covariance_validity,
       provenance = target$provenance, covariance_assumptions = target$covariance_assumptions,
       covariance_kind = target$covariance_kind, covariance_scale = "sqrt_n_target",
       coordinates = selected)
}

# A context is local to one public call/batch. Inputs are validated before a
# context exists; its small caches contain only checks of those unchanged
# inputs. There is no global skip-validation switch or cross-call cache.
.maic_effect_validate_estimate <- function(estimate) {
  arms <- c("nu1", "nu2")
  if (!is.list(estimate) || !is.numeric(estimate$estimate) ||
      !is.null(dim(estimate$estimate)) || !identical(names(estimate$estimate), arms) ||
      !is.character(estimate$point_status) || !identical(names(estimate$point_status), arms) ||
      anyNA(estimate$point_status) || any(!nzchar(estimate$point_status)) ||
      any(estimate$point_status == "ok" & !is.finite(estimate$estimate)))
    stop("estimate requires named nu1/nu2 estimates and point_status; successful points must be finite.", call. = FALSE)
  invisible(TRUE)
}

.maic_effect_source_context <- function(estimate, source_inference) {
  if (!is.list(source_inference) ||
      !is.character(source_inference$inference_status) || length(source_inference$inference_status) != 1L ||
      is.na(source_inference$inference_status) || !nzchar(source_inference$inference_status) ||
      !is.character(source_inference$route) || length(source_inference$route) != 1L ||
      is.na(source_inference$route) || !nzchar(source_inference$route))
    stop("source_inference requires explicit inference_status and route.", call. = FALSE)
  reference <- source_inference$point_reference
  if (!is.null(reference)) {
    if (!identical(reference, estimate))
      stop("source_inference is stale: point_reference differs from estimate.", call. = FALSE)
  } else if (any(c("fit", "Y", "A", "design", "augmentation", "row_id", "n_source") %in% names(estimate))) {
    stop("Runtime source_inference requires point_reference for the supplied estimate.", call. = FALSE)
  }
  list(source = source_inference, n_source = .maic_effect_size(source_inference$n_source, "n_source"),
       cache = new.env(parent = emptyenv()))
}

.maic_effect_source_mode <- function(context, eta_names, mode) {
  s <- context$source; arms <- c("nu1", "nu2")
  key <- if (mode == "fo") "fo" else "full"
  if (exists(key, context$cache, inherits = FALSE)) ans <- get(key, context$cache) else {
    status <- if (mode == "fo") s$fo_inference_status else s$inference_status
    if (is.null(status)) status <- "fo_components_unavailable"
    if (!is.character(status) || length(status) != 1L || is.na(status) || !nzchar(status))
      stop("The selected source inference status must be a nonempty character scalar.", call. = FALSE)
    Omega <- if (mode == "fo") s$Omega_fo else s$Omega
    ok <- identical(status, "ok")
    if (ok) {
      if (!is.matrix(Omega) || !is.numeric(Omega) || !identical(rownames(Omega), arms) ||
          !identical(colnames(Omega), arms) || any(!is.finite(Omega)))
        stop("The selected source covariance (Omega or Omega_fo) must be finite on named nu1/nu2 coordinates.", call. = FALSE)
      .maic_effect_psd(Omega, if (mode == "fo") "Omega_fo" else "Omega")
    }
    ans <- list(source_ok = ok, source_status = status, Omega = Omega,
                n_source = context$n_source, target_loading = NULL)
    assign(key, ans, context$cache)
  }
  if (ans$source_ok && mode %in% c("exact", "cs")) {
    if (exists("loading", context$cache, inherits = FALSE)) loading <- get("loading", context$cache) else {
      loading <- s$target_loading
      if (!is.null(loading)) {
        if (!is.matrix(loading) || !is.numeric(loading) ||
            !identical(rownames(loading), arms) || ncol(loading) != length(eta_names) ||
            (length(eta_names) && !identical(colnames(loading), eta_names)) || any(!is.finite(loading)))
          stop("source_inference$target_loading must be finite with rows nu1/nu2 and ordered eta columns.", call. = FALSE)
      } else if (!is.null(s$B)) {
        B <- s$B
        if (!is.matrix(B) || !is.numeric(B) || !identical(rownames(B), arms) ||
            !identical(colnames(B), c("(Intercept)", eta_names)) || any(!is.finite(B)))
          stop("source_inference$B must be finite with rows nu1/nu2 and columns (Intercept), eta.", call. = FALSE)
        loading <- B[, eta_names, drop = FALSE]
      } else if (!length(eta_names)) loading <- matrix(numeric(0), 2, 0, dimnames = list(arms, eta_names))
      assign("loading", loading, context$cache)
    }
    ans$target_loading <- loading
  }
  ans
}

.maic_effect_target_context <- function(target, validated = FALSE) {
  if (!validated) {
    if (!is.list(target) || !identical(target$covariance_scale, "sqrt_n_target"))
      stop("target must be constructed by target_release().", call. = FALSE)
    checked <- target_release(target$eta, target$n_target, target$mu0, target$mu2,
      target$Sigma0, "sqrt_n_target", target$provenance,
      if (is.null(target$covariance_kind)) "unspecified" else target$covariance_kind,
      target$covariance_assumptions, target$covariance_validity)
  } else checked <- target
  list(target = checked, cache = new.env(parent = emptyenv()))
}

.maic_effect_selected_psd <- function(context, selected, label) {
  if (!length(selected)) return(invisible(TRUE))
  # Keep each selected block's original relative tolerance even when the
  # whole matrix passed at a much larger scale. Reuse only identical checks.
  key <- paste(match(selected, rownames(context$target$Sigma0)), collapse = ",")
  if (!exists(key, context$cache, inherits = FALSE)) {
    .maic_effect_psd(context$target$Sigma0[selected, selected, drop = FALSE], label)
    assign(key, TRUE, context$cache)
  }
  invisible(TRUE)
}

.maic_effect_point_context <- function(estimate, checked, g, dg, domain) {
  if (!is.function(g) || (!is.null(dg) && !is.function(dg)) || !is.function(domain))
    stop("g, dg (when supplied), and domain must be functions.", call. = FALSE)
  if (is.null(dg) && identical(g, identity)) dg <- function(x) 1
  arms <- c("nu1", "nu2"); quantities <- c(arms, "delta12", "theta_U", "theta_A")
  eta_names <- names(checked$eta); release_names <- c(eta_names, "mu0", "mu2")
  values <- setNames(rep(NA_real_, 5L), quantities)
  point_status <- setNames(rep("source_point_unavailable", 5L), quantities)
  values[arms] <- estimate$estimate; point_status[arms] <- estimate$point_status
  values[arms[estimate$point_status != "ok"]] <- NA_real_
  if (all(point_status[arms] == "ok")) {
    values["delta12"] <- values["nu1"] - values["nu2"]
    point_status["delta12"] <- if (is.finite(values["delta12"])) "ok" else "nonfinite_point"
    if (point_status["delta12"] != "ok") values["delta12"] <- NA_real_
  }
  d <- matrix(NA_real_, 5L, 2L, dimnames = list(quantities, arms))
  direct <- matrix(NA_real_, 5L, length(release_names), dimnames = list(quantities, release_names))
  derivative_status <- setNames(rep("ok", 5L), quantities)
  d[1:3, ] <- rbind(c(1, 0), c(0, 1), c(1, -1)); direct[1:3, ] <- 0
  reconstructed <- if (!is.null(checked$mu2)) checked$mu2 + values["delta12"] else NA_real_
  for (quantity in c("theta_U", "theta_A")) {
    source_needed <- if (quantity == "theta_U") "nu1" else "delta12"
    if (point_status[source_needed] != "ok") next
    if (is.null(checked$mu0) || (quantity == "theta_A" && is.null(checked$mu2))) {
      point_status[quantity] <- "target_mean_unavailable"; next
    }
    z <- if (quantity == "theta_U") values["nu1"] else reconstructed
    inputs <- c(z, checked$mu0)
    inside <- vapply(inputs, function(x) {
      is.finite(x) && isTRUE(tryCatch(domain(unname(x)), error = function(e) FALSE))
    }, logical(1))
    transformed <- if (all(inside)) vapply(inputs, function(x) .maic_effect_eval(g, x), numeric(1)) else c(NA_real_, NA_real_)
    if (any(!is.finite(transformed)) || !is.finite(transformed[1L] - transformed[2L])) {
      point_status[quantity] <- "transformation_domain_failure"; next
    }
    values[quantity] <- transformed[1L] - transformed[2L]; point_status[quantity] <- "ok"
    if (is.null(dg)) { derivative_status[quantity] <- "derivative_unavailable"; next }
    deriv <- vapply(inputs, function(x) .maic_effect_eval(dg, x), numeric(1))
    if (any(!is.finite(deriv))) { derivative_status[quantity] <- "derivative_failure"; next }
    d[quantity, ] <- deriv[1L] * if (quantity == "theta_U") c(1, 0) else c(1, -1)
    direct[quantity, ] <- 0; direct[quantity, "mu0"] <- -deriv[2L]
    if (quantity == "theta_A") direct[quantity, "mu2"] <- deriv[1L]
  }
  list(values = values, point_status = point_status, d = d, direct = direct,
       derivative_status = derivative_status, reconstructed = reconstructed,
       eta_names = eta_names, release_names = release_names, quantities = quantities)
}

# One algebra kernel for both interfaces. The compact path computes the same
# diagonal functionals without 25 cross-estimand products or nested summaries.
.maic_effect_kernel <- function(point, source, target_context, mode, cs_inputs, joint = TRUE) {
  checked <- target_context$target; quantities <- point$quantities
  d <- point$d; direct <- point$direct; eta_names <- point$eta_names
  source_ok <- source$source_ok; source_status <- source$source_status
  n_source <- source$n_source; Omega <- source$Omega; loading <- source$target_loading
  q <- indirect <- direct * NA_real_
  inference_status <- setNames(rep("point_unavailable", 5L), quantities)
  selected <- setNames(vector("list", 5L), quantities)
  cs_details <- setNames(vector("list", 5L), quantities)
  tv <- sv <- setNames(rep(NA_real_, 5L), quantities)
  valid_source <- source_ok & point$point_status == "ok" & rowSums(is.na(d)) == 0L
  if (any(valid_source)) sv[valid_source] <- rowSums((d[valid_source, , drop = FALSE] %*% Omega) * d[valid_source, , drop = FALSE]) / n_source
  for (quantity in quantities) {
    if (point$point_status[quantity] != "ok") next
    if (!source_ok) { inference_status[quantity] <- paste0("source_", source_status); next }
    if (point$derivative_status[quantity] != "ok") { inference_status[quantity] <- point$derivative_status[quantity]; next }
    q[quantity, ] <- direct[quantity, ]
    if (mode %in% c("exact", "cs")) {
      indirect[quantity, ] <- 0
      if (!is.null(loading)) {
        if (length(eta_names)) indirect[quantity, eta_names] <- as.numeric(d[quantity, , drop = FALSE] %*% loading)
      } else indirect[quantity, eta_names] <- NA_real_
      q[quantity, ] <- q[quantity, ] + indirect[quantity, ]
    } else indirect[quantity, ] <- 0
    if (mode == "cs") {
      A <- .maic_cs_component(direct[quantity, ], target_context, cs_inputs[[quantity]]$A,
                             paste("CS direct target covariance for", quantity))
      C <- .maic_cs_component(indirect[quantity, ], target_context, cs_inputs[[quantity]]$C,
                             paste("CS indirect target covariance for", quantity))
      cs_details[[quantity]] <- list(A = A, C = C)
      selected[[quantity]] <- unique(c(A$coordinates, C$coordinates))
      if (!is.finite(A$value) || !is.finite(C$value)) inference_status[quantity] <- "target_covariance_unavailable"
      else if (!A$validity %in% c("known", "consistent", "upper_bound") || !C$validity %in% c("known", "consistent", "upper_bound"))
        inference_status[quantity] <- "cs_validity_unavailable"
      else { tv[quantity] <- (sqrt(A$value) + sqrt(C$value))^2 / checked$n_target; inference_status[quantity] <- "ok" }
      next
    }
    if (anyNA(q[quantity, ])) { inference_status[quantity] <- "target_loading_unavailable"; next }
    needed <- point$release_names[q[quantity, ] != 0]; selected[[quantity]] <- needed
    block <- checked$Sigma0[needed, needed, drop = FALSE]
    if (anyNA(block)) inference_status[quantity] <- "target_covariance_unavailable" else {
      .maic_effect_selected_psd(target_context, needed, paste("Selected target covariance for", quantity))
      tv[quantity] <- if (!length(needed)) 0 else as.numeric(q[quantity, needed, drop = FALSE] %*% block %*% q[quantity, needed]) / checked$n_target
      inference_status[quantity] <- "ok"
    }
  }
  variance <- sv + tv
  source_cov <- target_cov <- total_cov <- NULL
  if (joint) {
    source_cov <- target_cov <- total_cov <- matrix(NA_real_, 5L, 5L, dimnames = list(quantities, quantities))
    if (any(valid_source)) source_cov[valid_source, valid_source] <- d[valid_source, , drop = FALSE] %*% Omega %*% t(d[valid_source, , drop = FALSE]) / n_source
    diag(source_cov) <- sv; diag(target_cov) <- tv; diag(total_cov) <- variance
    if (mode != "cs") for (i in quantities) for (j in quantities) {
      if (i == j || !valid_source[i] || !valid_source[j] || anyNA(q[c(i, j), , drop = FALSE])) next
      ii <- selected[[i]]; jj <- selected[[j]]; cross <- checked$Sigma0[ii, jj, drop = FALSE]
      if (anyNA(cross)) next
      target_cov[i, j] <- if (!length(ii) || !length(jj)) 0 else as.numeric(q[i, ii, drop = FALSE] %*% cross %*% q[j, jj]) / checked$n_target
      total_cov[i, j] <- source_cov[i, j] + target_cov[i, j]
    }
  }
  se <- lower <- upper <- setNames(rep(NA_real_, 5L), quantities)
  for (quantity in quantities) {
    if (inference_status[quantity] != "ok") next
    if (!is.finite(variance[quantity])) inference_status[quantity] <- "nonfinite_variance"
    else if (variance[quantity] < 0) inference_status[quantity] <- "negative_variance"
    else if (variance[quantity] == 0) { se[quantity] <- 0; inference_status[quantity] <- "zero_variance" }
    else {
      se[quantity] <- sqrt(variance[quantity])
      if (joint) { lower[quantity] <- point$values[quantity] - point$critical * se[quantity]; upper[quantity] <- point$values[quantity] + point$critical * se[quantity] }
    }
  }
  list(variance = variance, source_variance = sv, target_variance = tv,
       inference_status = inference_status, standard_error = se, lower = lower, upper = upper,
       covariance = total_cov, source_covariance = source_cov, target_covariance = target_cov,
       q = q, indirect = indirect, selected = selected, cs_details = cs_details)
}

# Public inference returns transformed effects, complete joint matrices,
# external CS ingredients and generic Hajek/HT/competitor inputs all use the
# same kernel used by infer_effects_batch().
infer_effects <- function(estimate, source_inference, target, g = identity,
                          dg = NULL, domain = function(x) is.finite(x), level = 0.95,
                          mode = "exact", cs_components = NULL) {
  if (!is.character(mode) || length(mode) != 1L || is.na(mode) || !mode %in% c("fo", "po", "cs", "exact"))
    stop("mode must be one of fo, po, cs, exact.", call. = FALSE)
  if (mode != "cs" && !is.null(cs_components)) stop("cs_components can only be used with mode='cs'.", call. = FALSE)
  .maic_effect_validate_estimate(estimate)
  source_context <- .maic_effect_source_context(estimate, source_inference)
  target_context <- .maic_effect_target_context(target); checked <- target_context$target
  quantities <- c("nu1", "nu2", "delta12", "theta_U", "theta_A")
  cs_inputs <- .maic_cs_inputs(cs_components, quantities, checked$n_target)
  if (!identical(source_inference$eta, checked$eta)) stop("target eta differs from the release used for source calibration.", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("level must lie strictly between zero and one.", call. = FALSE)
  point <- .maic_effect_point_context(estimate, checked, g, dg, domain)
  point$critical <- stats::qnorm((1 + level) / 2)
  src <- .maic_effect_source_mode(source_context, point$eta_names, mode)
  result <- .maic_effect_kernel(point, src, target_context, mode, cs_inputs)
  list(estimates = point$values, covariance = result$covariance,
       source_covariance = result$source_covariance, target_covariance = result$target_covariance,
       standard_error = result$standard_error, point_status = point$point_status,
       inference_status = result$inference_status,
       summary = data.frame(estimand = quantities, estimate = unname(point$values),
         variance = unname(result$variance), SE = unname(result$standard_error),
         lower = unname(result$lower), upper = unname(result$upper), level = level,
         point_status = unname(point$point_status), inference_status = unname(result$inference_status),
         route = source_inference$route, mode = mode, covariance_kind = checked$covariance_kind,
         stringsAsFactors = FALSE),
       gradients = list(source = point$d, direct_target = point$direct, indirect_target = result$indirect, target = result$q),
       n_source = source_context$n_source, n_target = checked$n_target, route = source_inference$route, mode = mode,
       diagnostics = list(selected_target_coordinates = result$selected,
         reconstructed_mu1 = unname(point$reconstructed), source_scale = "sqrt_n_source", target_scale = "sqrt_n_target",
         covariance_scale = "estimator", covariance_tolerance = 1e-10, target_provenance = checked$provenance,
         target_covariance_kind = checked$covariance_kind, target_covariance_validity = checked$covariance_validity,
         target_covariance_assumptions = checked$covariance_assumptions,
         input_target_covariance_scale = target$input_covariance_scale,
         source_component = if (mode == "fo") "Omega_fo" else "Omega", limiting_law = estimate$design$limiting_law,
         wald_interpretation = if (identical(estimate$design$limiting_law, "non_gaussian"))
           "diagnostic_only; covariance availability does not imply a Gaussian limit" else "requires the declared normal-limit assumptions",
         fo_convention = source_inference$fo_convention,
         cs_components = if (mode == "cs") result$cs_details else NULL,
         covariance_semantics = if (mode == "cs") "marginal first-order variance bounds only; cross-estimand entries unavailable" else
           if (mode == "exact") "complete first-order covariance, not finite-sample exact variance" else "omission covariance; not a general upper bound",
         source_target_independent = TRUE,
         independence_applies_to = "source leading vector and primitive target release; transported means share eta with released outcomes"))
}

# Compact multi-origin inference for one unchanged point/release. target_specs
# are named lists of arguments to target_release(), not unchecked matrices
# passed to the kernel. source_map/target_map select those named inputs in
# mode x regime order. Every new source and target is validated locally once.
# Masks selecting an origin's released information belong in target_specs;
# the statistical formula is always the same kernel as infer_effects().
#
# principal_block_fallback reproduces separate estimand-specific evaluations
# when a supplied whole matrix fails. It never repairs that matrix. The first
# error remains in messages even if some estimands have usable submatrices.
infer_effects_batch <- function(estimate, source_inferences, target_specs,
                                source_map, target_map,
                                modes = c(fo = "fo", po = "po", cs = "cs", true = "exact"),
                                g = identity, dg = NULL,
                                domain = function(x) is.finite(x),
                                cs_components = NULL, principal_block_fallback = FALSE) {
  .maic_effect_validate_estimate(estimate)
  named_list <- function(x) is.list(x) && length(x) && .maic_effect_names(names(x))
  if (!named_list(source_inferences) || !named_list(target_specs))
    stop("source_inferences and target_specs must be nonempty named lists.", call. = FALSE)
  if (!is.character(modes) || !length(modes) || !.maic_effect_names(names(modes)) ||
      anyNA(modes) || any(!modes %in% c("fo", "po", "cs", "exact")))
    stop("modes must explicitly map distinct labels to fo, po, cs or exact.", call. = FALSE)
  if (!is.matrix(source_map) || !is.character(source_map) || anyNA(source_map) ||
      !identical(rownames(source_map), names(modes)) || !.maic_effect_names(colnames(source_map)) ||
      any(!source_map %in% names(source_inferences)) ||
      !is.matrix(target_map) || !is.character(target_map) || anyNA(target_map) ||
      !identical(dimnames(target_map), dimnames(source_map)) ||
      !identical(dim(target_map), dim(source_map)) || any(!target_map %in% names(target_specs)))
    stop("source_map/target_map must align mode/regime dimensions and name existing inputs.", call. = FALSE)
  if (!is.logical(principal_block_fallback) || length(principal_block_fallback) != 1L || is.na(principal_block_fallback))
    stop("principal_block_fallback must be one logical value.", call. = FALSE)
  if (!"cs" %in% modes && !is.null(cs_components))
    stop("cs_components require a cs mode.", call. = FALSE)
  allowed <- names(formals(target_release))
  for (spec in target_specs) if (!named_list(spec) || any(!names(spec) %in% allowed))
    stop("Every target specification must name arguments of target_release().", call. = FALSE)
  primitive_names <- c("eta", "n_target", "mu0", "mu2")
  first <- target_specs[[1L]]
  base <- do.call(target_release, first[intersect(names(first), primitive_names)])
  primitive <- function(s) list(eta = s$eta, n_target = s$n_target,
    mu0 = if (is.null(s$mu0)) NULL else unname(s$mu0), mu2 = if (is.null(s$mu2)) NULL else unname(s$mu2))
  reference_primitive <- primitive(base)
  for (spec in target_specs) if (!isTRUE(all.equal(primitive(spec), reference_primitive, tolerance = 0, check.attributes = TRUE)))
    stop("All batch target specifications must have identical eta, sample size and point-release means.", call. = FALSE)
  point <- .maic_effect_point_context(estimate, base, g, dg, domain)
  cs_inputs <- .maic_cs_inputs(cs_components, point$quantities, base$n_target)
  catch <- function(expr) tryCatch(expr, error = function(e) e)
  sources <- lapply(source_inferences, function(s) catch({
    context <- .maic_effect_source_context(estimate, s)
    if (!identical(s$eta, base$eta)) stop("target eta differs from the release used for source calibration.", call. = FALSE)
    context
  }))
  targets <- lapply(target_specs, function(spec) catch(
    .maic_effect_target_context(do.call(target_release, spec), validated = TRUE)))
  source_modes <- new.env(parent = emptyenv()); fallback_targets <- new.env(parent = emptyenv())
  dn <- list(point$quantities, names(modes), colnames(source_map))
  dims <- lengths(dn)
  variance <- array(NA_real_, dims, dimnames = dn)
  source_variance <- target_variance <- variance
  status <- array("covariance_error", dims, dimnames = dn)
  messages <- matrix("", nrow(source_map), ncol(source_map), dimnames = dimnames(source_map))
  n_fallback <- 0L
  for (regime in colnames(source_map)) for (label in names(modes)) {
    mode <- modes[[label]]; sn <- source_map[label, regime]; tn <- target_map[label, regime]
    skey <- paste(sn, mode, sep = "/")
    if (exists(skey, source_modes, inherits = FALSE)) src <- get(skey, source_modes) else {
      src <- catch({
        if (inherits(sources[[sn]], "error")) stop(sources[[sn]])
        .maic_effect_source_mode(sources[[sn]], point$eta_names, mode)
      })
      assign(skey, src, source_modes)
    }
    evaluate <- function(tc) {
      if (inherits(tc, "error")) stop(tc)
      if (inherits(src, "error")) stop(src)
      .maic_effect_kernel(point, src, tc, mode, cs_inputs, joint = FALSE)
    }
    value <- catch(evaluate(targets[[tn]]))
    if (!inherits(value, "error")) {
      variance[, label, regime] <- value$variance
      source_variance[, label, regime] <- value$source_variance
      target_variance[, label, regime] <- value$target_variance
      status[, label, regime] <- value$inference_status
      next
    }
    messages[label, regime] <- conditionMessage(value)
    if (!principal_block_fallback || inherits(src, "error")) next
    for (quantity in point$quantities) {
      needed <- if (mode %in% c("fo", "po")) character() else point$eta_names
      if (quantity == "theta_U") needed <- c(needed, "mu0")
      if (quantity == "theta_A") needed <- c(needed, "mu0", "mu2")
      spec <- target_specs[[tn]]; Sigma <- spec$covariance
      subnames <- intersect(needed, rownames(Sigma))
      sub <- if (length(subnames)) Sigma[subnames, subnames, drop = FALSE] else
        matrix(NA_real_, 1L, 1L, dimnames = list("mu0", "mu0"))
      tkey <- paste(tn, if (!length(subnames)) "empty_loading_sentinel" else
        paste(subnames, collapse = ","), sep = "/")
      if (exists(tkey, fallback_targets, inherits = FALSE)) tc <- get(tkey, fallback_targets) else {
        spec$covariance <- sub
        tc <- catch(.maic_effect_target_context(do.call(target_release, spec), validated = TRUE))
        assign(tkey, tc, fallback_targets); n_fallback <- n_fallback + 1L
      }
      value <- catch(evaluate(tc))
      if (!inherits(value, "error")) {
        variance[quantity, label, regime] <- value$variance[quantity]
        source_variance[quantity, label, regime] <- value$source_variance[quantity]
        target_variance[quantity, label, regime] <- value$target_variance[quantity]
        status[quantity, label, regime] <- value$inference_status[quantity]
      }
    }
  }
  list(variance = variance, source_variance = source_variance, target_variance = target_variance,
       inference_status = status, messages = messages, estimates = point$values,
       point_status = point$point_status, modes = modes,
       diagnostics = list(source_contexts = length(sources), target_contexts = length(targets),
         fallback_target_contexts = n_fallback, point_contexts = 1L,
         covariance_scale = "estimator", covariance_tolerance = 1e-10))
}
