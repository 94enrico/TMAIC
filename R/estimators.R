# Two source arms and Hajek normalization (two ratios).
# Weights are fitted separately before forming treatment-specific estimates.
.maic_source_inputs <- function(fit, Y, A, design) {
  if (!is.list(fit) || is.null(fit$row_id) || is.null(fit$n_source))
    stop("fit must be a result of maic_calibrate().", call. = FALSE)
  ids <- .maic_ids(fit$row_id, fit$n_source)
  Y <- .maic_vector(Y, ids, "Y")
  .maic_vector(A, ids, "A", numeric = FALSE)
  A <- setNames(as.character(A), ids)
  if (any(!A %in% c("1", "2"))) stop("A labels must be source arms 1 and 2.", call. = FALSE)
  if (!is.list(design) || !identical(design$row_id, ids))
    stop("design rows do not align with the calibration fit.", call. = FALSE)
  .maic_matrix(design$pi, ids, c("1", "2"), "design$pi")
  if (any(design$pi <= 0 | design$pi >= 1) ||
      any(abs(rowSums(design$pi) - 1) > 1e-12))
    stop("design$pi has invalid exact margins.", call. = FALSE)
  if (isTRUE(fit$success)) {
    .maic_vector(fit$r, ids, "fit$r")
    if (any(fit$r <= 0) || abs(mean(fit$r) - 1) > 1e-10)
      stop("fit weights must be positive calibrated density ratios with mean one.", call. = FALSE)
    .maic_matrix(fit$H, ids, c("(Intercept)", names(fit$eta)), "fit$H")
  }
  list(Y = Y, A = A)
}

.maic_prepare_augmentation <- function(augmentation, ids) {
  n <- length(ids)
  augmentation_status <- "ok"
  if (is.null(augmentation)) {
    aug <- matrix(0, n, 2L, dimnames = list(ids, c("1", "2")))
  } else if (is.list(augmentation)) {
    if (!identical(augmentation$row_id, ids))
      stop("augmentation rows do not align with fit.", call. = FALSE)
    if (!isTRUE(augmentation$success)) {
      augmentation_status <- "augmentation_failed"
      aug <- matrix(NA_real_, n, 2L, dimnames = list(ids, c("1", "2")))
    } else aug <- .maic_matrix(augmentation$predictions, ids, c("1", "2"), "predictions")
  } else aug <- .maic_matrix(augmentation, ids, c("1", "2"), "augmentation")
  list(predictions = aug, status = augmentation_status)
}

maic_estimate <- function(fit, Y, A, design, augmentation = NULL) {
  checked <- .maic_source_inputs(fit, Y, A, design)
  Y <- checked$Y
  A <- checked$A
  ids <- fit$row_id
  n <- fit$n_source
  method <- if (is.null(augmentation)) "MAIC_Hajek" else "TMAIC_Hajek"
  prepared <- .maic_prepare_augmentation(augmentation, ids)
  aug <- prepared$predictions
  augmentation_status <- prepared$status
  nu <- N <- D <- alpha <- setNames(rep(NA_real_, 2L), c("nu1", "nu2"))
  status <- setNames(rep("ok", 2L), names(nu))
  if (!isTRUE(fit$success)) status[] <- "calibration_failed"
  else if (augmentation_status != "ok") status[] <- augmentation_status
  else {
    r <- fit$r
    for (j in 1:2) {
      w <- r * (A == as.character(j)) / design$pi[, j]
      N[j] <- mean(w * (Y - aug[, j]))
      D[j] <- mean(w)
      alpha[j] <- mean(r * aug[, j])
      if (!all(is.finite(c(N[j], D[j], alpha[j])))) status[j] <- "nonfinite_components"
      else if (D[j] == 0) status[j] <- "empty_arm"
      else {
        nu[j] <- N[j] / D[j] + alpha[j] / mean(r)
        if (!is.finite(nu[j])) {
          nu[j] <- NA_real_
          status[j] <- "nonfinite_estimate"
        }
      }
    }
  }
  # Undefined denominators are retained as NA + status. We deliberately do not
  # replace these with the paper's arbitrary bounded extension on a vanishing
  # event; every such event remains visible to future simulation summaries.
  list(estimate = nu, point_status = status, success = all(status == "ok"),
       method = method, normalization = "hajek", fit = fit, Y = Y, A = A, design = design,
       augmentation = aug, n_source = n, row_id = ids,
       diagnostics = list(N = N, D = D, alpha = alpha,
                          denominator_convention = "NA and explicit status if zero; no threshold/clipping"))
}

# Both competitors use the published combined arm weights once and preserve
# the unrestricted arm-ratio convention for the finite-sample point and FO.
.maic_competitor_estimate <- function(fit, Y, A, design, method) {
  if (!is.list(fit) || !identical(fit$method, method))
    stop(paste("fit must come from the", method, "weight fitter."), call. = FALSE)
  ids <- .maic_ids(fit$row_id, fit$n_source)
  Y <- .maic_vector(Y, ids, "Y")
  A <- .maic_competitor_design(A, design, ids)
  if (!identical(A, fit$A) || !identical(design$pi, fit$pi))
    stop("Weight fit A/pi are stale or misaligned.", call. = FALSE)
  nu <- N <- D <- setNames(rep(NA_real_, 2L), c("nu1", "nu2"))
  status <- setNames(rep("weight_fit_failed", 2L), names(nu))
  if (isTRUE(fit$success)) {
    W <- .maic_matrix(fit$arm_weights, ids, c("1", "2"), "arm_weights")
    if (any(W <= 0)) stop("Competitor weights must be strictly positive.", call. = FALSE)
    for (j in 1:2) {
      w <- W[, j] * (A == as.character(j))
      N[j] <- mean(w * Y); D[j] <- mean(w)
      status[j] <- if (!all(is.finite(c(N[j], D[j])))) "nonfinite_components" else
        if (D[j] == 0) "empty_arm" else "ok"
      if (status[j] == "ok") {
        nu[j] <- N[j] / D[j]
        if (!is.finite(nu[j])) { nu[j] <- NA_real_; status[j] <- "nonfinite_estimate" }
      }
    }
  }
  list(estimate = nu, point_status = status, success = all(status == "ok"),
       method = method, fit = fit, Y = Y, A = A, design = design,
       n_source = fit$n_source, row_id = ids,
       diagnostics = list(N = N, D = D,
         weight_convention = "Combined arm weights, no additional inverse exact pi",
         denominator_convention = "Unrestricted arm ratio; Chen intercept constraints make D=1 at fit"))
}

chen_estimate <- function(fit, Y, A, design) {
  .maic_competitor_estimate(fit, Y, A, design, "Chen")
}

remiro_azocar_estimate <- function(fit, Y, A, design) {
  .maic_competitor_estimate(fit, Y, A, design, "Remiro_Azocar")
}
