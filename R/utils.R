# Small input contracts. No randomization algorithms or runtime side effects.
.maic_ids <- function(ids, n) {
  if (n < 1L || !is.character(ids) || length(ids) != n || anyNA(ids) ||
      any(!nzchar(ids)) || anyDuplicated(ids))
    stop("row_id must contain unique, nonempty character labels.", call. = FALSE)
  ids
}

.maic_vector <- function(x, ids, label, numeric = TRUE) {
  if (!is.atomic(x) || !is.null(dim(x)) || length(x) != length(ids) ||
      !identical(names(x), ids) || anyNA(x) ||
      (numeric && (!is.numeric(x) || any(!is.finite(x)))))
    stop(paste(label, "must be a finite vector named in row_id order."), call. = FALSE)
  x
}

.maic_matrix <- function(x, ids, columns, label) {
  if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x)) ||
      !identical(dim(x), c(length(ids), length(columns))) ||
      !identical(rownames(x), ids) || !identical(colnames(x), columns))
    stop(paste(label, "must be a finite numeric matrix with aligned row/column labels."),
         call. = FALSE)
  x
}

# Relative 1e-10 tolerance accommodates floating point eigensolvers; no jitter,
# eigenvalue truncation, pseudoinverse, or projection is performed.
.maic_psd <- function(x, labels, label, tolerance = 1e-10) {
  if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x)) ||
      !identical(dim(x), rep(length(labels), 2L)) ||
      !identical(rownames(x), labels) || !identical(colnames(x), labels))
    stop(paste(label, "has invalid dimensions, labels/order, or entries."), call. = FALSE)
  scale <- max(1, max(abs(x)))
  if (max(abs(x - t(x))) > tolerance * scale)
    stop(paste(label, "must be symmetric."), call. = FALSE)
  minimum <- min(eigen((x + t(x)) / 2, symmetric = TRUE, only.values = TRUE)$values)
  if (minimum < -tolerance * scale)
    stop(paste(label, "is substantially indefinite."), call. = FALSE)
  list(min_eigenvalue = minimum, relative_tolerance = tolerance,
       absolute_tolerance = tolerance * scale, adjusted = FALSE)
}

# pi are exact individual marginal probabilities, not observed proportions or
# history-conditional probabilities. One Delta coordinate per ordered stratum:
# (n_arm1(g) - pi_1(g)*n(g))/sqrt(n_source).
# CAR requires the conditional imbalance law and a known/consistent V_Delta.
# Universal inference requires the estimator-specific residual condition stated
# at maic_source_inference() or maic_source_inference_ht(). Neither a successful
# learner nor a PSD covariance establishes these population or CLT conditions.
maic_design <- function(pi, G = NULL, route, strata = NULL,
                        V_Delta = NULL, V_Delta_provenance = NULL,
                        limiting_law = "not_asserted") {
  if (!is.matrix(pi)) stop("pi must be a matrix.", call. = FALSE)
  row_id <- .maic_ids(rownames(pi), nrow(pi))
  pi <- .maic_matrix(pi, row_id, c("1", "2"), "pi")
  if (any(pi <= 0 | pi >= 1) || any(abs(rowSums(pi) - 1) > 1e-12))
    stop("pi requires positive two-arm exact margins summing to one.", call. = FALSE)
  if (length(route) != 1L || !route %in% c("universal", "car"))
    stop("Choose an explicit route: 'universal' or 'car'.", call. = FALSE)
  if (!is.character(limiting_law) || length(limiting_law) != 1L || is.na(limiting_law) ||
      !limiting_law %in% c("not_asserted", "gaussian", "non_gaussian"))
    stop("limiting_law must be not_asserted, gaussian, or non_gaussian.", call. = FALSE)
  pi_g <- NULL
  if (!is.null(G)) {
    .maic_vector(G, row_id, "G", numeric = FALSE)
    G <- setNames(as.character(G), row_id)
    if (any(!nzchar(G)) || !is.character(strata) || !length(strata) ||
        anyNA(strata) || any(!nzchar(strata)) || anyDuplicated(strata) ||
        !all(G %in% strata))
      stop("strata must explicitly order all retained G labels.", call. = FALSE)
    pi_g <- matrix(NA_real_, 2L, length(strata), dimnames = list(c("1", "2"), strata))
    for (g in strata) {
      ix <- which(G == g)
      if (length(ix)) {
        pi_g[, g] <- pi[ix[1L], ]
        if (any(abs(sweep(pi[ix, , drop = FALSE], 2, pi_g[, g], "-")) > 1e-12))
          stop("The main requires exact pi constant within each supplied G stratum.", call. = FALSE)
      }
    }
  } else if (!is.null(strata)) {
    stop("strata cannot be supplied without individual G.", call. = FALSE)
  }
  vd_diagnostics <- NULL
  if (!is.null(V_Delta)) {
    if (is.null(G)) stop("V_Delta requires G and ordered strata.", call. = FALSE)
    if (!is.character(V_Delta_provenance) || length(V_Delta_provenance) != 1L ||
        is.na(V_Delta_provenance) || !nzchar(V_Delta_provenance))
      stop("Supply V_Delta_provenance (known law or external consistent estimate).", call. = FALSE)
    vd_diagnostics <- .maic_psd(V_Delta, strata, "V_Delta")
  }
  list(pi = pi, G = G, row_id = row_id, strata = strata, pi_g = pi_g,
       route = route, V_Delta = V_Delta, limiting_law = limiting_law,
       V_Delta_provenance = V_Delta_provenance,
       V_Delta_scale = "limit covariance of arm-1 count imbalance / sqrt(n_source)",
       diagnostics = list(V_Delta = vd_diagnostics, min_pi = min(pi)))
}
