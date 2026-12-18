# Fitted augmentation: weighted linear working models and external iid folds.
# Generic fitting is delegated to learners.R; no calibrated weights enter this API.
# A successful fit does not certify consistency, the required envelopes, or universality.

.augmentation_inputs <- function(X, Y, A, pi) {
  if (!is.matrix(X) || !is.numeric(X) || nrow(X) < 1L || any(!is.finite(X))) {
    stop("X must be a finite numeric matrix of prespecified covariates.", call. = FALSE)
  }
  n <- nrow(X)
  row_id <- .maic_ids(rownames(X), n)
  arms <- colnames(pi)
  if (ncol(X) && (is.null(colnames(X)) || anyNA(colnames(X)) ||
      any(!nzchar(colnames(X))) || anyDuplicated(colnames(X)))) {
    stop("X must have unique, nonempty predictor column names.", call. = FALSE)
  }
  if (!is.character(arms) || length(arms) != 2L || anyNA(arms) ||
      any(!nzchar(arms)) || anyDuplicated(arms)) {
    stop("arms must contain two distinct character labels in their intended order.", call. = FALSE)
  }
  if (!is.numeric(Y) || !is.null(dim(Y)) || length(Y) != n || any(!is.finite(Y)) ||
      !identical(names(Y), row_id)) {
    stop("Y must be a finite numeric vector named exactly by row_id.", call. = FALSE)
  }
  if (!is.atomic(A) || !is.null(dim(A)) || length(A) != n || anyNA(A) ||
      !identical(names(A), row_id) || any(!as.character(A) %in% arms)) {
    stop("A must contain only the specified arms and be named exactly by row_id.", call. = FALSE)
  }
  if (!is.matrix(pi) || !is.numeric(pi) || !identical(dim(pi), c(n, 2L)) ||
      !identical(rownames(pi), row_id) || !identical(colnames(pi), arms) ||
      any(!is.finite(pi)) || any(pi <= 0 | pi >= 1) ||
      any(abs(rowSums(pi) - 1) > 1e-12)) {
    stop("pi must be an aligned n x 2 matrix of exact positive marginal probabilities summing to one.",
         call. = FALSE)
  }
  list(X = X, Y = Y, A = as.character(A), pi = pi,
       row_id = row_id, arms = arms, n = n)
}

# Record externally generated individual iid fold labels, without drawing or repairing them.
#
# K must be fixed and labels iid with probabilities q, independently of source
# rows, design and assignment. Alignment and ranges are checked; independence
# cannot be inferred from one observed vector. Balanced permutations and whole-block folds
# do not satisfy this contract. Empty validation folds are retained and skipped.
external_folds <- function(fold_id, row_id, K, probabilities = rep(1 / K, K),
                           provenance) {
  row_id <- .maic_ids(row_id, length(fold_id))
  if (!is.numeric(K) || length(K) != 1L || !is.finite(K) || K < 2 ||
      K != floor(K) || K > .Machine$integer.max) {
    stop("K must be a fixed integer of at least two.", call. = FALSE)
  }
  if (!is.numeric(fold_id) || !is.null(dim(fold_id)) || !length(fold_id) ||
      any(!is.finite(fold_id)) || any(fold_id != floor(fold_id)) ||
      any(fold_id < 1 | fold_id > K)) {
    stop("fold_id must contain the external integer labels in 1:K.", call. = FALSE)
  }
  if (!is.null(names(fold_id)) && !identical(names(fold_id), row_id)) {
    stop("Named fold_id must match row_id exactly, in order.", call. = FALSE)
  }
  if (!is.numeric(probabilities) || length(probabilities) != K ||
      any(!is.finite(probabilities)) || any(probabilities <= 0) ||
      abs(sum(probabilities) - 1) > 1e-12) {
    stop("probabilities must be K positive iid label probabilities summing to one.", call. = FALSE)
  }
  if (!is.character(provenance) || length(provenance) != 1L ||
      is.na(provenance) || !nzchar(provenance)) {
    stop("External fold provenance must be one nonempty string.", call. = FALSE)
  }
  list(fold_id = setNames(as.integer(fold_id), row_id), row_id = row_id,
       K = as.integer(K), probabilities = as.numeric(probabilities),
       provenance = provenance,
       split_unit = "individual", scheme = "external_iid")
}

.augmentation_validate_folds <- function(folds, row_id) {
  if (!is.list(folds) || !identical(folds$row_id, row_id) ||
      !identical(folds$split_unit, "individual") ||
      !identical(folds$scheme, "external_iid")) {
    stop("folds must be an external_folds() plan aligned with row_id.", call. = FALSE)
  }
  external_folds(folds$fold_id, folds$row_id, folds$K, folds$probabilities,
                 folds$provenance)
}

.augmentation_failure <- function(data, regime, status, message, diagnostics) {
  list(success = FALSE, status = status, message = message, regime = regime,
       predictions = matrix(NA_real_, data$n, 2L,
                            dimnames = list(data$row_id, data$arms)),
       row_id = data$row_id, arms = data$arms, diagnostics = diagnostics)
}

.augmentation_fit_predict <- function(data, training, validation, arm_index,
                                      fit_fun, predict_fun) {
  # Deliberately construct a new arm-only training object. No validation X/Y,
  # full-sample summaries or calibrated weights are supplied to fit_fun.
  train <- list(X = data$X[training, , drop = FALSE], Y = data$Y[training],
                pi = data$pi[training, arm_index], row_id = data$row_id[training],
                arm = data$arms[arm_index])
  fit_attempt <- tryCatch(list(ok = TRUE, model = fit_fun(train)),
                          error = function(e) list(ok = FALSE, message = conditionMessage(e)))
  if (!isTRUE(fit_attempt$ok)) {
    return(list(ok = FALSE, status = "learner_fit_failed", message = fit_attempt$message))
  }
  model <- fit_attempt$model
  if (is.list(model) && identical(model$success, FALSE)) {
    message <- if (is.character(model$message) && length(model$message) == 1L) {
      model$message
    } else "The learner returned success = FALSE."
    return(list(ok = FALSE, status = "learner_fit_failed", message = message))
  }
  # Validation covariates become available only after fitting has returned.
  pred_attempt <- tryCatch(
    list(ok = TRUE, predictions = predict_fun(model, data$X[validation, , drop = FALSE])),
    error = function(e) list(ok = FALSE, message = conditionMessage(e)))
  if (!isTRUE(pred_attempt$ok)) {
    return(list(ok = FALSE, status = "learner_prediction_failed", message = pred_attempt$message))
  }
  pred <- pred_attempt$predictions
  if (!is.numeric(pred) || !is.null(dim(pred)) || length(pred) != sum(validation) ||
      any(!is.finite(pred)) || (!is.null(names(pred)) &&
      !identical(names(pred), data$row_id[validation]))) {
    return(list(ok = FALSE, status = "learner_prediction_failed",
                message = "The learner must return finite predictions in validation row order (with matching names if named)."))
  }
  list(ok = TRUE, model = model, predictions = as.numeric(pred))
}

# Cross-fit two augmentations using a fixed external iid individual fold plan.
#
# fit_fun(train) receives ONLY list(X, Y, pi, row_id, arm) for the training arm.
# predict_fun(model, new_X) is called separately after fitting; new_X has only
# validation covariates. Preprocessing, tuning and any training-only calibration
# belong inside fit_fun. Independent target releases may be captured by a learner.
# An external learner must not capture validation data or full-sample weights
# in closures/global variables.
# This API restricts arguments, not the R environment, and cannot sandbox callbacks.
# No generic weight vector is accepted. X must contain genuine prespecified
# covariates, never full-sample fitted weights or full-sample preprocessing.
# Training-only calibration is subject to weighted consistency/envelopes.
# Empty validation folds are skipped; empty training arms or learner failures
# fail explicitly, with no redraw, split balancing, retry or full-sample refit.
crossfit_augmentation <- function(X, Y, A, pi, folds, fit_fun = NULL,
                                  predict_fun = NULL) {
  data <- .augmentation_inputs(X, Y, A, pi)
  row_id <- data$row_id; arms <- data$arms
  folds <- .augmentation_validate_folds(folds, row_id)
  built_in <- is.null(fit_fun) && is.null(predict_fun)
  if (built_in) {
    fit_fun <- .learner_linear_fit
    predict_fun <- .learner_linear_predict
  } else if (!is.function(fit_fun) || !is.function(predict_fun)) {
    stop("Supply fit_fun and predict_fun together for external callbacks.",
         call. = FALSE)
  }
  predictions <- matrix(NA_real_, data$n, 2L, dimnames = list(row_id, arms))
  fold_sizes <- tabulate(folds$fold_id, nbins = folds$K)
  diagnostics <- list(folds = folds, fold_sizes = fold_sizes,
                      learner = if (built_in) "linear_1_over_pi" else "external",
                      weight_scope = if (built_in) "exact_marginals_only" else "training_only_contract",
                      qr_tolerance = if (built_in) 1e-10 else NULL,
                      n_train = matrix(0L, folds$K, 2L,
                                       dimnames = list(as.character(seq_len(folds$K)), arms)))
  models <- vector("list", folds$K)
  for (k in seq_len(folds$K)) {
    validation <- folds$fold_id == k
    if (!any(validation)) next
    models[[k]] <- setNames(vector("list", 2L), arms)
    for (j in seq_along(arms)) {
      training <- !validation & data$A == arms[j]
      diagnostics$n_train[k, j] <- sum(training)
      if (!any(training)) {
        diagnostics$failed_fold <- k
        diagnostics$failed_arm <- arms[j]
        return(.augmentation_failure(data, "cross_fitted", "empty_training_arm",
                                      "An external fold leaves an empty source training arm.", diagnostics))
      }
      result <- .augmentation_fit_predict(data, training, validation, j, fit_fun, predict_fun)
      if (!result$ok) {
        diagnostics$failed_fold <- k
        diagnostics$failed_arm <- arms[j]
        return(.augmentation_failure(data, "cross_fitted", result$status, result$message, diagnostics))
      }
      predictions[validation, j] <- result$predictions
      models[[k]][[j]] <- result$model
    }
  }
  list(success = TRUE, status = "ok", message = "", regime = "cross_fitted",
       predictions = predictions, row_id = row_id, arms = arms, models = models,
       diagnostics = diagnostics)
}
