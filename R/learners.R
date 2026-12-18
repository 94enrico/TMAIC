# Generic, replaceable arm-training callbacks. Source has no package or RNG effects.
# All predictions are outcome-scale means. A learner never selects an inference route.
# Linear fitting uses exact 1/pi; preprocessing/tuning belongs in fit_fun.

.learner_training <- function(train) {
  if (!is.list(train) || !is.matrix(train$X) || !is.numeric(train$X) ||
      nrow(train$X) < 1L || any(!is.finite(train$X)))
    stop("The learner needs a nonempty, finite numeric training X matrix.")
  n <- nrow(train$X)
  if (ncol(train$X) && (is.null(colnames(train$X)) || anyNA(colnames(train$X)) ||
      any(!nzchar(colnames(train$X))) || anyDuplicated(colnames(train$X))))
    stop("Training X needs unique, nonempty predictor names.")
  if (!is.numeric(train$Y) || !is.null(dim(train$Y)) || length(train$Y) != n ||
      any(!is.finite(train$Y))) stop("Training Y must be a finite numeric vector.")
  if (!is.numeric(train$pi) || !is.null(dim(train$pi)) || length(train$pi) != n ||
      any(!is.finite(train$pi)) || any(train$pi <= 0 | train$pi >= 1))
    stop("Training pi must contain the exact positive arm margins in (0,1).")
  invisible(TRUE)
}

.learner_prediction <- function(model, new_X) {
  if (!is.matrix(new_X) || !is.numeric(new_X) || any(!is.finite(new_X)) ||
      !identical(colnames(new_X), model$predictor_names))
    stop("Prediction columns must match the fitted model and be finite numeric covariates.")
  invisible(TRUE)
}

.learner_integer <- function(x, name, lower = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x != floor(x) ||
      x < lower || x > .Machine$integer.max)
    stop(paste(name, "must be a finite integer at least", lower), call. = FALSE)
  as.integer(x)
}

.learner_weights <- function(train, weighting) {
  w <- if (identical(weighting, "inverse_pi")) 1 / train$pi else rep(1, nrow(train$X))
  if (any(!is.finite(w))) stop("Inverse marginal fitting weights are not finite.")
  w
}

.learner_linear_fit <- function(train, qr_tolerance = 1e-10) {
  .learner_training(train)
  # sum I_x/pi_x * Z * (Y - Z gamma) = 0, with Z = (1, X).
  Z <- cbind(`(Intercept)` = 1, train$X)
  w <- .learner_weights(train, "inverse_pi")
  fitted <- stats::lm.wfit(Z, train$Y, w = w, tol = qr_tolerance, singular.ok = FALSE)
  if (any(!is.finite(fitted$coefficients))) stop("Nonfinite linear-model coefficients.")
  list(coefficients = fitted$coefficients, predictor_names = colnames(train$X),
       rank = fitted$rank, qr_tolerance = qr_tolerance,
       score = drop(crossprod(Z, w * fitted$residuals)) / nrow(Z),
       weighting = "inverse_pi", training_row_id = train$row_id)
}

.learner_linear_predict <- function(model, new_X) {
  .learner_prediction(model, new_X)
  # No truncation, including for binary outcomes and predictions outside [0,1].
  drop(cbind(`(Intercept)` = 1, new_X) %*% model$coefficients)
}

# Ranger factory with an explicit outcome type and external positive seed.
# Binary Y must be numeric 0/1; predictions are Pr(Y=1 | X), never classes.
# Exact 'inverse_pi' weights are ranger case.weights: they change training-row
# sampling probabilities, not the WLS score. Default sampling is unweighted.
# num_threads controls both fitting and prediction; default 1 avoids nesting.
# The fixed seed is passed to each training fit. Fold labels are supplied only
# to the one crossfit_augmentation orchestrator, never drawn/repaired here.
make_random_forest_learner <- function(outcome_type, seed, num_trees = 500L,
                                        mtry = NULL, min_node_size = NULL,
                                        sample_fraction = 1, replace = TRUE,
                                        max_depth = NULL, splitrule = NULL,
                                        num_threads = 1L,
                                        weighting = c("none", "inverse_pi")) {
  outcome_type <- match.arg(outcome_type, c("continuous", "binary"))
  seed <- .learner_integer(seed, "seed")
  num_trees <- .learner_integer(num_trees, "num_trees")
  num_threads <- .learner_integer(num_threads, "num_threads")
  if (!is.null(mtry)) mtry <- .learner_integer(mtry, "mtry")
  if (!is.null(min_node_size)) min_node_size <- .learner_integer(min_node_size, "min_node_size")
  if (!is.null(max_depth)) max_depth <- .learner_integer(max_depth, "max_depth")
  if (!is.numeric(sample_fraction) || length(sample_fraction) != 1L ||
      !is.finite(sample_fraction) || sample_fraction <= 0 || sample_fraction > 1)
    stop("sample_fraction must be in (0,1].")
  if (!is.logical(replace) || length(replace) != 1L || is.na(replace)) stop("replace must be TRUE or FALSE.")
  if (!is.null(splitrule) && (!is.character(splitrule) || length(splitrule) != 1L ||
      is.na(splitrule) || !nzchar(splitrule))) stop("splitrule must be NULL or a ranger split-rule name.")
  weighting <- match.arg(weighting)
  force(sample_fraction); force(replace); force(splitrule)
  fit_fun <- function(train) {
    if (!requireNamespace("ranger", quietly = TRUE)) stop("Package 'ranger' is required for this random forest learner.")
    .learner_training(train)
    if (nrow(train$X) < 2L || ncol(train$X) < 1L)
      stop("Random forest needs at least two training rows and one predictor.")
    if (!is.null(mtry) && mtry > ncol(train$X)) stop("mtry exceeds the number of training predictors.")
    binary <- identical(outcome_type, "binary")
    if (binary && (any(!train$Y %in% c(0, 1)) || length(unique(train$Y)) < 2L))
      stop("Binary random forest training outcomes must be 0/1 and contain both classes.")
    response <- if (binary) factor(train$Y, levels = c(0, 1)) else unname(train$Y)
    warnings <- character()
    fitted <- withCallingHandlers(ranger::ranger(
      x = as.data.frame(train$X), y = response, probability = binary,
      num.trees = num_trees, mtry = mtry, min.node.size = min_node_size,
      sample.fraction = sample_fraction, replace = replace, max.depth = max_depth,
      splitrule = splitrule, case.weights = .learner_weights(train, weighting),
      seed = seed, num.threads = num_threads, write.forest = TRUE,
      keep.inbag = FALSE, oob.error = FALSE, importance = "none", verbose = FALSE,
      na.action = "na.fail"),
      warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
    if (is.null(fitted$forest)) stop("ranger did not return a fitted forest.")
    list(fit = fitted, predictor_names = colnames(train$X), outcome_type = outcome_type,
         seed = seed, num_threads = num_threads, weighting = weighting,
         training_row_id = train$row_id,
         diagnostics = list(backend_version = as.character(numeric_version(getNamespaceVersion(loadNamespace("ranger")))),
                            warnings = unique(warnings), num_trees = num_trees,
                            mtry = fitted$mtry, min_node_size = fitted$min.node.size,
                            sample_fraction = sample_fraction, replace = replace,
                            max_depth = max_depth, splitrule = fitted$splitrule))
  }
  predict_fun <- function(model, new_X) {
    .learner_prediction(model, new_X)
    prediction <- stats::predict(model$fit, data = as.data.frame(new_X), type = "response",
                                 num.threads = model$num_threads, verbose = FALSE)$predictions
    if (identical(model$outcome_type, "binary")) {
      if (!is.matrix(prediction) || !"1" %in% colnames(prediction))
        stop("Probability forest did not return the outcome-1 probability column.")
      prediction <- prediction[, "1"]
      if (any(!is.finite(prediction)) || any(prediction < 0 | prediction > 1))
        stop("Random forest returned invalid outcome probabilities.")
    }
    if (!is.numeric(prediction) || length(prediction) != nrow(new_X) || any(!is.finite(prediction)))
      stop("Random forest returned invalid outcome-scale means.")
    as.numeric(prediction)
  }
  list(fit_fun = fit_fun, predict_fun = predict_fun,
       learner = "random_forest", weighting = weighting)
}

# Custom example: no registry, class, or estimator changes are needed.
# custom <- list(fit_fun = function(train) list(mu = mean(train$Y)),
#                predict_fun = function(model, new_X) rep(model$mu, nrow(new_X)))
# a <- crossfit_augmentation(X, Y, A, pi, folds, custom$fit_fun,
#                            custom$predict_fun)
