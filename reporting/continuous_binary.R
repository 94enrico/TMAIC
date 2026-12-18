# Studies 2 and 3. Source and target covariance matrices are on the
# root-n scale. Only the coordinates needed by each effect enter a projection.
.bilinear <- function(a, V, b = a) {
  if (any(!is.finite(a)) || any(!is.finite(b))) return(NA_real_)
  i <- which(a != 0)
  j <- which(b != 0)
  if (!length(i) || !length(j)) return(0)
  if (!identical(dim(V), c(length(a), length(b)))) return(NA_real_)
  as.numeric(crossprod(a[i], V[i, j, drop = FALSE] %*% b[j]))
}

.covariance_ok <- function(V, selected) {
  if (!length(selected)) return(TRUE)
  if (!is.matrix(V) || any(selected > nrow(V)) || nrow(V) != ncol(V)) return(FALSE)
  z <- V[selected, selected, drop = FALSE]
  if (any(!is.finite(z)) || any(diag(z) < 0) ||
      max(abs(z - t(z))) > 1e-10 * max(1, abs(z))) return(FALSE)
  ev <- eigen((z + t(z)) / 2, symmetric = TRUE, only.values = TRUE)$values
  min(ev) >= -1e-10 * max(1, abs(ev))
}

.effect <- function(m, target, estimand, n, binary) {
  anchored <- startsWith(estimand, "theta_A")
  logit <- endsWith(estimand, "_logit")
  a <- if (anchored) c(1, -1) else c(1, 0)
  b <- if (anchored) c(0, 0, -1, 1) else c(0, 0, -1, 0)
  i <- which(a != 0)
  j <- which(b != 0)
  state <- "ok"
  point <- NA_real_
  if (!isTRUE(all(m$point_status[i] == "ok")) || any(!is.finite(m$point[i]))) {
    state <- if (binary) "source_point_unavailable" else "point_unavailable"
  } else if (!isTRUE(all(target$point_status[j] == "ok")) ||
             any(!is.finite(target$point[j]))) {
    state <- if (binary) "target_point_unavailable" else "point_unavailable"
  } else {
    transported <- sum(a[i] * m$point[i])
    if (!binary) {
      point <- transported + sum(b[j] * target$point[j])
    } else {
      risk <- if (anchored) transported + target$point[["mu2"]] else transported
      mu0 <- target$point[["mu0"]]
      if (!logit) {
        point <- risk - mu0
      } else {
        # Test the reconstructed risk first, then the comparator risk.
        for (key in c(if (anchored) "r_A" else "nu1", "mu0")) {
          value <- if (key == "mu0") mu0 else risk
          reason <- if (!is.finite(value)) "nonfinite" else if (value == 0 || value == 1)
            "boundary" else if (value < 0 || value > 1) "outside" else "ok"
          if (reason != "ok") {
            state <- paste("logit", key, reason, sep = "_")
            break
          }
        }
        if (state == "ok") {
          point <- stats::qlogis(risk) - stats::qlogis(mu0)
          a <- a / (risk * (1 - risk))
          b[3L] <- -1 / (mu0 * (1 - mu0))
          if (anchored) b[4L] <- 1 / (risk * (1 - risk))
        }
      }
      if (state == "ok" && !is.finite(point)) state <- "point_nonfinite"
      if (state == "ok" && any(!is.finite(c(a, b)))) state <- "gradient_nonfinite"
    }
  }

  modes <- c("Full", "FO", "PO", "CS")
  status <- rep(state, length(modes))
  variance <- rep(NA_real_, length(modes))
  if (state == "ok") {
    D <- m$D[i, , drop = FALSE]
    u <- if (all(is.finite(D))) c(as.numeric(crossprod(a[i], D)), 0, 0) else
      c(NA_real_, NA_real_, 0, 0)
    Sigma <- target$Sigma_empirical
    S <- .bilinear(a, m$Omega)
    S0 <- .bilinear(a, m$Omega_fo)
    A <- .bilinear(b, Sigma)
    C <- .bilinear(u, Sigma)
    K <- .bilinear(b, Sigma, u)
    for (k in seq_along(modes)) {
      mode <- modes[k]
      src <- if (mode == "FO") m$fo_status else m$source_status
      V <- if (mode == "FO") m$Omega_fo else m$Omega
      used <- switch(mode, Full = c(S, A, C, K), FO = c(S0, A), PO = c(S, A), CS = c(S, A, C))
      # Continuous fits require joint success. Binary fits may supply one arm.
      if (!binary && (length(src) != 1L || !isTRUE(src == "ok"))) {
        status[k] <- "source_covariance_unavailable_joint"
      } else if (binary && (!isTRUE(all(src[i] == "ok")) || !.covariance_ok(V, i))) {
        status[k] <- "source_covariance_unavailable"
      } else if (any(is.na(used) & !is.nan(used))) {
        status[k] <- "covariance_missing"
      } else if (any(!is.finite(used))) {
        status[k] <- "covariance_nonfinite"
      } else if (binary) {
        blocks <- switch(mode, Full = list(which(b != 0 | u != 0)),
                         CS = list(j, which(u != 0)), list(j))
        if (!all(vapply(blocks, function(ix) .covariance_ok(Sigma, ix), logical(1)))) {
          status[k] <- "target_covariance_invalid"
        } else if (A < 0 || (mode %in% c("Full", "CS") && C < 0)) {
          status[k] <- "negative_covariance_component"
        }
      } else if (mode == "CS" && (A < 0 || C < 0)) {
        status[k] <- "negative_CS_component"
      }
      if (status[k] == "ok") {
        variance[k] <- switch(mode, Full = (S + A + C + 2 * K) / n, FO = (S0 + A) / n,
                              PO = (S + A) / n, CS = (S + (sqrt(A) + sqrt(C))^2) / n)
      }
    }
  }
  list(point = point, status_point = state, variance = variance, status = status)
}

.reduce_effects <- function(record, config, id, estimands, binary) {
  stopifnot(record$n == config$n, record$replication_id == id, record$seed == config$seed)
  if (binary) stopifnot(identical(record$profile, config$profile))
  rows <- expand.grid(estimand = estimands, scenario = if (binary) config$profile else names(record$targets),
                      method = names(record$allocations[[1L]]$methods),
                      allocation = names(record$allocations), id = id, n = config$n,
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  stopifnot(nrow(rows) == 40L)
  fits <- Map(function(a, m) record$allocations[[a]]$methods[[m]],
              rows$allocation, rows$method)
  effects <- lapply(seq_len(nrow(rows)), function(i) {
    target <- if (binary) record$targets$observed else record$targets[[rows$scenario[i]]]
    .effect(fits[[i]], target, rows$estimand[i], config$n, binary)
  })
  rows$point <- vapply(effects, "[[", numeric(1), "point")
  rows$status_point <- vapply(effects, "[[", character(1), "status_point")
  modes <- c("Full", "FO", "PO", "CS")
  for (k in seq_along(modes)) {
    rows[[modes[k]]] <- vapply(effects, function(e) e$variance[k], numeric(1))
    rows[[paste0("status_", modes[k])]] <- vapply(effects, function(e) e$status[k], character(1))
  }
  learners <- lapply(fits, function(x) x$diagnostics$learner)
  rows$learner_message <- vapply(learners, "[[", character(1), "message")
  for (arm in 1:2) {
    rows[[paste0("arm", arm)]] <- vapply(learners, function(x) {
      if (is.null(x$arm_status)) x$status else x$arm_status[arm]
    }, character(1))
    if (binary) {
      # Only GAM has separate inner and outer convergence checks.
      details <- lapply(learners, function(x) {
        if (!identical(x$fit$learner, "GAM")) return(NULL)
        fit <- x$fit$calls[[arm]]
        stopifnot(fit$arm == as.character(arm), fit$status == x$arm_status[arm])
        fit$diagnostics
      })
      rows[[paste0("inner", arm)]] <- vapply(details, function(x)
        if (is.null(x$converged)) NA else x$converged, logical(1))
      rows[[paste0("outer", arm)]] <- vapply(details, function(x)
        if (is.null(x$outer)) NA_character_ else x$outer, character(1))
    }
  }
  rows
}

# Keep point, paired and interval denominators separate. A failed interval
# does not remove a finite point estimate from its marginal distribution.
.summarize_effects <- function(data, population, binary) {
  groups <- split(seq_len(nrow(data)), data[c("n", "scenario", "allocation", "estimand")], drop = TRUE)
  z <- stats::qnorm(.975)
  by_group <- lapply(groups, function(index) {
    cell <- data[index, , drop = FALSE]
    estimand <- cell$estimand[1L]
    scenario <- cell$scenario[1L]
    truth <- if (binary) population$profiles[[scenario]]$truth[[estimand]] else population$truth[[estimand]]
    stopifnot(length(truth) == 1L, is.finite(truth))
    cell <- cell[order(cell$id), ]
    methods <- split(cell, cell$method, drop = TRUE)
    ref <- methods$MAIC
    oracle <- methods$TMAIC_oracle$point
    stopifnot(nrow(ref) > 0L, !anyDuplicated(ref$id), length(methods) == 5L)
    by_method <- lapply(methods, function(x) {
      stopifnot(identical(x$id, ref$id))
      valid <- is.finite(x$point)
      N <- sum(valid)
      common <- valid & is.finite(ref$point) & is.finite(oracle)
      v <- stats::var(x$point[common])
      paired <- if (is.finite(v) && v > 0) stats::var(ref$point[common]) / v else NA_real_
      marginal_sd <- stats::sd(x$point[valid])
      if (binary) {
        re <- paired
      } else {
        # Study 2 used the empirical SDs as printed to four decimal places.
        maic_sd <- stats::sd(ref$point[is.finite(ref$point)])
        printed <- .display(c(maic_sd, marginal_sd), 4)
        re <- if (all(is.finite(printed)) && printed[2] > 0) (printed[1] / printed[2])^2 else NA_real_
      }
      out <- x[1L, c("n", "scenario", "allocation", "method", "estimand")]
      out$truth <- truth
      out$N_processed <- nrow(x)
      out$N_point <- N
      out$Success <- 100 * N / nrow(x)
      out$bias <- if (N) mean(x$point[valid] - truth) else NA_real_
      out$SD <- marginal_sd
      out$N_common <- sum(common)
      out$RE_paired <- paired
      out$RE <- re
      if (binary) {
        out$N_domain <- sum(startsWith(x$status_point, "logit_"))
        out$N_reconstructed_risk_invalid <- sum(startsWith(x$status_point, "logit_r_A_"))
      }
      for (mode in c("Full", "FO", "PO", "CS")) {
        variance <- x[[mode]]
        use <- valid & x[[paste0("status_", mode)]] == "ok" & is.finite(variance) & variance > 0
        se <- rep(NA_real_, nrow(x))
        se[use] <- sqrt(variance[use])
        lower <- x$point - z * se
        upper <- x$point + z * se
        use <- use & is.finite(lower) & is.finite(upper)
        covered <- sum(lower[use] <= truth & upper[use] >= truth)
        nv <- sum(use)
        out[[paste0("N_valid_", mode)]] <- nv
        out[[paste0("N_covered_", mode)]] <- covered
        out[[mode]] <- if (nv) 100 * covered / nv else NA_real_
        if (mode == "Full") {
          sd_valid <- stats::sd(x$point[use])
          out$mean_SE_Full <- if (nv) mean(se[use]) else NA_real_
          out$SE_to_SD_pct_Full <- if (is.finite(sd_valid) && sd_valid > 0)
            100 * out$mean_SE_Full / sd_valid else NA_real_
        }
      }
      out
    })
    do.call(rbind, by_method)
  })
  do.call(rbind, by_group)
}

.display <- function(x, digits = 1L) {
  ok <- is.finite(x)
  x[ok] <- as.numeric(sprintf("%.*f", as.integer(digits), x[ok]))
  x
}

.evidence <- function(metric, values) {
  available <- values[is.finite(values)]
  count <- is.logical(values)
  data.frame(metric = metric, N_cells = length(available),
             count = if (count) sum(available) else NA_integer_,
             minimum = if (!count && length(available)) min(available) else NA_real_,
             maximum = if (!count && length(available)) max(available) else NA_real_)
}

# Each file contains a LaTeX table for source allocation 1:3. The supporting
# CSV retains both allocations and the numbers behind each printed percentage.
.paper_table <- function(x, population, scale, path) {
  binary <- scale != "continuous"
  fields <- c(if (binary) "Success", "RE", "Full", "FO", "PO", "CS")
  methods <- c(MAIC = "MAIC", TMAIC_oracle = "Oracle", TMAIC_OLS = "OLS",
               TMAIC_LOGISTIC = "Logistic", TMAIC_GAM = "GAM", TMAIC_RF = "RF")
  methods <- methods[names(methods) %in% x$method]
  title <- switch(scale, continuous = "Study 2. Continuous outcomes",
                  id = "Study 3. Risk difference", logit = "Study 3. Log odds ratio")
  label <- switch(scale, continuous = "sim03-coverage-re", id = "sim_binary_rd",
                  logit = "sim_binary_logor")
  span <- function(width, text) paste0("\\multicolumn{", width, "}{c}{", text, "}")
  line <- function(cells) paste0(paste(cells, collapse = " & "), " \\\\")
  width <- length(fields)
  blocks <- if (binary) 2L else 4L
  effects <- c("theta_A", "theta_U")
  if (binary) effects <- paste(effects, scale, sep = "_")
  x <- x[x$allocation == "1:3" & x$estimand %in% effects, ]
  stopifnot(nrow(x) > 0L)
  # Apply the width cap first. Long binary tables can still exceed the
  # text height, especially in a single-column manuscript.
  box <- switch(scale, continuous = "\\TmaicContinuousBox", id = "\\TmaicRiskBox",
                logit = "\\TmaicLogOddsBox")
  tex <- c("\\begin{table}[htbp]", "\\centering",
           paste0("\\caption{", title, ". Source allocation 1:3 and target allocation 1:1.}"),
           paste0("\\label{tab:", label, "}"),
           "\\renewcommand{\\baselinestretch}{1}\\small\\setlength{\\tabcolsep}{3pt}",
           paste0("\\ifdefined", box, "\\else\\newsavebox{", box, "}\\fi"),
           paste0("\\sbox{", box, "}{%"),
           "\\resizebox{\\linewidth}{!}{%",
           paste0("\\begin{tabular}{cl", strrep("r", width * blocks), "}"), "\\hline")
  panels <- if (binary) intersect(c("more_frequent", "less_frequent"), x$scenario) else "both"
  for (panel in panels) {
    if (binary) {
      p <- population$profiles[[panel]]
      label <- paste0(p$label, " $(\\mu_0,\\mu_1,\\mu_2)=(",
                      paste(sprintf("%.4f", p$mu), collapse = ", "), ")$")
      tex <- c(tex, line(span(2 + width * blocks, label)))
      scenarios <- panel
    } else {
      tex <- c(tex, line(c("", "", span(2 * width, "Baseline target"),
                           span(2 * width, "Modified target"))))
      scenarios <- c("main", "target_audit")
    }
    tex <- c(tex, line(c("", "", rep(span(width, c("Anchored $\\theta_A$", "Unanchored $\\theta_U$")),
                                     length(scenarios)))),
             line(c("$n_s$", "Method", rep(fields, blocks))), "\\hline")
    panel_data <- x[x$scenario %in% scenarios, ]
    for (n in sort(unique(panel_data$n))) {
      for (method in names(methods)) {
        row <- c(if (method == names(methods)[1]) n else "", methods[[method]])
        for (scenario in scenarios) for (effect in effects) {
          cell <- panel_data[panel_data$n == n & panel_data$scenario == scenario &
                               panel_data$method == method & panel_data$estimand == effect, ]
          stopifnot(nrow(cell) == 1L)
          values <- vapply(fields, function(field) {
            value <- cell[[field]]
            if (!is.finite(value)) return("--")
            sprintf(if (field %in% c("Success", "RE")) "%.2f" else "%.1f", value)
          }, character(1))
          row <- c(row, values)
        }
        tex <- c(tex, line(row))
      }
      tex <- c(tex, "\\hline")
    }
  }
  note <- if (binary)
    paste("Success is the percentage of replications with a point estimate.",
          "RE uses the common valid point estimates for MAIC, the method and the oracle.") else
    "RE uses marginal empirical standard deviations rounded to four decimal places."
  tex <- c(tex, "\\end{tabular}}}%",
           paste0("\\ifdim\\dimexpr\\ht", box, "+\\dp", box, "\\relax>.80\\textheight"),
           paste0("\\resizebox*{!}{.80\\textheight}{\\usebox{", box, "}}%"),
           paste0("\\else\\usebox{", box, "}\\fi"),
           "\\par\\smallskip\\footnotesize\\raggedright",
           "RE is the empirical variance of MAIC divided by that of the indicated estimator.",
           note, "Full, FO, PO and CS give coverage (\\%) among available 95\\% intervals.",
           "\\end{table}")
  writeLines(tex, path)
}
