# Study 1. Keep the point estimates and their separate validity flags.
reduce_replica <- function(record, config, id) {
  p <- allocation_parameters()
  methods <- p$methods[[config$dgp]]
  effects <- c("nu1", "nu2", "delta12")
  stopifnot(record$n == config$n, record$dgp == config$dgp, record$replication_id == id,
            identical(names(record$allocations), names(p$allocation)))
  do.call(rbind, lapply(names(p$allocation), function(a) {
    results <- record$allocations[[a]]$methods
    stopifnot(identical(names(results), methods))
    values <- t(vapply(results, function(x) x$estimate[effects], numeric(3)))
    status <- t(vapply(results, function(x) x$point_status[effects], character(3)))
    colnames(values) <- effects
    colnames(status) <- paste0("point_", effects)
    data.frame(dgp = config$dgp, n = config$n, id = id, allocation = a,
               method = methods, values, status, row.names = NULL)
  }))
}

# Columns are MAIC, the evaluated method, and outcome-oracle T-MAIC.
# Each row is one independent pair of trials. Preserve covariance across
# columns when propagating the three empirical variances through the ratio.
gain_recovery <- function(x) {
  m <- nrow(x)
  V <- rep(NA_real_, 3L)
  gain <- threshold <- R <- mcse <- NA_real_
  status <- "insufficient_pairs"
  if (m >= 2L) {
    squares <- lapply(1:3, function(j) (x[, j] - mean(x[, j]))^2)
    V <- vapply(squares, sum, numeric(1)) / (m - 1L)
    gain <- V[1] - V[3]
    threshold <- 1e-8 * max(abs(V[c(1, 3)]), .Machine$double.eps)
    status <- if (gain == 0) "zero_denominator" else if (abs(gain) <= threshold)
      "near_zero_denominator" else if (gain < 0) "negative_denominator" else "ok"
    if (gain != 0) R <- (V[1] - V[2]) / gain
    if (is.finite(R) && m > 2L) {
      influence <- vapply(squares, function(s) m / (m - 1L) * (s - mean(s)), numeric(m))
      gradient <- c((V[2] - V[3]) / gain^2, -1 / gain, (V[1] - V[2]) / gain^2)
      mcse <- stats::sd(drop(influence %*% gradient)) / sqrt(m)
    }
  }
  data.frame(N_common = m, V_M = V[1], V_E = V[2], V_O = V[3],
             oracle_gain = gain, denominator_threshold = threshold, R = R, R_mcse = mcse,
             R_lower = R - 1.96 * mcse, R_upper = R + 1.96 * mcse, status = status)
}

allocation_recovery <- function(data) {
  p <- allocation_parameters()
  effects <- c("nu1", "nu2", "delta12")
  valid <- function(z) {
    Reduce(`&`, lapply(effects, function(e) {
      z[[paste0("point_", e)]] %in% "ok" & is.finite(z[[e]])
    }))
  }
  cells <- split(data, data[c("dgp", "n", "allocation")], drop = TRUE)
  rows <- lapply(cells, function(cell) {
    cell <- cell[order(cell$id), ]
    by_method <- split(cell, cell$method)
    methods <- p$methods[[cell$dgp[1]]]
    ids <- by_method$MAIC$id
    stopifnot(setequal(names(by_method), methods), !anyDuplicated(ids),
              all(vapply(by_method, function(z) identical(z$id, ids), logical(1))))
    do.call(rbind, lapply(setdiff(methods, c("MAIC", "TMAIC_oracle")), function(method) {
      trio <- by_method[c("MAIC", method, "TMAIC_oracle")]
      # Use the same joint validity set for both means and their contrast.
      keep <- Reduce(`&`, lapply(trio, valid))
      do.call(rbind, lapply(effects, function(e) {
        x <- do.call(cbind, lapply(trio, function(z) z[[e]][keep]))
        data.frame(dgp = cell$dgp[1], n = cell$n[1], allocation = cell$allocation[1],
                   estimand = e, method = method, N_total = length(ids), gain_recovery(x))
      }))
    }))
  })
  out <- do.call(rbind, rows)
  row <- (match(out$dgp, p$dgp) - 1L) * length(p$n_grid) + match(out$n, p$n_grid)
  out$panel_tag <- LETTERS[3L * (row - 1L) + match(out$estimand, effects)]
  out$allocation_index <- match(out$allocation, names(p$allocation))
  out[order(out$panel_tag, match(out$method, p$methods$int), out$allocation_index), ]
}

# Counts underlying the comparison in the text, by scenario, size and estimand.
allocation_prose <- function(recovery) {
  do.call(rbind, lapply(split(recovery, recovery$panel_tag), function(z) {
    rf <- z[z$method == "TMAIC_RF", ]
    naive <- z[z$method == "2SMAIC_naive", ]
    chen <- z[z$method == "Chen_oracle", ]
    stopifnot(identical(rf$allocation, naive$allocation))
    data.frame(dgp = z$dgp[1], n = z$n[1], estimand = z$estimand[1],
               common_min = min(z$N_common), common_max = max(z$N_common),
               rf_variance_below_maic = sum(rf$V_E < rf$V_M, na.rm = TRUE),
               rf_variance_comparisons = sum(is.finite(rf$V_E) & is.finite(rf$V_M)),
               rf_recovery_above_naive_two_stage = sum(rf$R > naive$R, na.rm = TRUE),
               rf_recovery_comparisons = sum(is.finite(rf$R) & is.finite(naive$R)),
               chen_oracle_negative = sum(chen$R < 0, na.rm = TRUE),
               chen_oracle_available = sum(is.finite(chen$R)))
  }))
}

# The shared axis and panel headings include the manuscript's notation.
# Each facet is drawn in page points, measured from the top left.
plot_recovery <- function(recovery, path) {
  p <- allocation_parameters()
  methods <- setdiff(p$methods$int, c("MAIC", "TMAIC_oracle"))
  labels <- c("T-MAIC RF", "Chen oracle", "2SMAIC oracle", "2SMAIC naive", "Chen naive")
  colours <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")
  symbols <- c(16, 15, 18, 17, 8)
  panels <- split(recovery, recovery$panel_tag)
  rows <- length(panels) / 3L
  width <- 7.2 * 72
  height <- rows * 156 + 52.8
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(path, width = width / 72, height = height / 72, pointsize = 10)
  } else {
    grDevices::pdf(path, width = width / 72, height = height / 72, pointsize = 10,
                   useDingbats = FALSE, title = "Study 1: recovery of the oracle variance gain")
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  graphics::plot.new()
  graphics::plot.window(c(0, width), c(height, 0))

  limits <- range(0, 1, recovery$R, recovery$R_lower, recovery$R_upper, finite = TRUE)
  limits <- limits + c(-1, 1) * diff(limits) * .06
  ticks <- pretty(limits, n = 5)
  ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
  tick_text <- format(ticks, trim = TRUE, digits = 3)
  tick_size <- min(1, 18 / max(graphics::strwidth(tick_text)))
  for (i in seq_along(panels)) {
    z <- panels[[i]]
    left <- 67 + 154.5 * ((i - 1L) %% 3L)
    top <- 31 + 156 * ((i - 1L) %/% 3L)
    right <- left + 131
    bottom <- top + 110.5
    X <- function(j) left + (j - .7) / 6.6 * (right - left)
    Y <- function(r) bottom - (r - limits[1]) / diff(limits) * (bottom - top)
    effect <- switch(z$estimand[1], nu1 = quote(nu[1]), nu2 = quote(nu[2]),
                     delta12 = quote(delta[12]))
    scenario <- if (z$dgp[1] == "lin") "linear" else "interaction"
    title <- as.expression(bquote(bold(.(z$panel_tag[1]))~~.(effect)*","~~.(scenario)*","~~n[s]==.(z$n[1])))
    graphics::text(left - 14, top - 16, title, adj = c(0, .5),
                   cex = min(1.1, 148 / graphics::strwidth(title)))
    graphics::segments(left, Y(ticks), right, Y(ticks), col = "grey92", lwd = .65)
    graphics::segments(left, Y(c(0, 1)), right, Y(c(0, 1)), col = "grey55",
                       lty = c(1, 2), lwd = .8)
    graphics::rect(left, top, right, bottom, border = "grey30", lwd = .7)
    graphics::segments(left - 2, Y(ticks), left, Y(ticks), col = "grey25")
    graphics::text(left - 4, Y(ticks), tick_text, adj = c(1, .5), col = "grey25", cex = tick_size)
    at <- X(seq_along(p$allocation))
    graphics::segments(at, bottom, at, bottom + 2, col = "grey25")
    graphics::text(at, bottom + 10, names(p$allocation), col = "grey25", cex = .95)
    for (j in which(methods %in% z$method)) {
      s <- z[z$method == methods[j], ]
      x <- X(s$allocation_index)
      y <- Y(s$R)
      colour <- colours[j]
      lower <- Y(s$R_lower)
      upper <- Y(s$R_upper)
      graphics::segments(x, lower, x, upper, col = colour, lwd = .8)
      for (cap in list(lower, upper))
        graphics::segments(x - .7, cap, x + .7, cap, col = colour, lwd = .8)
      graphics::lines(x, y, col = colour, lwd = 1)
      # Hollow triangles flag finite ratios with suspect denominators.
      # A cross at the lower margin marks an unavailable estimate.
      shape <- ifelse(s$status == "ok", symbols[j], 2)
      shape[!is.finite(y)] <- 4
      y[!is.finite(y)] <- bottom - 3
      graphics::points(x, y, col = colour, pch = shape, cex = .8)
    }
  }
  variance_ratio <- expression(frac(
    widehat(plain(Var))[plain(MC)](hat(upsilon)[M]) - widehat(plain(Var))[plain(MC)](hat(upsilon)[E]),
    widehat(plain(Var))[plain(MC)](hat(upsilon)[M]) - widehat(plain(Var))[plain(MC)](hat(upsilon)[O])))
  graphics::text(24, (height - 36) / 2, variance_ratio, srt = 90, cex = 1.08)
  graphics::text(286, height - 42, expression(pi[1]*":"*pi[2]), cex = 1.1)
  show <- methods %in% recovery$method
  graphics::legend(width / 2, height - 15, legend = labels[show], col = colours[show],
                   pch = symbols[show], lty = 1, pt.cex = .8, bty = "n", horiz = TRUE,
                   xjust = .5, yjust = .5, seg.len = 1.25, x.intersp = 1, cex = .93)
}

report_study <- function(data, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  recovery <- allocation_recovery(data)
  utils::write.csv(recovery, file.path(out_dir, "recovery.csv"), row.names = FALSE)
  utils::write.csv(allocation_prose(recovery), file.path(out_dir, "prose.csv"), row.names = FALSE)
  plot_recovery(recovery, file.path(out_dir, "recovery.pdf"))
  invisible(recovery)
}
