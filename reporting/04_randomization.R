# Study 4. One contrast for each method and design on the same pair of trials.
reduce_replica <- function(record, config, id) {
  codes <- .randomization_codes()
  stopifnot(record$n == config$n, record$replication_id == id,
            identical(names(record$designs), codes$design))
  do.call(rbind, lapply(codes$design, function(d) {
    x <- record$designs[[d]]
    data.frame(n = config$n, id = id, design = d, method = codes$method,
               delta12 = x$point[codes$method, "delta12"],
               point_delta12 = x$point_status[codes$method, "delta12"], row.names = NULL)
  }))
}

# Read the probabilities and limiting covariance matrices from the same
# specification as the generator. A4 has a non-Gaussian two-point limit.
randomization_table <- function() {
  designs <- randomization_design_parameters()
  do.call(rbind, lapply(names(designs), function(code) {
    p <- designs[[code]]$prob
    V <- designs[[code]]$V
    name <- switch(code, A1 = "Bernoulli", A2 = "Stratified permuted blocks",
                   A3 = "Cross-stratum pairing", A4 = "Random stratum totals",
                   B1 = "Stratum-specific Bernoulli", B2 = "Stratified permuted blocks")
    rule <- switch(code,
      A1 = , B1 = "Assign participants independently at the indicated probabilities.",
      A2 = , B2 = sprintf(paste("Permute blocks of four within strata, with %d and %d",
                                "assignments to treatment 1 in strata 0 and 1, respectively."),
                          4 * p[1], 4 * p[2]),
      A3 = paste("Pair across strata in enrollment order. Assign each pair (1,2) or (2,1)",
                 "with equal probability. Randomize unmatched participants independently."),
      A4 = paste("Use one random sign to shift the two totals in opposite directions from half",
                 "the stratum size. Round independently in odd strata. Assign uniformly given the totals."))
    purpose <- switch(code,
      A1 = "Reference with independent stratum imbalances.",
      A2 = "Suppress first-order imbalance at the A1 probabilities.",
      A3 = "Induce negative covariance between stratum imbalances.",
      A4 = "Test universality under a non-Gaussian two-point imbalance limit.",
      B1 = "Reference with unequal conditional probabilities.",
      B2 = "Suppress first-order imbalance at the B1 probabilities.")
    data.frame(code, design = name, pi1_0 = p[1], pi1_1 = p[2], construction = rule,
               V00 = V[1, 1], V01 = V[1, 2], V10 = V[2, 1], V11 = V[2, 2], purpose)
  }))
}

write_randomization_table <- function(tab, path) {
  # Display the exact rational coefficients for these six designs.
  fraction <- function(x, symbol = "") {
    if (x == 0) return("0")
    den <- which(x * (1:32) == round(x * (1:32)))[1]
    num <- round(x * den)
    paste0(if (num == 1 && nzchar(symbol)) "" else num, symbol,
           if (den == 1) "" else paste0("/", den))
  }
  rows <- vapply(seq_len(nrow(tab)), function(i) {
    z <- tab[i, ]
    stopifnot(z$V00 == z$V11, z$V01 == z$V10, z$V01 %in% c(0, -z$V00))
    symbol <- if (z$V01 == 0) "I_2" else "\\Xi"
    sprintf("%s & \\raggedright %s & $(%s,%s)$ & \\raggedright %s & $%s$ & \\raggedright %s \\tabularnewline[3pt]",
            z$code, z$design, fraction(z$pi1_0), fraction(z$pi1_1),
            z$construction, fraction(z$V00, symbol), z$purpose)
  }, character(1))
  writeLines(c(
    "\\begin{table}[ht]", "\\centering\\small",
    "\\caption{Source randomization designs in Study~4.}",
    "\\label{tab:sim1_randomization}",
    "\\setlength{\\tabcolsep}{2pt}",
    "\\begin{tabular}{@{}c p{.14\\linewidth} c p{.27\\linewidth} c p{.22\\linewidth}@{}}",
    "\\hline Code & Design & $\\pi_1(0),\\pi_1(1)$ & Construction & $\\Sigma_\\Delta$ & Purpose \\\\",
    "\\hline", rows, "\\hline", "\\end{tabular}\\par\\smallskip",
    "\\begin{minipage}{\\linewidth}\\footnotesize",
    "Compare designs within each family. For stratum size $N_g$ and treatment-1 count $M_g$,",
    "$\\Sigma_\\Delta$ is the limiting covariance of $\\Delta_g=(M_g-\\pi_1(g)N_g)/\\sqrt{n_1}$",
    "over $g=0,1$. Here $I_2$ is the identity and $\\Xi=vv^\\top$ for $v=(-1,1)^\\top$.",
    "In A4, $M_g=N_g/2+(2g-1)R\\min(\\lfloor\\sqrt{n_1}\\rfloor,\\lfloor N_g/2\\rfloor)+R_g$,",
    "where $R=\\pm1$ equiprobably. For odd $N_g$, $R_g=\\pm1/2$ equiprobably",
    "and independently, otherwise $R_g=0$. The limiting imbalance is $Rv$.",
    "\\end{minipage}", "\\end{table}"), path)
}

randomization_summary <- function(data) {
  p <- randomization_parameters()
  truth <- randomization_population()$truth[["delta12"]]
  # On the root-n scale, the source component depends only on the family.
  # The independent target contributes (2 * 0.40)^2 at equal trial sizes.
  V <- c(A = 4, B = 16/3) * exp(8 * p$d^2 / 3) + .64
  probabilities <- stats::ppoints(201L)
  ratios <- qq <- list()
  codes <- .randomization_codes()
  for (n in sort(unique(data$n))) {
    block <- data[data$n == n, ]
    ids <- sort(unique(block$id))
    for (design in codes$design) for (method in codes$method) {
      cell <- block[block$design == design & block$method == method, ]
      stopifnot(identical(sort(cell$id), ids))
      cell <- cell[order(cell$id), ]
      x <- cell$delta12[cell$point_delta12 %in% "ok" & is.finite(cell$delta12)]
      m <- length(x)
      family <- substr(design, 1, 1)
      denominator <- V[[family]]
      variance <- ratio <- mcse <- NA_real_
      if (m >= 2L) {
        variance <- stats::var(x)
        ratio <- n * variance / denominator
        # Only the empirical numerator contributes to Monte Carlo error.
        influence <- m / (m - 1L) * (x - mean(x))^2
        mcse <- n * (stats::sd(influence) / sqrt(m)) / denominator
      }
      half <- stats::qnorm(.975) * mcse
      ratios[[length(ratios) + 1L]] <- data.frame(
        n, design, family, method, N_total = length(ids), valid = m, variance,
        denominator, ratio, mcse, low = ratio - half, high = ratio + half)
      if (n == 1600L && (design == "A4" || (design == "A1" && method == "MAIC"))) {
        observed <- rep(NA_real_, length(probabilities))
        if (is.finite(variance) && variance > 0) {
          z <- (x - truth) / stats::sd(x)
          observed <- stats::quantile(z, probabilities, type = 7, names = FALSE)
        }
        qq[[length(qq) + 1L]] <- data.frame(
          n, design, method, truth, valid = m, probability = probabilities,
          theoretical = stats::qnorm(probabilities), observed)
      }
    }
  }
  qq <- if (length(qq)) do.call(rbind, qq) else
    data.frame(n = integer(), design = character(), method = character(), truth = numeric(),
               valid = integer(), probability = numeric(), theoretical = numeric(), observed = numeric())
  list(ratios = do.call(rbind, ratios), qq = qq)
}

randomization_prose <- function(ratios) {
  ratios$comparison <- ifelse(ratios$method != "MAIC", "Oracle and fitted T-MAIC",
                              ifelse(ratios$design == "A4", "MAIC A4", "MAIC excluding A4"))
  cells <- split(ratios, ratios[c("n", "comparison")], drop = TRUE)
  do.call(rbind, lapply(cells, function(cell) {
    x <- cell$ratio[is.finite(cell$ratio)]
    limits <- if (length(x)) range(x) else c(NA_real_, NA_real_)
    data.frame(n = cell$n[1], comparison = cell$comparison[1],
               cells = nrow(cell), available = length(x), minimum = limits[1], maximum = limits[2],
               printed_min = sprintf("%.2f", limits[1]), printed_max = sprintf("%.2f", limits[2]))
  }))
}

# The upper panels use separate family scales and a log2 sample-size axis.
# The two lower panels use equal scales. Coordinates are page points.
plot_universality <- function(ratios, qq, path) {
  methods <- c("MAIC", "oracle", "fitted")
  labels <- c("MAIC", "Oracle T-MAIC", "T-MAIC")
  colours <- c("#34699A", "#272727", "#C87525")
  symbols <- c(16, 15, 17)
  styles <- c("solid", "longdash", "dotted")
  sizes <- randomization_parameters()$n_grid
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(path, width = 8.2, height = 7.4, pointsize = 10)
  } else {
    grDevices::pdf(path, width = 8.2, height = 7.4, pointsize = 10,
                   useDingbats = FALSE, title = "Study 4: randomization universality")
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  graphics::plot.new()
  graphics::plot.window(c(0, 8.2 * 72), c(7.4 * 72, 0))

  facet <- function(left, top, width, height, title, x, y, xlabels, ylabels) {
    right <- left + width
    bottom <- top + height
    graphics::rect(left, top - 17.5, right, top, col = "#F3F3F3", border = "#BDBDBD", lwd = .6)
    graphics::text((left + right) / 2, top - 8.75, title, col = "#222222")
    graphics::segments(x, top, x, bottom, col = "#EBEBEB", lwd = .65)
    graphics::segments(left, y, right, y, col = "#EBEBEB", lwd = .65)
    graphics::rect(left, top, right, bottom, border = "#777777", lwd = .65)
    if (length(xlabels)) {
      graphics::segments(x, bottom, x, bottom + 2, col = "grey25")
      graphics::text(x, bottom + 9, xlabels, col = "grey20", cex = .95)
    }
    if (length(ylabels)) {
      graphics::segments(left - 2, y, left, y, col = "grey25")
      graphics::text(left - 4, y, ylabels, adj = c(1, .5), col = "grey20",
                     cex = min(1, 15 / max(graphics::strwidth(ylabels))))
    }
  }
  graphics::text(c(9, 304, 9, 304), c(14, 14, 341, 341), LETTERS[1:4], font = 2, cex = 1.2)
  for (family in c("A", "B")) {
    dat <- ratios[ratios$family == family, ]
    limits <- range(1, dat$ratio, dat$low, dat$high, finite = TRUE)
    if (diff(limits) == 0) limits <- c(.9, 1.1)
    limits <- limits + c(-1, 1) * diff(limits) * .065
    ticks <- pretty(limits, n = 4)
    ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
    designs <- unique(dat$design)
    for (i in seq_along(designs)) {
      first <- family == "B" || i %% 2L == 1L
      last <- i > length(designs) / 2
      left <- if (family == "B") 355 else if (first) 51 else 174
      top <- if (last) 161 else 22.5
      width <- if (family == "B") 228 else 114
      X <- function(n, offset = 0) left + width * (log2(n / min(sizes)) + offset + .38) / 4.82
      Y <- function(r) top + 112 * (limits[2] - r) / diff(limits)
      facet(left, top, width, 112, designs[i], X(sizes), Y(ticks),
            if (last) sizes, if (first) format(ticks, trim = TRUE, digits = 3))
      graphics::segments(left, Y(1), left + width, Y(1), col = "#8D8D8D", lty = 2, lwd = .8)
      for (j in seq_along(methods)) {
        z <- dat[dat$design == designs[i] & dat$method == methods[j], ]
        x <- X(z$n, (j - 2) * .19 / 3)
        y <- Y(z$ratio)
        graphics::segments(x, Y(z$low), x, Y(z$high), col = colours[j], lwd = 1.05)
        graphics::lines(x, y, col = colours[j], lty = styles[j], lwd = 1.25)
        graphics::points(x, y, col = colours[j], pch = symbols[j], cex = .9)
      }
    }
  }
  for (x in c(25, 320)) {
    graphics::text(x, 148, expression(n[1]*widehat(Var)[MC](hat(delta)[12])/V[F]^or),
                   srt = 90, cex = 1.25)
    graphics::text(x + 145, 294, expression(n[1]), cex = 1.25)
    graphics::text(x, 405, expression((hat(delta)[12] - delta[12])/hat(sigma)[MC]),
                   srt = 90, cex = 1.25)
    graphics::text(x + 146, 482, "theoretical quantiles", cex = 1.25)
  }
  ticks <- c(-2, 0, 2)
  for (i in 1:4) {
    left <- c(56, 177, 351, 472)[i]
    strip <- c("A1", "A4", labels[2:3])[i]
    j <- c(1, 1, 2, 3)[i]
    design <- if (i == 1L) "A1" else "A4"
    z <- qq[qq$design == design & qq$method == methods[j], ]
    X <- function(x) left + 55.5 * (1 + x / 3.05)
    Y <- function(y) 405 - 55.5 * y / 3.05
    facet(left, 349.5, 111, 111, strip, X(ticks), Y(ticks), ticks, if (i %% 2L) ticks)
    graphics::segments(left, 460.5, left + 111, 349.5, col = "#9A9A9A", lty = 2)
    if (any(is.finite(z$observed))) {
      inside <- abs(z$observed) <= 3.05
      graphics::points(X(z$theoretical[inside]), Y(z$observed[inside]),
                       col = colours[j], pch = symbols[j], cex = .50)
    } else {
      message <- if (nrow(z)) "Undefined" else "n = 1600 omitted"
      graphics::text(X(0), Y(0), message, col = "grey25", cex = .9)
    }
  }
  graphics::legend(295, 521, legend = labels, col = colours, pch = symbols, lty = styles,
                   horiz = TRUE, bty = "n", xjust = .5, yjust = .5, cex = 1.1,
                   seg.len = 1.2, pt.cex = .9, x.intersp = 1.25)
}

report_study <- function(data, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  table <- randomization_table()
  result <- randomization_summary(data)
  utils::write.csv(table, file.path(out_dir, "randomization.csv"), row.names = FALSE)
  write_randomization_table(table, file.path(out_dir, "randomization.tex"))
  utils::write.csv(result$ratios, file.path(out_dir, "variance.csv"), row.names = FALSE)
  utils::write.csv(result$qq, file.path(out_dir, "qq.csv"), row.names = FALSE)
  utils::write.csv(randomization_prose(result$ratios), file.path(out_dir, "prose.csv"), row.names = FALSE)
  plot_universality(result$ratios, result$qq, file.path(out_dir, "universality.pdf"))
  invisible(result)
}
