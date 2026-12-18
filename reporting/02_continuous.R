# Study 2. Two targets share each set of source fits.
reduce_replica <- function(record, config, id) {
  .reduce_effects(record, config, id, c("theta_A", "theta_U"), binary = FALSE)
}

.continuous_prose <- function(x, population) {
  x <- x[x$allocation == "1:3", ]
  rows <- lapply(split(x, x$n), function(z) {
    main <- z$scenario == "main"
    modified_A <- !main & z$estimand == "theta_A"
    gam_U <- main & z$estimand == "theta_U" & z$method == "TMAIC_GAM"
    key <- paste(z$scenario, z$estimand)
    ref <- z$method == "MAIC"
    ref_sd <- z$SD[ref][match(key[!ref], key[ref])]
    methods <- c("TMAIC_OLS", "TMAIC_GAM", "TMAIC_RF", "TMAIC_oracle")
    re <- do.call(rbind, lapply(methods, function(m) {
      r <- z[z$method == m, ]
      rbind(.evidence(paste(m, "RE printed"), .display(r$RE, 2)),
            .evidence(paste(m, "RE paired"), r$RE_paired))
    }))
    summary <- rbind(
      re,
      .evidence("T-MAIC variance below MAIC", z$SD[!ref] < ref_sd),
      .evidence("Full coverage (%)", .display(z$Full)),
      .evidence("CS coverage (%)", .display(z$CS)),
      .evidence("Oracle Full coverage (%)", .display(z$Full[z$method == "TMAIC_oracle"])),
      .evidence("Baseline GAM unanchored Full (%)", .display(z$Full[gam_U])),
      .evidence("Baseline GAM unanchored CS (%)", .display(z$CS[gam_U])),
      .evidence("FO above PO (printed)", .display(z$FO) > .display(z$PO)),
      .evidence("FO above PO (unrounded)", z$FO > z$PO),
      .evidence("Baseline FO (%)", .display(z$FO[main])),
      .evidence("Baseline PO (%)", .display(z$PO[main])),
      .evidence("Modified anchored FO (%)", .display(z$FO[modified_A])),
      .evidence("Modified anchored PO (%)", .display(z$PO[modified_A])),
      .evidence("Baseline target outcome variance", population$targets$main$outcome_variance[["mu0"]]),
      .evidence("Modified target outcome variance", population$targets$target_audit$outcome_variance[["mu0"]])
    )
    cbind(n = z$n[1L], summary)
  })
  do.call(rbind, rows)
}

report_study <- function(data, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  population <- continuous_population()
  x <- .summarize_effects(data, population, binary = FALSE)
  utils::write.csv(x, file.path(out_dir, "performance.csv"), row.names = FALSE)
  utils::write.csv(.continuous_prose(x, population), file.path(out_dir, "prose.csv"), row.names = FALSE)
  .paper_table(x, population, "continuous", file.path(out_dir, "sim3_coverage_re.tex"))
  invisible(x)
}
