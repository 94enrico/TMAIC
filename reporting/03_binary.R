# Study 3. Each pair supplies risk differences and log odds ratios.
reduce_replica <- function(record, config, id) {
  .reduce_effects(record, config, id, c("theta_A_id", "theta_U_id", "theta_A_logit",
                                      "theta_U_logit"), binary = TRUE)
}

.gam_diagnostics <- function(data) {
  # Count each arm's fit once per pair. A general nonconvergence code alone
  # cannot distinguish unsuccessful REML steps from an iteration limit.
  gam <- data[data$method == "TMAIC_GAM" & endsWith(data$estimand, "_id"), ]
  groups <- split(gam, gam[c("n", "scenario", "allocation")], drop = TRUE)
  rows <- lapply(groups, function(g) {
    x <- g[g$estimand == "theta_U_id", ]
    y <- g[g$estimand == "theta_A_id", ]
    stopifnot(setequal(x$id, y$id), !anyDuplicated(x$id), !anyDuplicated(y$id))
    unanchored <- is.finite(x$point)
    anchored <- is.finite(y$point[match(x$id, y$id)])
    out <- x[1L, c("n", "scenario", "allocation")]
    out$N_processed <- nrow(x)
    for (arm in 1:2) {
      status <- x[[paste0("arm", arm)]]
      inner <- x[[paste0("inner", arm)]]
      outer <- x[[paste0("outer", arm)]]
      failed <- inner %in% TRUE & !is.na(outer) & outer != "full convergence"
      counts <- list(
        no_events = sum(status == "one_class_zero"),
        complete_separation = sum(status == "unpenalized_separation_complete"),
        inner_converged = sum(inner %in% TRUE),
        inner_failed = sum(inner %in% FALSE),
        outer_failed = sum(failed),
        outer_failed_pct = 100 * sum(failed) / nrow(x),
        step_failed = sum(failed & outer == "step failed"),
        iteration_limit = sum(failed & grepl("iteration limit", outer, fixed = TRUE)),
        successful = sum(status == "ok")
      )
      out[paste0("arm", arm, "_", names(counts))] <- counts
    }
    out$N_unanchored_RD <- sum(unanchored)
    out$N_additional_arm2_losses <- sum(unanchored & !anchored & x$arm2 != "ok")
    out$N_anchored_RD <- sum(anchored)
    out
  })
  do.call(rbind, rows)
}

.binary_prose <- function(x) {
  x <- x[x$allocation == "1:3", ]
  rows <- lapply(split(x, x$n), function(z) {
    rd <- endsWith(z$estimand, "_id")
    full <- .display(z$Full)
    # The paper compares the printed percentages. Keep the difference
    # from the unrounded coverage fractions as a separate quantity.
    by_scale <- rbind(
      .evidence("All point estimates available", z$N_point == z$N_processed),
      .evidence("Risk difference Full coverage (%)", full[rd]),
      .evidence("Log odds ratio Full coverage (%)", full[!rd]),
      .evidence("Absolute FO minus Full (printed pp)", .display(abs(.display(z$FO) - full))),
      .evidence("Absolute PO minus Full (printed pp)", .display(abs(.display(z$PO) - full))),
      .evidence("CS minus Full (printed pp)", .display(.display(z$CS) - full)),
      .evidence("CS minus Full (unrounded pp)", z$CS - z$Full)
    )
    profiles <- lapply(split(z, z$scenario), function(p) {
      anchored <- p$estimand == "theta_A_logit"
      risk <- p$estimand == "theta_U_id"
      unanchored <- p$estimand == "theta_U_logit"
      by_method <- lapply(split(p, p$method), function(m) {
        label <- m$method[1L]
        u <- m$estimand == "theta_U_id"
        rbind(
          .evidence(paste(label, "anchored reconstructed risk invalid (count)"),
                    m$N_reconstructed_risk_invalid[m$estimand == "theta_A_logit"]),
          .evidence(paste(label, "unanchored log odds ratio RE"),
                    .display(m$RE[m$estimand == "theta_U_logit"], 2)),
          .evidence(paste(label, "unanchored RD bias"), m$bias[u]),
          .evidence(paste(label, "unanchored RD Full (%)"), .display(m$Full[u])),
          .evidence(paste(label, "unanchored RD mean SE / SD (%)"), .display(m$SE_to_SD_pct_Full[u]))
        )
      })
      summary <- rbind(
        .evidence("Risk difference", .display(p$truth[risk], 4)),
        .evidence("Log odds ratio", .display(p$truth[anchored | unanchored], 4)),
        .evidence("GAM risk difference success (%)",
                  .display(p$Success[p$method == "TMAIC_GAM" & endsWith(p$estimand, "_id")], 2)),
        do.call(rbind, by_method)
      )
      cbind(scenario = p$scenario[1L], summary)
    })
    cbind(n = z$n[1L], rbind(cbind(scenario = "all", by_scale), do.call(rbind, profiles)))
  })
  do.call(rbind, rows)
}

report_study <- function(data, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  population <- binary_population()
  x <- .summarize_effects(data, population, binary = TRUE)
  utils::write.csv(x, file.path(out_dir, "performance.csv"), row.names = FALSE)
  utils::write.csv(.binary_prose(x), file.path(out_dir, "prose.csv"), row.names = FALSE)
  utils::write.csv(.gam_diagnostics(data), file.path(out_dir, "gam_diagnostics.csv"), row.names = FALSE)
  .paper_table(x, population, "id", file.path(out_dir, "sim_binary_rd.tex"))
  .paper_table(x, population, "logit", file.path(out_dir, "sim_binary_logor.tex"))
  invisible(x)
}
