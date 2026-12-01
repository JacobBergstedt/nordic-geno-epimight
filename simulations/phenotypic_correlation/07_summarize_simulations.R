finite_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

mean_mcse <- function(x) {
  x <- x[is.finite(x)]
  sd(x) / sqrt(length(x))
}

rmse <- function(x) sqrt(finite_mean(x^2))

rmse_mcse <- function(x) {
  x <- x[is.finite(x)]
  value <- rmse(x)
  if (length(x) < 2L) return(NA_real_)
  if (value == 0) return(0)
  mean_mcse(x^2) / (2 * value)
}

sd_mcse <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 3L) return(NA_real_)
  leave_one <- vapply(seq_len(n), function(i) sd(x[-i]), numeric(1))
  sqrt((n - 1) / n * sum((leave_one - mean(leave_one))^2))
}

rate_mcse <- function(success, attempts) {
  if (attempts == 0) return(NA_real_)
  p <- success / attempts
  sqrt(p * (1 - p) / attempts)
}

performance <- function(x) {
  attempts <- nrow(x)
  stopifnot(!anyDuplicated(x$replicate))
  points <- sum(is.finite(x$rp))
  available <- is.finite(x$l95_sandwich) & is.finite(x$u95_sandwich)
  intervals <- sum(available)
  covers <- function(target) sum(available & x$l95_sandwich <= target & x$u95_sandwich >= target)
  own <- covers(x$method_target)
  complete <- covers(x$complete_target)
  bias <- x$rp - x$method_target
  fixed_error <- x$rp - x$complete_target
  paired <- x$rp - x$complete_rp
  se <- x$se_sandwich
  list(attempts = attempts, estimates = points, intervals = intervals,
       estimability = points / attempts, mcse_estimability = rate_mcse(points, attempts),
       interval_availability = intervals / attempts, mcse_availability = rate_mcse(intervals, attempts),
       boundaries = sum(x$status == "boundary"), point_failures = attempts - points,
       variance_failures = sum(x$status == "ok" & x$variance_status != "ok"),
       method_target = unique(x$method_target), complete_target = unique(x$complete_target),
       mean_rp = finite_mean(x$rp), mcse_mean_rp = mean_mcse(x$rp),
       empirical_sd = sd(x$rp[is.finite(x$rp)]), mcse_empirical_sd = sd_mcse(x$rp),
       mean_sandwich_se = finite_mean(se), mcse_mean_sandwich_se = mean_mcse(se),
       mean_complete_rp = finite_mean(x$complete_rp), mean_liability = mean(x$realized_liability),
       diagnostic_minus_liability = finite_mean(x$complete_rp - x$realized_liability),
       mcse_diagnostic_minus_liability = mean_mcse(x$complete_rp - x$realized_liability),
       paired_error = finite_mean(paired), mcse_paired_error = mean_mcse(paired),
       paired_rmse = rmse(paired), mcse_paired_rmse = rmse_mcse(paired),
       bias = finite_mean(bias), mcse_bias = mean_mcse(bias),
       rmse = rmse(bias), mcse_rmse = rmse_mcse(bias),
       complete_target_bias = finite_mean(fixed_error), mcse_complete_bias = mean_mcse(fixed_error),
       complete_target_rmse = rmse(fixed_error), mcse_complete_rmse = rmse_mcse(fixed_error),
       covered_own = own, covered_complete = complete,
       coverage_own = if (intervals) own / intervals else NA_real_,
       mcse_coverage_own = rate_mcse(own, intervals),
       coverage_complete = if (intervals) complete / intervals else NA_real_,
       mcse_coverage_complete = rate_mcse(complete, intervals),
       coverage_own_all = own / attempts, mcse_coverage_own_all = rate_mcse(own, attempts),
       coverage_complete_all = complete / attempts, mcse_coverage_complete_all = rate_mcse(complete, attempts))
}

count_summary <- function(x) {
  measures <- c("complete_cases1", "complete_cases2", "complete_joint",
                "recorded_cases1", "recorded_cases2", "recorded_joint", "assigned_loss", "lost_before_age")
  counts <- lapply(x[, ..measures], mean)
  risks <- lapply(x[, ..measures], function(y) mean(y / x$n))
  names(risks) <- paste0(measures, "_fraction")
  mcse <- lapply(x[, ..measures], mean_mcse)
  names(mcse) <- paste0("mcse_", measures)
  c(list(n = unique(x$n), replicates = nrow(x), median_recorded_joint = median(x$recorded_joint),
         min_recorded_joint = min(x$recorded_joint), max_recorded_joint = max(x$recorded_joint)),
    counts, mcse, risks)
}

paired_contrasts <- function(e, tr) {
  contrast <- function(a, b, label) {
    stopifnot(setequal(a$replicate, b$replicate), !anyDuplicated(a$replicate), !anyDuplicated(b$replicate))
    delta <- a$value - b$value[match(a$replicate, b$replicate)]
    data.table(contrast = label, replicates = length(delta), difference = finite_mean(delta),
               mcse = mean_mcse(delta))
  }
  complete <- function(ph, age_y) tr[phenotype == ph & generation == 3 & age == age_y,
                                    .(replicate, value = complete_rp)]
  rows <- list()
  for (a in c(5, 10, 15, 20, 30)) {
    for (model in c("cure", "frailty")) {
      rows[[length(rows) + 1L]] <- contrast(complete(model, a), complete("ltm", a),
                                           sprintf("%s minus ltm complete, age %d", model, a))
    }
  }
  for (group in c("ltm", "rising_ltm")) {
    for (loss in c("complete", "uniform20")) {
      for (m in c("prevalence", "holst_ipcw", "dual_cif")) {
        both <- e[experiment == "E3" & selection == "explicit" & phenotype == group &
                  regime == loss & method == m]
        rows[[length(rows) + 1L]] <- contrast(both[generation == 3, .(replicate, value = rp)],
                                             both[generation == 1, .(replicate, value = rp)],
                                             paste(group, loss, m, "youngest minus oldest"))
      }
    }
  }
  rbindlist(rows)
}

mechanism_counts <- function(cfg, counts, estimates) {
  s <- cfg$simulation
  fitted <- estimates[experiment == "E2" & method == "prevalence"]
  paired <- merge(counts, fitted, by = c("replicate", "phenotype", "generation", "age", "regime"))
  stopifnot(nrow(paired) == nrow(fitted), all(paired$cases1 == paired$recorded_cases1),
            all(paired$cases2 == paired$recorded_cases2), all(paired$joint == paired$recorded_joint))
  counts[, .(replicates = .N, n = s$N, cases1 = mean(cases1), cases2 = mean(cases2),
                     joint = mean(joint), k1 = mean(cases1/s$N), k2 = mean(cases2/s$N),
                     k12 = mean(joint/s$N), mcse_k1 = mean_mcse(cases1/s$N), mcse_k2 = mean_mcse(cases2/s$N),
                     mcse_k12 = mean_mcse(joint/s$N)), by = .(phenotype, generation, age, regime)]
}

summarize_pilot <- function(results, cfg) {
  dir.create("results", showWarnings = FALSE)
  e <- results$estimates
  tr <- results$trajectories
  keys <- c("phenotype", "generation", "age", "regime")
  mechanism_incidence <- mechanism_counts(cfg, results$mechanism_counts, e)
  write_table(mechanism_incidence, "mechanism_incidence")
  write_table(pilot_grid(cfg, "pilot"), "fit_grid")
  calibrated <- rbindlist(lapply(names(cfg$traits), function(name) {
    trait <- cfg$traits[[name]]
    families <- if (is.null(trait$pure_scale)) "cure" else c("cure", "pure")
    rbindlist(lapply(families, function(family) {
      data.table(trait = name, model = family, scale = trait[[paste0(family, "_scale")]],
                 shape = trait[[paste0(family, "_shape")]])
    }))
  }))
  write_table(calibrated, "weibull_calibration")
  requests <- unique(rbind(e[, ..keys], tr[, .(phenotype, generation, age, regime = "complete")],
                           mechanism_incidence[, ..keys]))
  target <- population_targets(cfg, requests)
  check <- population_targets(cfg, requests, 64L)
  stopifnot(identical(target[, ..keys], check[, ..keys]))
  target[, quadrature_change := pmax(abs(complete_target - check$complete_target),
                                     abs(recorded_target - check$recorded_target))]
  stopifnot(all(target$quadrature_change < 1e-10))
  write_table(target, "population_targets")
  e <- merge(e, target[, c(keys, "complete_target", "recorded_target"), with = FALSE], by = keys,
             all.x = TRUE, sort = FALSE)
  e[, method_target := fifelse(method == "prevalence", recorded_target, complete_target)]
  stopifnot(nrow(e) == nrow(results$estimates), all(is.finite(e$method_target)))
  groups <- c("experiment", keys, "selection", "admin_age", "trait1", "trait2")
  setorderv(e, c("replicate", groups, "method"))
  write_table(e, "replicate_estimates")

  perf <- e[, performance(.SD), by = c(groups, "method")]
  write_table(perf, "performance")
  incidence <- e[method == "prevalence", count_summary(.SD), by = groups]
  write_table(incidence, "incidence")
  diagnostics <- e[, .(attempts = .N, n_max_root_error = sum(is.finite(root_error)),
                       max_abs_root_error = if (any(is.finite(root_error))) max(abs(root_error), na.rm = TRUE) else NA_real_,
                       mean_unresolved_fraction = finite_mean(1 - n_resolved / n),
                       mean_weight_ess = finite_mean(weight_ess)),
                   by = c(groups, "method", "status", "variance_status")]
  write_table(diagnostics, "diagnostics")
  tr[, diagnostic_minus_liability := complete_rp - realized_liability]
  write_table(tr, "replicate_references")
  traj <- tr[, .(replicates = .N, n = unique(n), complete_rp = finite_mean(complete_rp),
                 mcse_complete_rp = mean_mcse(complete_rp), lifetime_rp = finite_mean(lifetime_rp),
                 mcse_lifetime_rp = mean_mcse(lifetime_rp), realized_liability = mean(realized_liability),
                 theoretical_liability = unique(theoretical_liability),
                 diagnostic_minus_liability = finite_mean(diagnostic_minus_liability),
                 mcse_diagnostic_minus_liability = mean_mcse(diagnostic_minus_liability),
                 cases1 = mean(complete_cases1), cases2 = mean(complete_cases2), joint = mean(complete_joint),
                 k1 = mean(complete_cases1/n), k2 = mean(complete_cases2/n), k12 = mean(complete_joint/n),
                 mcse_k1 = mean_mcse(complete_cases1/n), mcse_k2 = mean_mcse(complete_cases2/n),
                 mcse_k12 = mean_mcse(complete_joint/n)), by = .(phenotype, generation, age)]
  write_table(traj, "trajectories")
  contrasts <- paired_contrasts(e, tr)
  write_table(contrasts, "paired_contrasts")
  write_table(results$transfer, "transfers")
  source("compare_cloud.R", local = TRUE)
  write_table(compare_cloud(cfg, perf, traj, incidence, diagnostics, target, contrasts), "cloud_comparison")
  plot_results(perf, traj, e)
}
