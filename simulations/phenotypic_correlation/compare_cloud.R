# Transcription of the published summaries in the workspace pilot_report.md.
# Precision refers to values in the units used here (risks are proportions).
compare_cloud <- function(cfg, perf, traj, incidence, diagnostics, targets, contrasts) {
  rows <- list()
  add <- function(design, metric, local, cloud, digits, mcse = NA_real_) {
    stopifnot(length(local) == 1L, is.finite(local), length(cloud) == 1L)
    exact_count <- metric %in% c("covered_own", "covered_complete", "median_recorded_joint")
    tolerance <- if (exact_count) 0 else 0.5 * 10^(-digits) + 1e-14
    rows[[length(rows) + 1L]] <<- data.table(design = design, metric = metric, windows = local,
      cloud = cloud, cloud_digits = digits, difference = local - cloud, windows_mcse = mcse,
      agrees_at_printed_precision = abs(local - cloud) <= tolerance)
  }
  methods <- c("prevalence", "holst_ipcw", "dual_cif")
  e1 <- perf[experiment == "E1"]
  e1_cloud <- rbind(c(0, 0, 0), c(.0050,.0018,.0021), c(.0142,.0008,.0027),
                    c(.0343,-.0002,.0072), c(.0554,.0003,.0064), c(.0127,-.0037,.0036))
  for (i in seq_len(nrow(e1_cloud))) {
    loss <- names(cfg$regimes)[i]
    for (j in 1:3) {
      row <- e1[regime == loss & method == methods[j]]
      add(paste("E1", loss, methods[j]), "paired_error", row$paired_error, e1_cloud[i,j], 4, row$mcse_paired_error)
    }
  }
  row <- traj[phenotype == "robust_ltm"]
  add("E1", "realized_liability", row$realized_liability, .2953, 4)
  add("E1", "complete_rp", row$complete_rp, .2986, 4, row$mcse_complete_rp)
  cloud_metrics <- list(mcse_paired_error = c(.0060,.0101,.0078),
                        paired_rmse = c(.0583,.0304,.0243),
                        mean_sandwich_se = c(.0382,.0425,.0419),
                        covered_complete = c(7,8,9))
  for (j in 1:3) {
    row <- e1[regime == "early50" & method == methods[j]]
    for (metric in names(cloud_metrics)) {
      se_col <- paste0("mcse_", metric)
      mcse <- if (se_col %in% names(row)) row[[se_col]] else NA_real_
      add(paste("E1 early50", methods[j]), metric, row[[metric]], cloud_metrics[[metric]][j],
          if (metric == "covered_complete") 0 else 4, mcse)
    }
  }
  row <- e1[regime == "early50" & method == "prevalence"]
  add("E1 early50 prevalence", "mean_rp", row$mean_rp, .35394, 5, row$mcse_mean_rp)
  add("E1 early50 prevalence", "method_target", row$method_target, .35379, 5)
  add("E1 early50 prevalence", "covered_own", row$covered_own, 9, 0)
  row <- diagnostics[experiment == "E1" & regime == "early50" & method == "holst_ipcw"]
  add("E1 early50 holst_ipcw", "mean_unresolved_fraction", row$mean_unresolved_fraction, .4983, 4)
  add("E1 early50 holst_ipcw", "mean_weight_ess", row$mean_weight_ess, 5014, 0)
  row <- incidence[experiment == "E1" & regime == "early50"]
  metrics <- c("complete_cases1", "complete_cases2", "complete_joint",
               "recorded_cases1", "recorded_cases2", "recorded_joint")
  fractions <- c(.09926,.03838,.00975,.06978,.02585,.00634)
  for (i in seq_along(metrics)) {
    m <- metrics[i]
    add("E1 early50", paste0(m, "_fraction"), row[[paste0(m, "_fraction")]], fractions[i], 5,
        row[[paste0("mcse_", m)]] / row$n)
  }
  rps <- rbind(c(.562,.563,.561,.562), c(.574,.583,.573,.575), c(.575,.582,.572,.574),
               c(.330,.333,.330,.331), c(.570,.573,.567,.568), c(.575,.578,.572,.574),
               c(.097,.102,.102,.101), c(.143,.156,.144,.148), c(.147,.166,.148,.151))
  margins <- rbind(c(.06958,.02015,.00900), c(.09990,.03822,.01846),
                   c(.06973,.02012,.00761), c(.09990,.03833,.01833),
                   c(.06908,.02018,.00237), c(.09900,.03936,.00640))
  models <- c("ltm", "cure", "frailty")
  for (i in 1:3) {
    ph <- models[i]
    trajectory <- traj[phenotype == ph & generation == 3]
    for (j in seq_along(cfg$design$mechanism_fit_ages)) {
      a <- cfg$design$mechanism_fit_ages[j]
      cloud <- rps[(i - 1L) * 3L + j, ]
      label <- paste("E2", ph, a)
      row <- trajectory[age == a]
      add(label, "complete_rp", row$complete_rp, cloud[1], 3, row$mcse_complete_rp)
      for (k in 1:3) {
        row <- perf[experiment == "E2" & phenotype == ph & age == a &
                    regime == "uniform20" & method == methods[k]]
        add(paste(label, methods[k]), "mean_rp", row$mean_rp, cloud[k + 1L], 3, row$mcse_mean_rp)
      }
    }
    for (j in 1:2) {
      a <- c(10,20)[j]
      row <- trajectory[age == a]
      for (k in 1:3) {
        m <- c("k1", "k2", "k12")[k]
        add(paste("E2", ph, a), m, row[[m]], margins[(i - 1L) * 2L + j,k], 5, row[[paste0("mcse_", m)]])
      }
    }
    add(paste("E2", ph), "realized_liability", trajectory$realized_liability[1], .5695, 4)
    if (ph != "frailty") add(paste("E2", ph), "lifetime_rp", trajectory$lifetime_rp[1], .5754, 4)
  }
  add("E2 frailty 30", "k1", traj[phenotype == "frailty" & age == 30, k1], .12206, 5)
  add("E2 ltm 30", "k1", traj[phenotype == "ltm" & age == 30, k1], .10066, 5)
  row <- contrasts[contrast == "frailty minus ltm complete, age 5"]
  add("E2 frailty minus ltm 5", "difference", row$difference, -.4660, 4, row$mcse)
  add("E2 frailty minus ltm 5", "mcse", row$mcse, .0279, 4)
  cohort_rp <- rbind(c(.563,.577,.560), c(.574,.574,.560))
  for (i in 1:2) {
    ph <- c("ltm","rising_ltm")[i]
    for (g in 1:3) {
      a <- cfg$design$cohort_horizons[g]
      row <- traj[phenotype == ph & generation == g & age == a]
      add(paste("E3", ph, g), "complete_rp", row$complete_rp, cohort_rp[i,g], 3, row$mcse_complete_rp)
    }
  }
  for (j in 1:3) {
    a <- cfg$design$extended_ages[j]
    row <- traj[phenotype == "ltm" & generation == 3 & age == a]
    add(paste("E3 extended", a), "complete_rp", row$complete_rp, c(.560,.574,.575)[j], 3, row$mcse_complete_rp)
  }
  for (i in 1:2) {
    g <- c(1L,3L)[i]
    cloud <- if (g == 1L) c(.583,.575,.577) else c(.557,.555,.556)
    for (j in 1:3) {
      row <- perf[experiment == "E3" & phenotype == "rising_ltm" & generation == g &
                  regime == "uniform20" & method == methods[j]]
      add(paste("E3 rising_ltm", g, methods[j]), "mean_rp", row$mean_rp, cloud[j], 3, row$mcse_mean_rp)
    }
    row <- incidence[experiment == "E3" & phenotype == "rising_ltm" & generation == g &
                     selection == "explicit" & regime == "complete"]
    add(paste("E3 rising_ltm", g), "complete_joint_fraction", row$complete_joint_fraction,
        c(.01075,.00156)[i], 5, row$mcse_complete_joint / row$n)
  }
  row <- contrasts[contrast == "rising_ltm complete prevalence youngest minus oldest"]
  add("E3 rising_ltm youngest minus oldest", "difference", row$difference, -.0143, 4, row$mcse)
  add("E3 rising_ltm youngest minus oldest", "mcse", row$mcse, .0265, 4)
  for (i in 1:2) {
    a <- cfg$design$rare_ages[i]
    row <- incidence[experiment == "rare" & regime == "uniform20" & age == a]
    cloud <- if (a == 5) c(50.6,113.0,3.3) else c(348.2,145.9,25.2)
    for (j in 1:3) {
      m <- c("recorded_cases1", "recorded_cases2", "recorded_joint")[j]
      add(paste("rare uniform20", a), m, row[[m]], cloud[j], 1, row[[paste0("mcse_", m)]])
    }
    if (a == 5) add("rare uniform20 5", "median_recorded_joint", row$median_recorded_joint, 2, 0)
  }
  add("rare complete 5", "complete_target",
      targets[phenotype == "rare_cure" & age == 5 & regime == "complete", complete_target], .2864, 4)
  for (loss in c("complete","uniform20")) for (m in methods) {
    row <- perf[experiment == "rare" & age == 5 & regime == loss & method == m]
    add(paste("rare", loss, m, "5"), "covered_complete", row$covered_complete, 8, 0)
  }
  rbindlist(rows)
}
