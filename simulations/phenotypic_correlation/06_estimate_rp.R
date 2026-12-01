recorded_counts <- function(histories, age) {
  case_counts(histories$A$status == 1L & histories$A$age < age,
              histories$B$status == 1L & histories$B$age < age)
}

fit_cell <- function(cohort, cfg, cell) {
  dy <- cfg$simulation$days_per_year
  age <- cell$age
  cutoff_day <- age * dy
  observed <- prepare_inputs(cohort, cfg, cell$regime, cell$admin_age)
  counts <- recorded_counts(observed$inputs$trait_data, age)
  ref <- complete_reference(cohort, age, dy)
  requested_age <- if (cell$selection == "explicit") age else NULL
  fit <- nordicepimight::estimate_rp(observed$inputs, "A", "B", age = requested_age,
                                    stratify = character(), shared_observation = TRUE)
  stopifnot(nrow(fit) == 3L, all(fit$n == ref$n), all(fit$age == age),
            all(is.na(fit$n_incompatible) | fit$n_incompatible == 0L))
  if (cell$regime == "complete") {
    stopifnot(isTRUE(all.equal(fit$rp, rep(ref$complete_rp, 3), tolerance = 1e-10)))
  }
  recorded <- fit[method == "prevalence"]
  stopifnot(max(abs(c(recorded$k1, recorded$k2, recorded$k12) - counts / ref$n)) < 1e-14)
  fit[, `:=`(trait1 = cohort$trait_names[1], trait2 = cohort$trait_names[2],
             recorded_cases1 = counts[1], recorded_cases2 = counts[2], recorded_joint = counts[3],
             assigned_loss = sum(is.finite(observed$loss)),
             lost_before_age = sum(observed$loss < cutoff_day))]
  for (col in setdiff(names(ref), c("age", "n"))) set(fit, j = col, value = ref[[col]])
  for (col in setdiff(names(cell), "age")) set(fit, j = col, value = cell[[col]])
  fit
}

run_replicate <- function(cfg, mode, r, work) {
  s <- cfg$simulation
  seed <- s$seed_base + s$seed_step * r
  dir <- file.path(work, sprintf("r%03d", r))
  dir.create(dir, showWarnings = FALSE)
  transfer <- run_simace(cfg, seed, dir)
  grid <- pilot_grid(cfg, mode)
  estimates <- list()
  trajectories <- list()
  incidence <- list()
  for (ph in unique(grid$phenotype)) {
    pop <- read_population(cfg, ph, dir)
    draws <- loss_draws(pop$people$id, seed + s$loss_seed_offset)
    for (g in unique(grid[phenotype == ph, generation])) {
      cells <- grid[phenotype == ph & generation == g]
      cohort <- prepare_generation(pop, g, draws, cfg, ph)
      estimates <- c(estimates, lapply(seq_len(nrow(cells)), function(i) fit_cell(cohort, cfg, cells[i])))
      ages <- unique(c(cells$age, if (any(cells$experiment == "E2")) cfg$design$mechanism_reference_ages))
      if (any(cells$experiment == "E2")) {
        reference_ages <- cfg$design$mechanism_reference_ages
        for (reg in cfg$design$comparison_regimes) {
          h <- prepare_inputs(cohort, cfg, reg, max(reference_ages))$inputs$trait_data
          incidence[[length(incidence) + 1L]] <- rbindlist(lapply(reference_ages, function(a) {
            counts <- recorded_counts(h, a)
            data.table(phenotype = ph, generation = g, age = a, regime = reg,
                       cases1 = counts[1], cases2 = counts[2], joint = counts[3])
          }))
        }
      }
      reference <- rbindlist(lapply(sort(ages), function(a) complete_reference(cohort, a, s$days_per_year)))
      reference[, `:=`(phenotype = ph, generation = g)]
      trajectories[[length(trajectories) + 1L]] <- reference
    }
  }
  results <- list(estimates = rbindlist(estimates), trajectories = rbindlist(trajectories),
                  transfer = transfer)
  if (length(incidence)) results$mechanism_counts <- rbindlist(incidence)
  lapply(results, function(x) {
    x[, `:=`(replicate = r, seed = seed)]
    setcolorder(x, c("replicate", "seed"))
    x[]
  })
}
