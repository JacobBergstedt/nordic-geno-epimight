prepare_generation <- function(population, generation_id, draws, cfg, phenotype) {
  people <- population$people[generation == generation_id]
  matched <- draws[match(people$id, draws$id)]
  stopifnot(identical(people$id, matched$id), nrow(people) == cfg$simulation$N)
  ids <- as.character(people$id)
  pars <- population_traits(cfg, phenotype, generation_id)
  p <- population$pedigree
  birth <- p$birth_date[match(ids, p$id)]
  stopifnot(!anyNA(birth), length(unique(birth)) == 1L)
  onset1 <- onset_days(people$t1, cfg)
  onset2 <- onset_days(people$t2, cfg)
  lifetime <- if (pars$model == "frailty") NA_real_ else
    correlation_from_counts(case_counts(is.finite(onset1), is.finite(onset2)), length(ids))
  list(pedigree = p, ids = ids, birth = birth, draws = matched, onset1 = onset1,
       onset2 = onset2, realized = cor(people$liability1, people$liability2),
       theoretical = pars$rho, lifetime = lifetime, trait_names = pars$names)
}

complete_reference <- function(cohort, age, days_per_year) {
  cutoff <- age * days_per_year
  counts <- case_counts(cohort$onset1 < cutoff, cohort$onset2 < cutoff)
  n <- length(cohort$ids)
  data.table(age = age, n = n, complete_cases1 = counts[1], complete_cases2 = counts[2],
             complete_joint = counts[3], complete_rp = correlation_from_counts(counts, n),
             lifetime_rp = cohort$lifetime, realized_liability = cohort$realized,
             theoretical_liability = cohort$theoretical)
}

prepare_inputs <- function(cohort, cfg, regime, admin_age) {
  s <- cfg$simulation
  loss <- loss_days(cohort$draws, cfg, regime)
  admin <- ceiling(admin_age * s$days_per_year)
  end <- pmin(loss, admin)
  record <- function(dx) observe_trait(dx, end, cohort$ids, cohort$birth, s$days_per_year)
  # Stable A/B keys preserve trait order through estimate_rp's sort.
  traits <- data.table(trait = c("A", "B"), file_path = c("A", "B"), exclude_trait2 = "none",
                       min_followup = NA_real_, max_followup = NA_real_)
  inputs <- list(study = list(study_end = max(cohort$birth) + as.integer(admin),
                              stratify = character(), max_degree = s$max_degree),
                 pedigree = cohort$pedigree, population = cohort$ids, traits = traits,
                 trait_data = list(A = record(cohort$onset1), B = record(cohort$onset2)))
  list(inputs = inputs, loss = loss)
}
