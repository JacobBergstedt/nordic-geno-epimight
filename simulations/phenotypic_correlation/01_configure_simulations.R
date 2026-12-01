# Run from this directory via run_windows.py. The five-decimal Weibull parameters
# in the report are independent checks on the calibration, not numerical inputs.
calibrate_weibull <- function(trait, cure) {
  lower <- if (cure) qnorm(trait$K, lower.tail = FALSE) else -10
  hazard_at <- function(age) {
    goal <- trait$K * plogis((age - trait$midpoint) * trait$slope)
    error <- function(h) {
      f <- function(z) dnorm(z) * -expm1(-h * exp(z))
      integrate(f, lower, 10, rel.tol = 1e-13)$value - goal
    }
    uniroot(error, c(0, 100), tol = 1e-15)$root
  }
  h <- vapply(c(10, 20), hazard_at, numeric(1))
  shape <- log(h[2] / h[1]) / log(2)
  c(scale = 10 / h[1]^(1 / shape), shape = shape)
}

configure <- function(mode) {
  cfg <- yaml::read_yaml("config/pilot.yaml")
  for (name in names(cfg$traits)) {
    trait <- cfg$traits[[name]]
    for (family in c("cure", "pure")) {
      fields <- paste0(family, c("_scale", "_shape"))
      if (!all(fields %in% names(trait))) next
      values <- calibrate_weibull(trait, family == "cure")
      stopifnot(all(abs(values - unlist(trait[fields])) < 0.000005))
      trait[fields] <- as.list(unname(values))
    }
    cfg$traits[[name]] <- trait
  }
  if (mode == "smoke") {
    cfg$simulation[c("N", "G_sim", "G_ped", "G_pheno", "replicates",
                     "seed_base", "seed_step")] <- as.list(c(1000L, 4L, 3L, 1L, 1L, 42L, 0L))
    cfg$phenotypes <- cfg$phenotypes["robust_ltm"]
  }
  cfg
}

pilot_grid <- function(cfg, mode) {
  s <- cfg$simulation
  design <- cfg$design
  youngest <- s$G_ped - 1L
  cells <- function(experiment, phenotype, generation, age, regime,
                    selection = "explicit", admin = NULL) {
    x <- CJ(phenotype = phenotype, generation = generation, age = age, regime = regime,
            sorted = FALSE)
    x[, `:=`(experiment = experiment, selection = selection,
            admin_age = if (is.null(admin)) age else admin)]
    x
  }
  if (mode == "smoke") {
    return(cells("E1", "robust_ltm", youngest, design$censoring_age, c("complete", "early50")))
  }
  paired <- design$comparison_regimes
  cohorts <- seq.int(s$G_ped - s$G_pheno, youngest)
  stopifnot(length(cohorts) == length(design$cohort_horizons))
  admin_cells <- lapply(seq_along(cohorts), function(i) {
    strata <- c("ltm", "rising_ltm")
    age <- design$cohort_horizons[i]
    rbind(cells("E3", strata, cohorts[i], age, paired),
          cells("E3", strata, cohorts[i], age, "complete", "automatic"))
  })
  rbindlist(c(list(
    cells("E1", "robust_ltm", youngest, design$censoring_age, names(cfg$regimes)),
    cells("E2", c("ltm", "cure", "frailty"), youngest, design$mechanism_fit_ages, paired),
    cells("E3_extended", "ltm", youngest, design$extended_ages, paired,
          admin = max(design$extended_ages)),
    cells("rare", "rare_cure", youngest, design$rare_ages, paired)
  ), admin_cells))
}

population_traits <- function(cfg, phenotype, generation) {
  ph <- cfg$phenotypes[[phenotype]]
  pop <- cfg$populations[[ph$population]]
  traits <- unname(cfg$traits[pop$traits])
  for (j in 1:2) {
    if (!is.null(pop$common_ACE)) traits[[j]][c("A", "C", "E")] <- as.list(pop$common_ACE)
    if (!is.null(ph$susceptibility)) {
      index <- generation - (cfg$simulation$G_ped - cfg$simulation$G_pheno) + 1L
      traits[[j]]$K <- traits[[j]]$K * ph$susceptibility[index]
    }
  }
  components <- c("A", "C", "E")
  v1 <- unlist(traits[[1]][components])
  v2 <- unlist(traits[[2]][components])
  rho <- sum(sqrt(v1 * v2) * c(pop$rA, cfg$simulation$rC, cfg$simulation$rE)) /
    sqrt(sum(v1) * sum(v2))
  list(traits = traits, names = pop$traits, rho = rho, model = ph$model)
}
