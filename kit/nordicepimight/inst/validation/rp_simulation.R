# Synthetic point-estimator validation. Run with the installed kit:
# Rscript kit/nordicepimight/inst/validation/rp_simulation.R
# Sourcing this file defines the example functions without running the study.
library(data.table)
library(nordicepimight)

rp_sim_draws <- function(n) {
  list(z1 = rnorm(n), z2 = rnorm(n), loss = runif(n), loss_time = runif(n), death = runif(n))
}

# Construct the checked-input representation directly, with the same whole-day
# status dates and date-derived ages as the kit reader. p1 and p2 are nominal
# risks by age 20 in the absence of death. All random draws are per person.
rp_sim_inputs <- function(draws, p1 = 0.20, p2 = 0.10, rho = 0.45, followup = 20,
                          loss = 0, early = FALSE, mortality = 0) {
  z2 <- rho * draws$z1 + sqrt(1 - rho^2) * draws$z2
  days <- 20 * 365.25
  onset <- function(z, p) round(days * sqrt(pnorm(z, log.p = TRUE) / log1p(-p)))
  admin <- ceiling(followup * 365.25)
  loss_day <- ifelse(draws$loss < loss, round(days * draws$loss_time^(if (early) 2 else 1)), Inf)
  end <- pmin(loss_day, admin)
  death <- if (mortality > 0) round(days * log(draws$death) / log1p(-mortality)) else Inf
  birth <- as.IDate("1990-01-01")
  ids <- as.character(seq_along(z2))
  record <- function(dx) {
    time <- pmin(dx, death, end)
    data.table(id = ids, status = fifelse(dx == time, 1L, fifelse(death == time, 2L, 0L)),
               date = birth + as.integer(time), age = time / 365.25)
  }
  traits <- data.table(trait = c("A", "B"), file_path = c("A", "B"), exclude_trait2 = "none",
                       min_followup = NA_real_, max_followup = NA_real_)
  list(study = list(study_end = birth + admin, stratify = "birth_year"), traits = traits,
       pedigree = data.table(id = ids, mother = NA_character_, father = NA_character_,
                             birth_date = birth, birth_year = 1990L), population = ids,
       trait_data = list(A = record(onset(draws$z1, p1)), B = record(onset(z2, p2))))
}

rp_simulation <- function(replicates = 60L, n = 2500L) {
  scenarios <- data.table(
    scenario = c("complete", "moderate", "substantial", "early_loss", "short_followup",
                 "rare_margins", "negative_rho", "mortality"),
    p1 = c(rep(0.2, 5), 0.08, 0.2, 0.2), p2 = c(rep(0.1, 5), 0.03, 0.1, 0.1),
    rho = c(rep(0.45, 6), -0.25, 0.45), followup = c(20, 20, 20, 20, 12, 20, 20, 20),
    loss = c(0, 0.35, 0.65, 0.65, 0.65, 0.35, 0.35, 0.65), early = seq_len(8) == 4L,
    mortality = c(rep(0, 7), 0.15)
  )
  set.seed(17027)
  runs <- lapply(seq_len(replicates), function(i) {
    draws <- rp_sim_draws(n)
    rbindlist(lapply(seq_len(nrow(scenarios)), function(j) {
      settings <- as.list(scenarios[j, !"scenario"])
      observed <- do.call(rp_sim_inputs, c(list(draws), settings))
      estimate <- estimate_rp(observed, "A", "B", stratify = character(),
                              shared_observation = TRUE)
      settings$loss <- 0
      complete <- do.call(rp_sim_inputs, c(list(draws), settings))
      oracle <- estimate_rp(complete, "A", "B", methods = "prevalence", age = estimate$age[1L],
                            stratify = character())
      data.table(scenario = scenarios$scenario[j], age = estimate$age, method = estimate$method,
                 rp = estimate$rp, truth = oracle$rp, status = estimate$status)
    }))
  })
  results <- rbindlist(runs)
  results[, .(age = unique(age), reference = mean(truth), bias = mean(rp - truth, na.rm = TRUE),
              sd_rp = sd(rp, na.rm = TRUE), sd_difference = sd(rp - truth, na.rm = TRUE),
              estimated = sum(is.finite(rp)), boundary = sum(status == "boundary"),
              failed = sum(!is.finite(rp))), by = .(scenario, method)]
}

if (sys.nframe() == 0L) {
  setDTthreads(1)
  fwrite(rp_simulation(), file = "", sep = "\t")
}
