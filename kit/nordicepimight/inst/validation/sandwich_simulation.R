# Run against the installed kit. The Phase 2 generator supplies the diagnosis
# dates, common loss and checked inputs. No individual contributions are saved.
source(system.file("validation", "rp_simulation.R", package = "nordicepimight"), local = TRUE)

# Recorded-status population target under the exact day-rounding and tie rules.
# Average the conditional bivariate normal probabilities over the common exit day.
recorded_target <- function(loss, early, rho = 0.45) {
  if (loss == 0) return(rho)
  days <- 20 * 365.25
  m <- seq.int(0, days - 1)
  power <- if (early) 2 else 1
  mass <- loss * diff(c(0, ((utils::head(m, -1L) + 0.5) / days)^(1 / power), 1))
  mass[length(m)] <- mass[length(m)] + 1 - loss
  risk <- function(p) -expm1(log1p(-p) * ((m + 0.5) / days)^2)
  p <- risk(0.20)
  q <- risk(0.10)
  a <- qnorm(p)
  b <- qnorm(q)
  density <- function(r) {
    s <- 1 - r^2
    sum(mass * exp(-(a^2 - 2 * r * a * b + b^2) / (2 * s))) / (2 * pi * sqrt(s))
  }
  joint <- sum(mass * p * q) + integrate(Vectorize(density), 0, rho, rel.tol = 1e-10)$value
  tetrachoric_from_risks(sum(mass * p), sum(mass * q), joint)$rp
}

sandwich_simulation <- function(replicates = 100L, n = 1600L, seed = 30711L) {
  stopifnot(n %% 2L == 0L)
  set.seed(seed)
  regimes <- data.table(regime = c("complete", "moderate", "early"),
                        loss = c(0, 0.35, 0.65), early = c(FALSE, FALSE, TRUE))
  regimes[, recorded := mapply(recorded_target, loss, early)]
  family <- rep(seq_len(n / 2L), each = 2L)
  one <- function(draws, design, j) {
    settings <- regimes[j]
    inputs <- rp_sim_inputs(draws, loss = settings$loss, early = settings$early)
    if (design == "siblings") {
      inputs$pedigree[, `:=`(mother = paste0("m", family), father = paste0("f", family))]
    }
    x <- estimate_rp(inputs, "A", "B", age = 20L, stratify = character(), shared_observation = TRUE)
    x[, .(design, regime = settings$regime, method, rp, se_sandwich, l95_sandwich, u95_sandwich,
          variance_status, target = fifelse(method == "prevalence", settings$recorded, 0.45))]
  }
  runs <- lapply(seq_len(replicates), function(i) {
    draws <- rp_sim_draws(n)
    independent <- lapply(seq_len(nrow(regimes)), function(j) one(draws, "independent", j))
    draws$z1 <- (draws$z1 + rnorm(n / 2L)[family]) / sqrt(2)
    draws$z2 <- (draws$z2 + rnorm(n / 2L)[family]) / sqrt(2)
    siblings <- lapply(seq_len(nrow(regimes)), function(j) one(draws, "siblings", j))
    rbindlist(c(independent, siblings))
  })
  rbindlist(runs)[, .(
    replicates = .N, finite_points = sum(is.finite(rp)), intervals = sum(variance_status == "ok"),
    boundary = sum(variance_status == "boundary"), target = unique(target),
    mean_rp = mean(rp, na.rm = TRUE), empirical_sd = sd(rp, na.rm = TRUE),
    mean_se = mean(se_sandwich, na.rm = TRUE),
    coverage = mean(l95_sandwich <= target & target <= u95_sandwich, na.rm = TRUE),
    coverage_complete = mean(l95_sandwich <= 0.45 & 0.45 <= u95_sandwich, na.rm = TRUE)
  ), by = .(design, regime, method)]
}

if (sys.nframe() == 0L) {
  setDTthreads(1)
  pedigreegraph::configure_threads(1)
  fwrite(sandwich_simulation(), file = "", sep = "\t")
}
