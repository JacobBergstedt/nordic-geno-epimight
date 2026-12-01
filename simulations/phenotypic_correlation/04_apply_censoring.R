# Ordered eligible numeric IDs get paired assignment and timing uniforms.
# A distinct R seed stream is used for each independent simulation replicate.
loss_draws <- function(ids, seed) {
  stopifnot(!anyDuplicated(ids))
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  data.table(id = sort(ids), assignment = runif(length(ids)), timing = runif(length(ids)))
}

loss_days <- function(draws, cfg, regime) {
  law <- cfg$regimes[[regime]]
  s <- cfg$simulation
  fifelse(draws$assignment < law$fraction,
          round(s$days_per_year * s$loss_window * draws$timing^law$exponent), Inf)
}

onset_days <- function(x, cfg) {
  s <- cfg$simulation
  fifelse(is.finite(x) & x < s$no_onset, round(x * s$days_per_year), Inf)
}

observe_trait <- function(onset, end, ids, birth, days_per_year) {
  day <- pmin(onset, end)
  data.table(id = ids, status = as.integer(onset <= end), date = birth + as.integer(day),
             age = day / days_per_year)
}

case_counts <- function(a, b) {
  c(cases1 = sum(a), cases2 = sum(b), joint = sum(a & b))
}

correlation_from_counts <- function(counts, n) {
  risks <- counts / n
  nordicepimight::tetrachoric_from_risks(risks[1], risks[2], risks[3])$rp
}
