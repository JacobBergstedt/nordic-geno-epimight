# Independent conditional-normal integration and optimization of the binary
# multinomial likelihood. The binary MLE thresholds are the observed margins.
reference_tetrachoric <- function(cells) {
  p <- cells / sum(cells) # order 00, 10, 01, 11
  k1 <- p[2L] + p[4L]
  k2 <- p[3L] + p[4L]
  objective <- function(rho) {
    conditional <- function(z) dnorm(z) * pnorm((qnorm(k2) - rho * z) / sqrt(1 - rho^2))
    joint <- integrate(conditional, -Inf, qnorm(k1), rel.tol = 1e-11)$value
    fitted <- c(1 - k1 - k2 + joint, k1 - joint, k2 - joint, joint)
    if (any(fitted <= 0)) return(Inf)
    -sum(cells * log(fitted))
  }
  optimize(objective, c(-0.95, 0.95), tol = 1e-9)$minimum
}

# These simulated cohorts use one observed population and one loss process from birth.
estimate_synthetic_rp <- function(...) estimate_rp(..., shared_observation = TRUE)

# Write ordinary synthetic site files and pass through the kit's check reader.
# No parent links are needed. Ages are converted to whole-day status dates.
rp_fixture <- function(s1, a1, s2, a2, years = rep(1990L, length(s1)), edit = identity) {
  checked <- check_fixture(function(spec) {
    ids <- sprintf("%03d", seq_along(s1))
    spec$pedigree <- data.table(
      id = ids, mother = NA_character_, father = NA_character_,
      sex = rep_len(1:2, length(ids)), birth_date = paste0(years, "-01-01")
    )
    spec$trait_files <- list(t1.tsv = data.table(id = ids, status = s1, age = a1),
                             t2.tsv = data.table(id = ids, status = s2, age = a2))
    spec$plan$birth_year_bin <- 1L
    edit(spec)
  })
  stopifnot(!has_stop(checked$findings))
  checked$inputs
}

complete_pair_fixture <- function() {
  # Both orders, simultaneous diagnoses, death between and before, and a
  # diagnosis precisely at the requested horizon (12 * 365.25 whole days).
  rp_fixture(c(1, 1, 1, 1, 2, 0, 0, 1), c(2, 6, 4, 4, 3, 13, 13, 12),
             c(1, 1, 1, 2, 2, 1, 0, 0), c(6, 2, 4, 6, 3, 3, 13, 13))
}
