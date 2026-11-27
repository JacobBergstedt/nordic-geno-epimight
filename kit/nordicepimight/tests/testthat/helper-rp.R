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
