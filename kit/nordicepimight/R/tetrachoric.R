# Invert the bivariate normal probability of a double diagnosis. All three risks
# refer to the same people and horizon. Keep even an incompatible input table.
tetrachoric_from_risks <- function(k1, k2, k12) {
  args <- list(k1, k2, k12)
  scalar <- function(x) length(x) == 1L && (is.numeric(x) || identical(x, NA))
  if (!all(vapply(args, scalar, logical(1)))) {
    stop("k1, k2 and k12 must each be one numeric probability", call. = FALSE)
  }
  k1 <- as.double(k1)
  k2 <- as.double(k2)
  k12 <- as.double(k12)
  upper <- min(k1, k2)
  largest <- max(k1, k2)
  out <- data.table(k1 = k1, k2 = k2, k12 = k12, p00 = (1 - largest) - (upper - k12),
                    p10 = k1 - k12, p01 = k2 - k12, p11 = k12,
                    tau1 = NA_real_, tau2 = NA_real_, rp = NA_real_, root_error = NA_real_,
                    drp_dk1 = NA_real_, drp_dk2 = NA_real_, drp_dk12 = NA_real_,
                    status = "ok", note = NA_character_)
  fail <- function(code, message) out[, `:=`(status = code, note = message)][]
  k <- c(k1, k2, k12)
  if (any(!is.finite(k) | k < 0 | k > 1)) {
    return(fail("invalid_probability", "risks must be finite and in [0, 1]"))
  }
  out[, `:=`(tau1 = stats::qnorm(k1, lower.tail = FALSE),
             tau2 = stats::qnorm(k2, lower.tail = FALSE))]
  lower <- max(0, upper - (1 - largest))
  # Forming the lower bound uses both rounded margins. An empty 00 cell
  # can appear on either side of zero (e.g. 0.4, 0.8, 0.2). Distinguish
  # that arithmetic ambiguity explicitly. Keep the supplied risks and residual.
  roundoff <- .Machine$double.eps * (k1 + k2 + k12) / 2
  near_lower <- lower > 0 && largest < 1 && abs(lower - k12) <= roundoff &&
    abs(lower - k12) < abs(upper - k12)
  if ((k12 < lower && !near_lower) || k12 > upper) {
    return(fail("incompatible_risks", "joint risk is outside the Frechet bounds"))
  }
  if (k1 %in% c(0, 1) || k2 %in% c(0, 1)) {
    return(fail("constant_margin", "a constant diagnostic status leaves rp unidentified"))
  }
  if (k12 == lower || k12 == upper) {
    out[, `:=`(rp = if (k12 == lower) -1 else 1, root_error = 0)]
    return(fail("boundary", "joint risk is on a Frechet bound"))
  }
  if (near_lower) {
    out[, `:=`(rp = -1, root_error = lower - k12)]
    return(fail("boundary", "lower Frechet boundary within floating-point precision of the risks"))
  }

  # Plackett's derivative d Phi2 / d rho = phi2. Substituting rho = -cos(angle)
  # removes the singularity at +/-1. Integrating from the nearer probability bound
  # avoids subtracting two nearly equal normal CDFs for rare outcomes.
  a <- -out$tau1
  b <- -out$tau2
  integrand <- function(angle) {
    exp(-((a + b) / sin(angle / 2))^2 / 8 - ((a - b) / cos(angle / 2))^2 / 8) / (2 * pi)
  }
  from_lower <- k12 - lower <= upper - k12
  discrepancy <- function(angle) {
    left <- if (from_lower) 0 else angle
    right <- if (from_lower) angle else pi
    mass <- stats::integrate(integrand, left, right, rel.tol = 1e-11, abs.tol = 0)$value
    if (from_lower) mass - (k12 - lower) else (upper - k12) - mass
  }
  root <- tryCatch(stats::uniroot(discrepancy, c(0, pi), f.lower = lower - k12,
                                  f.upper = upper - k12, tol = 1e-13, check.conv = TRUE),
                   error = identity)
  if (inherits(root, "error")) return(fail("numerical_failure", conditionMessage(root)))
  rho <- -cos(root$root)
  out[, root_error := root$f.root]
  if (abs(rho) >= 1 || !is.finite(root$f.root) ||
        abs(root$f.root) > 1e-8 * min(k12 - lower, upper - k12)) {
    return(fail("numerical_failure", "interior solution could not be resolved to tolerance"))
  }
  s <- sqrt((1 - rho) * (1 + rho))
  density <- stats::dnorm(a) * stats::dnorm((b - rho * a) / s) / s
  out[, rp := rho]
  if (is.finite(1 / density)) {
    out[, `:=`(drp_dk1 = -stats::pnorm((b - rho * a) / s) / density,
               drp_dk2 = -stats::pnorm((a - rho * b) / s) / density, drp_dk12 = 1 / density)]
  } else {
    out[, note := "gradient exceeds numerical range"]
  }
  out[]
}
