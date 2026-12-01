# Population probabilities use the same per-person shared observation day as the
# histories. Integration averages the three risks before the Nordic inversion.
legendre_rule <- function(n, lower, upper) {
  j <- seq_len(n - 1L)
  tri <- matrix(0, n, n)
  tri[cbind(j, j + 1L)] <- j / sqrt(4 * j^2 - 1)
  sol <- eigen(tri + t(tri), symmetric = TRUE)
  list(z = (lower + upper) / 2 + (upper - lower) / 2 * sol$values,
       w = (upper - lower) * sol$vectors[1, ]^2)
}

# Largest raw continuous age whose float32 transfer and rounded day are <= d.
# Adjacent float32 values meet at the midpoint. R rounds exact day ties to even.
continuous_cut <- function(d, dy) {
  x <- (d + 0.5) / dy
  nearest <- readBin(writeBin(x, raw(), size = 4), "numeric", n = length(x), size = 4)
  bin <- floor(log2(nearest))
  up <- 2^(bin - 23)
  down <- ifelse(nearest == 2^bin, up / 2, up)
  ifelse(round(nearest * dy) <= d, nearest + up / 2, nearest - down / 2)
}

ltm_curve <- function(pars, times, nodes) {
  marginal <- function(trait) {
    ifelse(times >= 0.01, trait$K * plogis((times - trait$midpoint) * trait$slope), 0)
  }
  k1 <- marginal(pars$traits[[1]])
  k2 <- marginal(pars$traits[[2]])
  joint <- k1 * k2
  positive <- k1 > 0 & k2 > 0
  a <- qnorm(k1[positive])
  b <- qnorm(k2[positive])
  # Plackett identity integrated from independence to the ACE correlation.
  rule <- legendre_rule(nodes, 0, pars$rho)
  for (i in seq_along(rule$w)) {
    rho <- rule$z[i]
    var <- 1 - rho^2
    density <- exp(-(a^2 - 2 * rho * a * b + b^2) / (2 * var)) / (2 * pi * sqrt(var))
    joint[positive] <- joint[positive] + rule$w[i] * density
  }
  cbind(k1, k2, k12 = joint)
}

weibull_curve <- function(pars, times, nodes, beta) {
  cure <- pars$model == "cure_frailty"
  family <- if (cure) "cure" else "pure"
  rules <- lapply(pars$traits, function(trait) {
    lower <- if (cure) qnorm(trait$K, lower.tail = FALSE) else -10
    legendre_rule(nodes, lower, 10)
  })
  a <- rules[[1]]
  b <- rules[[2]]
  rho <- pars$rho
  var <- 1 - rho^2
  density <- exp(-(outer(a$z^2, b$z^2, "+") - 2 * rho * outer(a$z, b$z)) / (2 * var)) /
    (2 * pi * sqrt(var))
  weights <- outer(a$w, b$w) * density
  marginal_weights <- lapply(rules, function(q) q$w * dnorm(q$z))
  cif <- function(t, j) {
    trait <- pars$traits[[j]]
    hazard <- (t / trait[[paste0(family, "_scale")]])^trait[[paste0(family, "_shape")]]
    -expm1(-outer(hazard, exp(beta * rules[[j]]$z)))
  }
  out <- matrix(NA_real_, length(times), 3L, dimnames = list(NULL, c("k1", "k2", "k12")))
  for (start in seq.int(1L, length(times), by = 512L)) {
    idx <- seq.int(start, min(start + 511L, length(times)))
    f1 <- cif(times[idx], 1L)
    f2 <- cif(times[idx], 2L)
    out[idx, ] <- cbind(f1 %*% marginal_weights[[1]], f2 %*% marginal_weights[[2]],
                       rowSums((f1 %*% weights) * f2))
  }
  out
}

population_targets <- function(cfg, requests, nodes = 96L) {
  s <- cfg$simulation
  dy <- s$days_per_year
  group_targets <- function(ph, g, cells) {
    pars <- population_traits(cfg, ph, g)
    last_days <- ceiling(cells$age * dy) - 1L
    last_loss <- round(s$loss_window * dy)
    days <- sort(unique(c(0:min(last_loss, max(last_days)), last_days)))
    t <- continuous_cut(days, dy)
    curve <- if (pars$model == "adult") ltm_curve(pars, t, nodes) else
      weibull_curve(pars, t, nodes, s$beta)
    rbindlist(lapply(seq_len(nrow(cells)), function(i) {
      last <- last_days[i]
      law <- cfg$regimes[[cells$regime[i]]]
      complete <- unname(curve[match(last, days), ])
      d <- days[days < last & days <= last_loss]
      cdf <- function(x) pmin(1, pmax(0, x / (s$loss_window * dy)))^(1 / law$exponent)
      mass <- law$fraction * (cdf(d + 0.5) - cdf(d - 0.5))
      recorded <- (1 - sum(mass)) * complete +
        colSums(curve[match(d, days), , drop = FALSE] * mass)
      invert <- function(p) nordicepimight::tetrachoric_from_risks(p[1], p[2], p[3])$rp
      complete_rp <- invert(complete)
      if (pars$model == "adult") stopifnot(abs(complete_rp - pars$rho) < 1e-11)
      data.table(age = cells$age[i], regime = cells$regime[i],
                 liability_target = pars$rho,
                 lifetime_target = if (pars$model == "frailty") NA_real_ else pars$rho,
                 complete_k1 = complete[1], complete_k2 = complete[2], complete_k12 = complete[3],
                 recorded_k1 = recorded[1], recorded_k2 = recorded[2], recorded_k12 = recorded[3],
                 complete_target = complete_rp, recorded_target = invert(recorded))
    }))
  }
  requests[, group_targets(.BY$phenotype, .BY$generation, .SD), by = .(phenotype, generation)]
}
