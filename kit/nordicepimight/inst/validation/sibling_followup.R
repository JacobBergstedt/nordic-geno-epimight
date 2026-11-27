# One additional complete-observation design, using the Phase 3 full-sibling model.
source(system.file("validation", "rp_simulation.R", package = "nordicepimight"), local = TRUE)

sibling_followup <- function(replicates = 400L, n = 1600L, seed = 41023L) {
  set.seed(seed)
  family <- rep(seq_len(n / 2L), each = 2L)
  fits <- rbindlist(lapply(seq_len(replicates), function(i) {
    draws <- rp_sim_draws(n)
    draws$z1 <- (draws$z1 + rnorm(n / 2L)[family]) / sqrt(2)
    draws$z2 <- (draws$z2 + rnorm(n / 2L)[family]) / sqrt(2)
    x <- rp_sim_inputs(draws)
    x$pedigree[, `:=`(mother = paste0("m", family), father = paste0("f", family))]
    fit <- estimate_rp(x, "A", "B", age = 20L, stratify = character(), shared_observation = TRUE)
    # Independent check using disjoint sibship score totals and the complete binary table.
    dx <- vapply(x$trait_data, function(z) z$status == 1L & z$age < 20, logical(n))
    k <- c(fit$k1[1], fit$k2[1], fit$k12[1])
    g <- c(fit$drp_dk1[1], fit$drp_dk2[1], fit$drp_dk12[1])
    psi <- drop(sweep(cbind(dx, dx[, 1] & dx[, 2]), 2L, k) %*% g) / n
    explicit <- sum(rowsum(psi, family)^2)
    fit[, .(method, rp, se_sandwich, l95_sandwich, u95_sandwich,
            gap = abs(variance_sandwich - explicit))]
  }))
  fits[, .(replicates = .N, finite = sum(is.finite(se_sandwich)), mean_rp = mean(rp),
           empirical_sd = sd(rp), mean_se = mean(se_sandwich), se_sd_ratio = mean(se_sandwich) /
             sd(rp), coverage = mean(l95_sandwich <= 0.45 & u95_sandwich >= 0.45),
           max_variance_gap = max(gap)), by = method]
}

if (sys.nframe() == 0L) {
  setDTthreads(1)
  pedigreegraph::configure_threads(1)
  fwrite(sibling_followup(), file = "", sep = "\t")
}
