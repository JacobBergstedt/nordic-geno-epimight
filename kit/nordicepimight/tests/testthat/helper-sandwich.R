# Daily times, two tied loss jumps, diagnoses, death, and a diagnosis at h.
sandwich_pair_fixture <- function() {
  rp_fixture(c(1, 0, 1, 2, 0, 0, 1, 1, 1, 1, 2), c(2, 4, 2, 6, 13, 13, 3, 12, 7.1, 5.5, 1.2),
             c(1, 0, 2, 1, 0, 1, 0, 0, 1, 0, 2), c(4, 4, 6, 3, 13, 8, 6, 13, 8.2, 13, 1.2))
}

# Slow reference refits. Each case multiplier perturbs all of that person's
# appearances. Rebuild every censor-risk denominator directly at the exact tie.
refit_risks <- function(pair, h, method, multiplier) {
  c1 <- with(pair, status1 == 1L & time1 < h)
  c2 <- with(pair, status2 == 1L & time2 < h)
  x <- cbind(c1, c2, c1 & c2)
  if (method == "prevalence") return(colSums(x * multiplier) / sum(multiplier))
  if (method == "holst_ipcw") {
    lost <- with(pair, (status1 == 0L & time1 < h) | (status2 == 0L & time2 < h))
    end <- with(pair, pmin(pmax(time1, time2), h))
    jumps <- sort(unique(end[lost]))
    survival <- vapply(jumps, function(t) {
      1 - sum(multiplier[lost & end == t]) / sum(multiplier[(end == t & lost) | end > t])
    }, numeric(1))
    w <- multiplier * (!lost) / vapply(end, function(t) prod(survival[jumps < t]), numeric(1))
    return(colSums(x * w) / sum(w))
  }
  cif <- function(time, status) {
    tte <- data.table(person_id = pair$person_id, trait_age = as.integer(pmin(time, h)),
                      trait_status = fifelse(time < h, status, 0L), weight = multiplier / 2)
    epimight::CumulativeIncidenceAnalysis$new()$run(tte = tte)[age == h, cif]
  }
  both <- rp_dual_endpoint(pair)
  c(cif(pair$time1, pair$status1), cif(pair$time2, pair$status2), cif(both$time, both$status))
}

case_differences <- function(ids, refit, step = 1e-5) {
  unit <- stats::setNames(rep(1, length(ids)), ids)
  t(vapply(seq_along(ids), function(i) {
    w <- unit
    w[i] <- 1 + step
    up <- refit(w)
    w[i] <- 1 - step
    (up - refit(w)) / (2 * step)
  }, numeric(length(refit(unit)))))
}

# A Step 2 synthetic pool: actual affected counts among the other three full
# siblings. The population ages differ by trait; familial weights include 1/3 and 2/3.
rhh_fixture <- function() {
  n <- 96L
  ids <- c("001", "1", "1.0", paste0("p", 4:n))
  family <- ceiling(seq_len(n) / 4)
  position <- rep(1:4, length.out = n)
  type <- (family - 1) %% 4L + 1L
  group <- rep(c("1950", "1960"), each = n / 2)
  ped <- data.table(id = ids, mother = paste0("m", family), father = paste0("f", family))
  record <- function(trait, affected, last) {
    x <- data.table(person_id = ids, trait = trait, trait_status = as.integer(affected),
                    trait_age = fifelse(affected, as.integer(2 + (seq_len(n) %% 5)), last),
                    relatives_kind = "FS", relatives_n = 3L, birth_year = group)
    x[!affected & seq_len(n) %% 7L == 0L, `:=`(trait_status = 2L, trait_age = 8L)]
    x[, relatives_n_trait := sum(trait_status == 1L) - as.integer(trait_status == 1L), by = family]
    x
  }
  pop <- rbind(record("A", position <= c(3, 2, 1, 0)[type], 12L),
               record("B", c(2, 1, 4, 3)[position] <= c(3, 2, 0, 1)[type], 17L))
  inputs <- list(traits = data.table(trait = c("A", "B")), pedigree = ped,
                 study = list(stratify = "birth_year", max_degree = 3L))
  list(inputs = inputs, cohort = pop)
}
