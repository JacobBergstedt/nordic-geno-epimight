# Differentiate the closed form independently of EPIMIGHT's numerical Jacobian.
analytic_rhh_gradient <- function(k, rc) {
  t <- qnorm(k, lower.tail = FALSE)
  dt <- diag(-1 / dnorm(t))
  i <- dnorm(t[3]) / k[3]
  di <- c(0, 0, (t[3] - i) / k[3])
  u <- 1 - t[3] / i
  du <- -dt[3, ] / i + t[3] * di / i^2
  v <- t[1]^2 - t[2]^2
  dv <- 2 * t[1] * dt[1, ] - 2 * t[2] * dt[2, ]
  a <- sqrt(1 - u * v)
  da <- -(du * v + u * dv) / (2 * a)
  num <- t[1] - t[2] * a
  dnum <- dt[1, ] - dt[2, ] * a - t[2] * da
  den <- rc * (i + (i - t[3]) * t[2]^2)
  dden <- rc * (di + (di - dt[3, ]) * t[2]^2 + (i - t[3]) * 2 * t[2] * dt[2, ])
  (dnum - num * dden / den) / den
}

test_that("three native rhh partials agree with the differentiated closed form", {
  engine <- epimight:::SandwichAnalysis$new()
  for (k in list(c(0.12, 0.19, 0.22), c(0.31, 0.27, 0.18), c(0.008, 0.019, 0.09))) {
    expect_lt(max(abs(rhh_gradient(k, 0.25, engine) - analytic_rhh_gradient(k, 0.25))), 1e-6)
  }
})

test_that("stratified and directional rhh retains the native points, four ages and weighted CIFs", {
  s <- rhh_fixture()
  pipeline <- epimight::Pipeline$new(pool = s$cohort)
  for (traits in list(c("A", "B"), c("B", "A"))) {
    args <- rg_args("birth_year", traits[1], traits[2], "FS")
    native <- do.call(pipeline$run_rg, args)$results
    out <- estimate_rhh(s$inputs, traits[1], traits[2], "FS", s$cohort)
    expect_identical(out$birth_year, native$birth_year)
    ages <- c("age_kc", "age_kf", "age_h2_t1", "age_h2_t2")
    expect_equal(out[, ..ages], as.data.table(native)[, ..ages])
    expect_true(all(out$age_kc != out$age_kf))
    expect_equal(out$rhh, native$rg * sqrt(out$t1_h2 * out$t2_h2), tolerance = 1e-13)
    expect_true(all(out$variance_status == "ok"))
    expect_gt(max(abs(out$se_sandwich - out$rhh_se_native)), 1e-5)
    expect_equal(out$u95_sandwich, out$rhh + 1.96 * out$se_sandwich)
  }
})

test_that("rhh case perturbations refit three weighted CIFs and align overlapping cohorts", {
  s <- rhh_fixture()
  args <- rg_args("birth_year", "A", "B", "FS")
  pipeline <- epimight::Pipeline$new(pool = s$cohort)
  ttes <- lapply(rhh_cohorts(pipeline, args), function(x) x[birth_year == "1950"])
  # Disturb row order independently. A proband can contribute to all three inputs.
  ttes$cross <- ttes$cross[rev(seq_len(.N))]
  expect_true(any(ttes$cross$weight > 0 & ttes$cross$weight < 1))
  row <- estimate_rhh(s$inputs, "A", "B", "FS", s$cohort)[birth_year == "1950"]
  psi <- rhh_person_influence(row, ttes, args$relatedness)
  ages <- c(row$age_kc, row$age_kc, row$age_kf)
  calc <- epimight::GeneticCorrelationAnalysis$new()
  refit <- function(w) {
    aj <- function(tte, horizon) {
      weight <- w[tte$person_id] * (tte$weight %||% 1)
      survival <- 1
      risk <- 0
      for (t in sort(unique(tte$trait_age[tte$trait_age < horizon]))) {
        at <- tte$trait_age == t
        y <- sum(weight[tte$trait_age >= t])
        risk <- risk + survival * sum(weight[at & tte$trait_status == 1L]) / y
        survival <- survival * (1 - sum(weight[at & tte$trait_status != 0L]) / y)
      }
      risk
    }
    k <- mapply(aj, ttes, ages)
    calc$calculate_rg(1, k[1], k[2], k[3], 1, 1, 1, 1, 1, args$relatedness)$rhh
  }
  numeric_if <- drop(case_differences(names(psi), refit))
  expect_lt(max(abs(psi - numeric_if)), 1e-8)
  expect_lt(abs(sum(psi)), 1e-10)
  family <- s$inputs$pedigree$mother[match(names(psi), s$inputs$pedigree$id)]
  # With disjoint complete sibships the explicit pair formula is a sum of family squares.
  expect_equal(row$variance_sandwich, sum(rowsum(psi, family)^2), tolerance = 5e-8)
  expect_error(rhh_person_influence(row[, cross_cif := cross_cif + 0.01], ttes, 0.5), "disagrees")
})

test_that("unavailable native strata and pedigree failures are explicit", {
  s <- rhh_fixture()
  other <- copy(s$cohort[1])[, `:=`(trait = "unused", birth_year = "2000")]
  s$cohort <- rbind(s$cohort, other)
  s$cohort[birth_year == "1960", relatives_n_trait := 0L]
  s$inputs$pedigree[, father := NULL]
  x <- estimate_rhh(s$inputs, "A", "B", "FS", s$cohort)
  expect_setequal(x$birth_year, c("1950", "1960"))
  expect_true(x[birth_year == "1950", is.finite(rhh) & variance_status == "variance_failed"])
  expect_true(x[birth_year == "1960", is.na(rhh) & variance_status == "no_native_point"])
  expect_true(all(is.na(x$l95_sandwich)))
  s$inputs$study$stratify <- character()
  x <- estimate_rhh(s$inputs, "B", "A", "FS", s$cohort)
  expect_equal(nrow(x), 1L)
  expect_true(is.finite(x$rhh))
  expect_error(estimate_rhh(s$inputs, "A", "A", "FS", s$cohort), "distinct")
})
