test_that("joint moments use overlapping text IDs and both relative-pair orientations", {
  ids <- c("001", "1", "1.0", "3", "4", "5")
  family <- c(1, 2, 1, 3, 2, 3)
  inputs <- list(pedigree = data.table(id = ids, mother = paste0("m", family),
                                       father = paste0("f", family)), study = list(max_degree = 3L))
  a <- stats::setNames(c(0.014, -0.006, 0.010, -0.018), ids[c(1, 2, 4, 5)])
  p <- stats::setNames(c(0.013, 0.003, -0.008, -0.008), ids[c(3, 2, 5, 6)])
  ped <- sandwich_pedigree(inputs, ids)
  explicit <- function(x, y) {
    xx <- yy <- numeric(length(ids))
    xx[match(names(x), ids)] <- x
    yy[match(names(y), ids)] <- y
    sum(rowsum(xx, family) * rowsum(yy, family))
  }
  va <- explicit(a, a)
  vp <- explicit(p, p)
  cov <- explicit(a, p)
  ap <- data.table(rhh = 0.53, variance_sandwich = va, variance_status = "ok")
  pp <- data.table(rp = 0.37, variance_sandwich = vp, l95_sandwich = 0.37 - 1.96 * sqrt(vp),
                   u95_sandwich = 0.37 + 1.96 * sqrt(vp), variance_status = "ok")
  calc <- function() biv_intervals(pp, ap, TRUE, TRUE, TRUE, ped, rev(a), p)
  fit <- calc()
  expect_equal(fit$cov_rhh_rp, cov, tolerance = 1e-10)
  expect_equal(vp, pedigree_variance(ped, p), tolerance = 1e-10)
  expect_equal(va, pedigree_variance(ped, a), tolerance = 1e-10)
  expect_equal(fit$residual_variance_sandwich, vp + va - 2 * cov, tolerance = 1e-10)
  expect_equal(fit$biv_h2_variance_sandwich,
               va / 0.37^2 + 0.53^2 * vp / 0.37^4 - 2 * 0.53 * cov / 0.37^3, tolerance = 1e-9)
  expect_true(fit$ratio_outside_unit)
  expect_equal(fit$residual_covariance, -0.16)
  expect_equal(fit$bivariate_heritability, 0.53 / 0.37)
  expect_true(fit$biv_h2_u95_sandwich > 1)
  scores <- align_biv_scores(a, p)
  expect_setequal(names(scores$p), ids)
  expect_equal(unname(scores$p["001"]), 0)
  expect_error(align_biv_scores(c(a, a[1]), p), "IDs")
  f <- function(h) (0.53 + h * scores$a) / (0.37 + h * scores$p)
  expect_lt(max(abs((f(1e-5) - f(-1e-5)) / 2e-5 -
                      (scores$a / 0.37 - 0.53 * scores$p / 0.37^2))), 1e-9)

  pp[, variance_sandwich := vp * 1.35]
  mismatch <- calc()
  expect_match(mismatch$joint_note, "disagree")
  expect_true(is.na(mismatch$biv_h2_se_sandwich) && is.na(mismatch$residual_se_sandwich))

  pp[, variance_sandwich := vp / 1000]
  bad <- calc()
  expect_identical(bad$joint_status, "incompatible_joint_covariance")
  expect_true(is.finite(bad$bivariate_heritability) && is.na(bad$residual_l95_sandwich))
})

test_that("ratio diagnostics distinguish weak, undefined, boundary and unavailable components", {
  ids <- letters[1:4]
  x <- list(pedigree = data.table(id = ids, mother = NA_character_, father = NA_character_))
  ped <- sandwich_pedigree(x, ids)
  s <- stats::setNames(c(0.01, -0.02, -0.01, 0.02), ids)
  t <- stats::setNames(c(0.02, -0.01, 0.01, -0.02), ids)
  a <- data.table(rhh = -0.2, variance_sandwich = sum(s^2), variance_status = "ok")
  p <- data.table(rp = 0.002, l95_sandwich = -0.06, u95_sandwich = 0.064,
                  variance_sandwich = sum(t^2), variance_status = "ok")
  calc <- function(ok = TRUE) biv_intervals(p, a, ok, TRUE, TRUE, ped, s, t)
  h <- calc()
  expect_equal(h$bivariate_heritability, -100)
  expect_true(h$weak_denominator && h$ratio_outside_unit && is.finite(h$biv_h2_se_sandwich))
  expect_equal(h$biv_h2_variance_status, "weak_denominator")
  expect_true(is.na(h$biv_h2_l95_sandwich) && is.finite(h$residual_l95_sandwich))
  expect_true(is.na(calc(FALSE)$residual_covariance))
  p[, rp := 0]
  expect_equal(calc()$biv_h2_variance_status, "zero_denominator")
  expect_true(is.na(calc()$bivariate_heritability))
  p[, `:=`(rp = 1e-16, k1 = 0.5, k2 = 0.25, k12 = 0.125)]
  expect_true(calc()$zero_denominator)
  p[, `:=`(rp = 1, k12 = 0.25, variance_status = "boundary", l95_sandwich = NA_real_)]
  h <- calc()
  expect_true(is.finite(h$residual_covariance) && is.na(h$residual_se_sandwich))
  expect_equal(h$joint_status, "rp_boundary")
  a[, rhh := NA_real_]
  expect_equal(calc()$joint_status, "missing_rhh")
  p[, rp := NA_real_]
  expect_equal(calc()$joint_status, "missing_rp")
})

test_that("eligibility, phenotype disagreement, and absence of overlap are distinguished", {
  pair <- data.table(person_id = c("a", "c"), time1 = c(2.2, 9), time2 = c(9, 9),
                     status1 = c(1L, 0L), status2 = c(0L, 0L))
  p1 <- data.table(person_id = c("a", "b", "c"), trait_age = c(2, 6, 9),
                   trait_status = c(1L, 1L, 0L))
  p2 <- data.table(person_id = c("a", "c"), trait_age = 9L, trait_status = 0L)
  groups <- list(pop1 = p1, cross = p1[1], pop2 = p2)
  expect_equal(biv_population(pair, groups, TRUE),
               list(status = "partial_overlap", n_genetic = 3L, n_overlap = 2L,
                    n_common_margins = 2L, n_cross = 1L))
  groups$pop1 <- copy(p1)[1, trait_status := 2L]
  expect_equal(biv_population(pair, groups, TRUE)$status, "incompatible_definitions")
  pair[, person_id := c("u", "v")]
  expect_equal(biv_population(pair, groups, TRUE)$status, "disjoint_populations")
})
