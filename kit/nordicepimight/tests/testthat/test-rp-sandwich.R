test_that("risk and correlation influences match case refits including fitted censoring", {
  inputs <- sandwich_pair_fixture()
  h <- 12L
  pair <- rp_pair(inputs, c("t1", "t2"), character())
  points <- estimate_synthetic_rp(inputs, "t1", "t2", age = h)
  engine <- epimight:::SandwichAnalysis$new()
  for (m in RP_METHODS) {
    row <- points[method == m]
    k <- c(row$k1, row$k2, row$k12)
    phi <- rp_risk_influence(pair, m, h, k, engine)
    psi <- rp_person_influence(pair, row)
    refit <- function(w) {
      v <- refit_risks(pair, h, m, w)
      c(v, tetrachoric_from_risks(v[1], v[2], v[3])$rp)
    }
    numeric_if <- case_differences(pair$person_id, refit)
    expect_lt(max(abs(cbind(phi, psi) - numeric_if)), 2e-8)
    expect_equal(unname(colSums(phi)), rep(0, 3), tolerance = 1e-12)
    expect_identical(names(psi), pair$person_id)
    expect_equal(row$variance_sandwich, sum(psi^2), tolerance = 1e-12)
    expect_equal(row$variance_status, "ok")
    expect_equal(row$l95_sandwich, row$rp - 1.96 * sqrt(sum(psi^2)))
    if (m == "holst_ipcw") {
      process <- rp_pair_weights(pair, h)
      expect_true(any(abs(psi[!process$resolved]) > 1e-6))
      expect_gt(length(unique(process$weight[process$resolved])), 1L)
    }
  }
})

test_that("equal-margin derivatives agree with an independent conditional-normal refit", {
  pair <- rp_pair(sandwich_pair_fixture(), c("t1", "t2"), character())
  pair[person_id == "010", `:=`(status1 = 0L, time1 = 13)]
  h <- 12L
  k <- refit_risks(pair, h, "prevalence", rep(1, nrow(pair)))
  expect_equal(unname(k[1]), unname(k[2]))
  point <- tetrachoric_from_risks(k[1], k[2], k[3])[, `:=`(method = "prevalence", age = h)]
  refit <- function(w) {
    v <- refit_risks(pair, h, "prevalence", w)
    discrepancy <- function(r) {
      f <- function(z) dnorm(z) * pnorm((qnorm(v[2]) - r * z) / sqrt(1 - r^2))
      integrate(f, -Inf, qnorm(v[1]), rel.tol = 1e-12)$value - v[3]
    }
    uniroot(discrepancy, c(-0.95, 0.95), tol = 1e-13)$root
  }
  expect_lt(max(abs(rp_person_influence(pair, point) - case_differences(pair$person_id, refit))),
            2e-8)
})

test_that("independent complete-person variance equals the full multinomial delta variance", {
  x <- estimate_synthetic_rp(complete_pair_fixture(), "t1", "t2", age = 12L)
  row <- x[method == "prevalence"]
  p <- c(row$p00, row$p10, row$p01, row$p11)
  cell_map <- rbind(c(0, 1, 0, 1), c(0, 0, 1, 1), c(0, 0, 0, 1))
  cov_k <- cell_map %*% (diag(p) - tcrossprod(p)) %*% t(cell_map) / row$n
  g <- c(row$drp_dk1, row$drp_dk2, row$drp_dk12)
  v <- drop(crossprod(g, cov_k %*% g))
  expect_equal(x$variance_sandwich, rep(v, 3), tolerance = 1e-12)
  expect_gt(abs(v - sum(diag(cov_k) * g^2)), 1e-3)
  expect_true(any(x$u95_sandwich > 1))
})

test_that("the pedigree sum aligns text IDs and includes precisely the selected kin degrees", {
  inputs <- list(pedigree = fixture_spec()$pedigree, study = list(max_degree = 3L))
  psi <- stats::setNames(c(0.12, -0.08, 0.03, -0.04, 0.02, -0.05), paste0("c", 1:6))
  within <- sum(combn(psi[1:3], 2, prod)) + sum(combn(psi[4:6], 2, prod))
  cousins <- sum(psi[1:3]) * sum(psi[4:6])
  for (degree in c(1L, 3L)) {
    inputs$study$max_degree <- degree
    ped <- sandwich_pedigree(inputs, names(psi))
    expected <- sum(psi^2) + 2 * (within + if (degree == 3L) cousins else 0)
    expect_equal(pedigree_variance(ped, rev(psi)), expected, tolerance = 5e-9)
  }
})

test_that("each phenotypic method includes full-sibling covariance in its returned variance", {
  x <- sandwich_pair_fixture()
  family <- rep(seq_len(ceiling(nrow(x$pedigree) / 2)), each = 2L, length.out = nrow(x$pedigree))
  x$pedigree[, `:=`(mother = paste0("m", family), father = paste0("f", family))]
  pair <- rp_pair(x, c("t1", "t2"), character())
  fit <- estimate_synthetic_rp(x, "t1", "t2", age = 12L)
  for (m in RP_METHODS) {
    row <- fit[method == m]
    psi <- rp_person_influence(pair, row)
    f <- x$pedigree$mother[match(names(psi), x$pedigree$id)]
    expect_equal(row$variance_sandwich, sum(rowsum(psi, f)^2), tolerance = 5e-8)
    expect_gt(abs(row$variance_sandwich - sum(psi^2)), 1e-6)
  }
})

test_that("unsupported intervals preserve the point and report the reason", {
  x <- complete_pair_fixture()
  x$pedigree[, father := NULL]
  res <- estimate_synthetic_rp(x, "t1", "t2", age = 12)
  expect_true(all(is.finite(res$rp)))
  expect_true(all(res$variance_status == "variance_failed"))
  expect_true(all(is.na(res$se_sandwich)))
  expect_match(res$variance_note[1], "parent columns")
  b <- rp_fixture(c(1, 0), c(2, 13), c(1, 0), c(3, 13))
  r <- estimate_synthetic_rp(b, "t1", "t2", age = 12)
  expect_true(all(r$rp == 1 & r$variance_status == "boundary" & is.na(r$l95_sandwich)))
  for (v in c(-0.01, 0, NaN)) {
    d <- sandwich_summary(0.4, "ok", NA_character_, v)
    expect_true(is.na(d$u95_sandwich))
    if (is.finite(v)) expect_equal(d$variance_sandwich, v)
    expect_equal(d$variance_status, if (is.nan(v)) "nonfinite_variance" else if (v < 0) {
      "negative_variance"
    } else {
      "zero_variance"
    })
  }
  expect_error(cif_influence_at(epimight:::SandwichAnalysis$new(), c(1, 3), c(1, 0), c(1, 1),
                                3, 0.2), "disagrees")
})
