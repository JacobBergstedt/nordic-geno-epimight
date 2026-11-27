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

test_that("complete histories agree across methods including exact horizon and date ties", {
  inputs <- complete_pair_fixture()
  x <- estimate_synthetic_rp(inputs, "t1", "t2", age = 12)
  expect_equal(x$n, rep(8L, 3))
  expect_equal(x$k1, rep(4 / 8, 3))
  expect_equal(x$k2, rep(4 / 8, 3))
  expect_equal(x$k12, rep(3 / 8, 3))
  expect_equal(x$rp, rep(reference_tetrachoric(c(3, 1, 1, 3)), 3), tolerance = 1e-6)
  expect_equal(x[method == "holst_ipcw", .(n_resolved, weight_min, weight_max, weight_ess)],
               data.table(n_resolved = 8L, weight_min = 1, weight_max = 1, weight_ess = 8))
  pair <- rp_pair(inputs, c("t1", "t2"), character())
  dual <- rp_dual_endpoint(pair)
  expect_equal(dual$status, c(1, 1, 1, 2, 2, 0, 0, 0))
  expect_equal(dual$time, pmax(pair$time1, pair$time2))
  expect_equal(dual$time[1:3], as.numeric(round(c(6, 6, 4) * 365.25)) / 365.25)
})

test_that("unordered pairs, arbitrary input order, eligibility and stratum width are respected", {
  x <- complete_pair_fixture()
  expected <- estimate_synthetic_rp(x, "t1", "t2")
  for (path in names(x$trait_data)) x$trait_data[[path]] <- x$trait_data[[path]][rev(seq_len(.N))]
  x$pedigree <- x$pedigree[rev(seq_len(.N))]
  x$analyses <- rbind(x$analyses, x$analyses)
  expect_equal(estimate_synthetic_rp(x, "t2", "t1"), expected)
  expect_error(estimate_synthetic_rp(x, "t1", "t1"), "different traits")
  expect_error(estimate_rp(x, "t1", "t2", age = 1.5), "non-negative integer")
  expect_error(estimate_rp(x, "t1", "t2", methods = "unknown"), "methods must name")
  p <- names(x$trait_data)[1L]
  x$trait_data[[p]] <- rbind(x$trait_data[[p]], x$trait_data[[p]][1L])
  expect_error(estimate_synthetic_rp(x, "t1", "t2"), "duplicate person")

  args <- list(s1 = c(1, 0, 1, 0), a1 = c(2.2, 12.2, 2.2, 8.2), s2 = c(1, 0, 1, 0),
               a2 = c(3.2, 12.2, 3.2, 8.2), years = c(1990, 1990, 1991, 1991))
  inputs <- do.call(rp_fixture, args)
  years <- estimate_synthetic_rp(inputs, "t2", "t1", methods = "prevalence")
  expect_equal(years$birth_year, 1990:1991)
  expect_equal(years$age, c(12L, 8L))
  pooled <- estimate_synthetic_rp(inputs, "t1", "t2", "prevalence", stratify = character())
  expect_equal(pooled$n, 4L)
  expect_equal(pooled$age, 12L)
  expect_false("birth_year" %in% names(pooled))
  expect_equal(nrow(estimate_synthetic_rp(inputs, "t1", "t2", "prevalence", stratify = "sex")), 2L)
  by_both <- estimate_synthetic_rp(inputs, "t1", "t2", stratify = c("birth_year", "sex"))
  expect_equal(nrow(by_both), 12L)
  expect_true(all(by_both$n == 1))
  args$edit <- function(s) {
    s$plan$birth_year_bin <- 5L
    s
  }
  binned <- do.call(rp_fixture, args)
  expect_equal(estimate_synthetic_rp(binned, "t1", "t2", "prevalence")$n, 4L)
})

test_that("Holst weights use exact pair resolution, the left limit and one loss process", {
  inputs <- rp_fixture(c(1, 0, 1, 2, 0, 0), c(2, 4, 2, 6, 12, 12),
                       c(1, 0, 2, 1, 0, 1), c(4, 4, 6, 3, 12, 8))
  x <- estimate_synthetic_rp(inputs, "t1", "t2", "holst_ipcw", age = 12)
  # At 4 one pair completes, one is lost: G(4-) = 1, then 1 - 1/(6-1).
  # The four later completions receive weight 1.25.
  expect_equal(c(x$k1, x$k2, x$k12), c(2.25, 3.5, 1) / 6)
  expect_equal(x$rp, reference_tetrachoric(c(1.25, 1.25, 2.5, 1)), tolerance = 1e-6)
  expect_equal(x$n_resolved, 5L)
  expect_equal(c(x$weight_min, x$weight_median, x$weight_max), c(1, 1.25, 1.25))
  expect_equal(x$weight_ess, 6^2 / (1 + 4 * 1.25^2))
})

test_that("dual resolution preserves prior diagnoses and uses diagnosis before same-day exit", {
  # Known complete lives produce ordinary Step 0 first-event rows for each trait.
  # Death follows both, falls between them, precedes both, or ties a diagnosis.
  d <- c(2.75, 4.25, 2.25, 4.25, 3.25, Inf, Inf, Inf)
  c_end <- c(rep(11.25, 5), 2.25, 11.25, 3.25)
  dx1 <- c(1.25, 2.25, 6.25, 2.25, 3.25, 2.25, Inf, Inf)
  dx2 <- c(2.25, 6.25, 8.25, 4.25, 6.25, 2.25, Inf, 3.25)
  status <- function(dx) fifelse(dx <= pmin(d, c_end), 1L, fifelse(d <= c_end, 2L, 0L))
  inputs <- rp_fixture(status(dx1), pmin(dx1, d, c_end), status(dx2), pmin(dx2, d, c_end))
  pair <- rp_pair(inputs, c("t1", "t2"), character())
  dual <- rp_dual_endpoint(pair)
  expect_equal(rp_observation(pair, 10)$n, 0L)
  expect_equal(dual$status, c(1L, 2L, 2L, 1L, 2L, 1L, 0L, 0L))
  days <- round(c(2.25, 4.25, 2.25, 4.25, 3.25, 2.25, 11.25, 3.25) * 365.25)
  expect_equal(dual$time, days / 365.25)
  expect_equal(rp_pair_weights(pair, 10)$resolved, c(rep(TRUE, 7), FALSE))
})

test_that("population and dual CIFs use the same left limit at jumps and between rows", {
  inputs <- rp_fixture(c(1, 1, 0, 0, 0), c(1.25, 2.25, 1.25, 10.25, 10.25),
                       c(1, 2, 0, 1, 0), c(3.25, 3.25, 1.25, 4.25, 10.25))
  x <- estimate_synthetic_rp(inputs, "t1", "t2", "dual_cif", age = 5)
  expect_equal(c(x$k1, x$k2, x$k12), c(7 / 15, 1 / 2, 1 / 4))
  x <- estimate_synthetic_rp(inputs, "t1", "t2", "dual_cif", age = 3)
  expect_equal(c(x$k1, x$k2, x$k12), c(7 / 15, 0, 0))
  expect_equal(x$status, "constant_margin")
  x <- estimate_synthetic_rp(inputs, "t1", "t2", age = 11)
  expect_true(all(x$status == "unsupported_age"))
  expect_true(all(is.na(x$k12)))
  expect_equal(x$max_age, rep(10L, 3L))

  unequal <- rp_fixture(c(1, 1, 2), c(8.2, 2.2, 6.2), c(1, 0, 2), c(10.2, 12.2, 6.2))
  primary <- estimate_synthetic_rp(unequal, "t1", "t2")
  expect_equal(primary$age, rep(8L, 3))
  expect_true(all(primary$k2 == 0))
})

test_that("cached population CIFs require identical paired probands in each stratum", {
  s1 <- rep(c(1, 0, 1), 2)
  s2 <- rep(c(1, 0, 0), 2)
  inputs <- rp_fixture(s1, rep(c(2.25, 12.25, 5.25), 2), s2, rep(c(4.25, 12.25, 12.25), 2),
                       years = rep(1990:1991, each = 3))
  pair <- rp_pair(inputs, c("t1", "t2"), "birth_year")
  pool <- build_cohort(inputs)$cohort
  # A second relationship duplicates all the cohort rows.
  pool <- rbind(pool, copy(pool)[, relatives_kind := "HS"])
  pipeline <- suppressWarnings(epimight::Pipeline$new(pool = pool))
  do.call(pipeline$run_cif, cif_args("birth_year", "t1"))
  cache <- rp_cached_margin(pipeline, "t1", pair, 1L, "birth_year")
  expect_equal(sort(unique(cache$birth_year)), as.character(1990:1991))
  expect_equal(rp_cif_at_age(NULL, NULL, NULL, NULL, 5L, cache, list(birth_year = 1990)), 1 / 3)
  expect_null(rp_cached_margin(pipeline, "t2", pair, 2L, "birth_year"))
  for (h in c(5L, 6L)) {
    direct <- estimate_synthetic_rp(inputs, "t1", "t2", "dual_cif", age = h)
    cached <- estimate_synthetic_rp(inputs, "t1", "t2", "dual_cif", age = h, pipeline = pipeline)
    expect_equal(cached, direct)
    expect_equal(cached$n, c(3L, 3L))
  }
  for (p in names(inputs$trait_data)) inputs$trait_data[[p]] <- inputs$trait_data[[p]][id != "001"]
  inputs$population <- setdiff(inputs$population, "001")
  restricted <- rp_pair(inputs, c("t1", "t2"), "birth_year")
  matching <- rp_cached_margin(pipeline, "t1", restricted, 1L, "birth_year")
  expect_equal(unique(matching$birth_year), "1991")
  expect_equal(estimate_synthetic_rp(inputs, "t1", "t2", "dual_cif", age = 5, pipeline = pipeline),
               estimate_synthetic_rp(inputs, "t1", "t2", "dual_cif", age = 5))
  do.call(pipeline$run_cif, cif_args(character(), "t1"))
  expect_null(rp_cached_margin(pipeline, "t1", restricted, 1L, character()))
})

test_that("incompatible CIF estimates retain their risks", {
  inputs <- rp_fixture(c(0, 1, 2, 1, 2, 2, 1, 1), c(4, 5, 2, 5, 2, 2, 1, 9) + 0.25,
                       c(0, 0, 2, 1, 2, 2, 2, 0), c(4, 10, 2, 4, 2, 2, 2, 10) + 0.25)
  x <- estimate_synthetic_rp(inputs, "t1", "t2", "dual_cif", age = 8)
  expect_equal(c(x$k1, x$k2, x$k12), c(11 / 24, 1 / 8, 1 / 6))
  expect_equal(x$status, "incompatible_risks")
  expect_true(is.na(x$rp))
  expect_lt(x$p01, 0)
})

test_that("exact-date conflicts and observation definitions produce informative rows", {
  inputs <- rp_fixture(c(0, 2, 2, 1, 0), c(4.1, 6, 3, 2, 13),
                       c(0, 0, 1, 1, 0), c(4.2, 6, 3.1, 4, 13))
  x <- estimate_synthetic_rp(inputs, "t1", "t2", age = 12)
  expect_equal(x$n_incompatible, rep(3L, 3))
  expect_equal(x$status[2:3], rep("incompatible_observation", 2))
  expect_true(is.finite(x$k12[1L]))
  expect_true(all(is.na(x$k12[2:3])))
  early <- estimate_synthetic_rp(inputs, "t1", "t2", age = 2)
  expect_true(all(early$n_incompatible == 0L))
  unknown <- estimate_rp(inputs, "t1", "t2", age = 2)
  expect_true(all(unknown$status[2:3] == "unknown_observation"))
})

test_that("proband windows and hierarchy apply before pairing", {
  hierarchy <- function(action) {
    function(s) {
      s$traits[trait == "t1",
               `:=`(trait2 = "t2", exclude_trait2 = "before", trait2_action = action)]
      s
    }
  }
  args <- list(s1 = c(1, 0, 0), a1 = c(6, 12, 12), s2 = c(1, 0, 0), a2 = c(2, 12, 12))
  inputs <- do.call(rp_fixture, c(args, list(edit = hierarchy("competing"))))
  x <- estimate_synthetic_rp(inputs, "t1", "t2", age = 8)
  expect_equal(x$n_incompatible, rep(1L, 3))
  expect_match(x$note[2L], "1 non-death")
  inputs <- do.call(rp_fixture, c(args, list(edit = hierarchy("exclude"))))
  expect_equal(estimate_synthetic_rp(inputs, "t1", "t2", "prevalence")$n, 2L)
  args$years <- c(1990, 1990, 2010)
  args$edit <- function(s) {
    s$traits[trait == "t1", `:=`(min_followup = 20, max_followup = 8)]
    s
  }
  inputs <- do.call(rp_fixture, args)
  x <- estimate_synthetic_rp(inputs, "t1", "t2", "prevalence")
  expect_equal(x$n, c(2L, 0L))
  expect_equal(x$age, c(8L, NA_integer_))
  expect_equal(x$status[2L], "no_eligible_people")
})
