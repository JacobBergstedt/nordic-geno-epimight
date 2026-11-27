test_that("the optional workflow writes local results, tracks reruns and rebuilds a safe export", {
  script <- system.file("validation", "bivariate_example.R", package = "nordicepimight")
  source(script, local = TRUE)
  site <- write_bivariate_example(tempfile("bivariate-site-"), families = 96L)
  plan_file <- file.path(dirname(site), "plan", "bivariate.tsv")
  spec <- fread(plan_file)
  blocked <- copy(spec[1])[, `:=`(parameters = "residual_covariance", methods = "prevalence",
                                  age = 14L, compatible = FALSE)]
  parents <- copy(spec[1])[, `:=`(relationship = "PO", parameters = "residual_covariance",
                                  methods = "prevalence")]
  fwrite(rbind(spec, blocked, parents), plan_file, sep = "\t", na = "NA")
  out <- tempfile("bivariate-out-")
  args <- c(site, out)
  quiet <- function(f) invisible(utils::capture.output(f))
  quiet(run_step("check", function(path, root, dir) run_check(path, root, dir, skip_pedsum), args))
  for (step in STEPS[-1]) quiet(run_step(step, step_functions()[[step]], args))
  read <- function(name) fread(file.path(out, paste0(name, ".tsv")))
  p <- read("rp")
  a <- read("rhh")
  b <- read("biv")
  jobs <- fread(file.path(out, "3_epimight", "jobs.tsv"))
  expect_equal(jobs[kind == "rp", .N], 5L)
  expect_equal(jobs[kind == "rhh", .N], 5L)
  expect_equal(uniqueN(p, by = c("trait1", "trait2", "requested_age", "method", "birth_year")),
               nrow(p))
  expect_equal(nrow(b), 45L)
  rejected <- b[requested_age == 14L]
  expect_true(all(rejected$compatibility == "declared_incompatible"))
  expect_true(all(is.na(rejected$residual_covariance)) && any(is.finite(rejected$rp)))
  expect_true(all(rejected$biv_h2_variance_status == "not_requested"))
  expect_equal(nrow(a), 15L)
  expect_true(all(is.na(b[relationship == "PO", rhh])))
  expect_true(any(b[relationship == "PO", is.finite(rp) & joint_status == "missing_rhh"]))
  expect_setequal(unique(b$birth_year), 1990:1992)
  expect_true(any(b$cif_ages_differ & is.finite(b$residual_covariance), na.rm = TRUE))
  expect_true(any(!is.finite(b$rp) & b$joint_status == "missing_rp"))
  expect_true(any(b$index_trait == "autism" & b$relatives_trait == "ADHD"))
  expect_false(any(c("id", "person_id", "psi", "weight") %in% names(b)))
  export <- file.path(out, "6_export")
  expect_setequal(list.files(export), c(EXPORT_TABLES, "run.yaml", "report.html", "DONE"))
  expect_null(yaml::read_yaml(file.path(export, "run.yaml"))$bivariate)
  has_section <- function(dir) {
    html <- readLines(file.path(dir, "report.html"))
    any(grepl("Site-local covariance results", html, fixed = TRUE))
  }
  expect_true(has_section(out))
  expect_false(has_section(export))
  expect_false("ID" %chin% fread(file.path(export, "cohort_summary.tsv"))$trait)

  summary <- file.path(out, "cohort_summary.tsv")
  expect_identical(unname(tools::md5sum(summary)),
                   unname(tools::md5sum(file.path(out, "2_cohort", "cohort_summary.tsv"))))
  expected <- tools::md5sum(file.path(out, paste0(BIV_TABLES, ".tsv")))
  quiet(run_step("tables", run_tables, args))
  expect_identical(tools::md5sum(names(expected)), expected)
  expect_false(file.exists(file.path(out, "report.html")) || dir.exists(export))
  quiet(run_step("epimight", run_epimight, args))
  expect_false(any(file.exists(names(expected))))
  quiet(run_step("tables", run_tables, args))
  expect_identical(tools::md5sum(names(expected)), expected)
  cat("\n", file = plan_file, append = TRUE)
  expect_true(normalizePath(plan_file) %in% changed_inputs(site, out))
  expect_error(run_step("tables", run_tables, args), "inputs differ")
})

test_that("partially overlapping fitted cohorts reproduce the explicit sibship cross-product", {
  source(system.file("validation", "bivariate_example.R", package = "nordicepimight"), local = TRUE)
  site <- write_bivariate_example(tempfile("overlap-"))
  inputs <- check_inputs(site, dirname(site), skip_pedsum)$inputs
  strata <- inputs$study$stratify
  pair <- rp_pair(inputs, c("ADHD", "autism"), strata)[birth_year == 1990L]
  # Every fourth eligible person is absent from the phenotypic fit only.
  pair <- pair[seq_len(.N) %% 4L != 0L]
  p <- rp_estimates(inputs, "ADHD", "autism", "prevalence", NULL, strata, TRUE, NULL, pair)
  p <- p[birth_year == 1990L][, shared_observation := TRUE]
  pool <- build_cohort(inputs)$cohort
  pipeline <- epimight::Pipeline$new(pool = pool)
  group <- rhh_cohorts(pipeline, rg_args(strata, "ADHD", "autism", "FS"))
  group <- lapply(group, function(tte) tte[birth_year == 1990L])
  a <- estimate_rhh(inputs, "ADHD", "autism", "FS", pool, pipeline)[birth_year == 1990L]
  request <- inputs$biv_plan[trait == "ADHD" & relatives_trait == "autism" & is.na(age) &
                               method == "prevalence" & parameter %chin% BIV_PARAMETERS[3:4]]
  fit <- biv_stratum(inputs, pair, group, p, a, request)
  expect_equal(fit$compatibility, "partial_overlap")
  expect_equal(fit$n_common_margins, nrow(pair))
  expect_equal(fit$n_overlap, nrow(pair))
  expect_gt(fit$n_genetic, fit$n_overlap)
  expect_equal(fit$joint_status, "ok")

  # Independently group real component scores by mother, then sum family products.
  ped <- sandwich_pedigree(inputs, group$pop1$person_id)
  family_score <- function(score) {
    parents <- inputs$pedigree$mother[match(names(score), inputs$pedigree$id)]
    data.table(family = parents, score = unname(score))[, .(total = sum(score)), by = family]
  }
  ga <- family_score(rhh_person_influence(a, group, a$relatedness))
  ph <- family_score(rp_person_influence(pair, p, ped$engine))
  both <- merge(ga, ph, by = "family", all = TRUE)
  cov <- sum(both$total.x * both$total.y, na.rm = TRUE)
  expect_equal(fit$cov_rhh_rp, cov, tolerance = 1e-10)
  expect_equal(fit$residual_variance_sandwich,
               sum(ga$total^2) + sum(ph$total^2) - 2 * cov, tolerance = 1e-10)
  h <- a$rhh / p$rp
  ratio_var <- (sum(ga$total^2) + h^2 * sum(ph$total^2) - 2 * h * cov) / p$rp^2
  expect_equal(fit$biv_h2_variance_sandwich, ratio_var, tolerance = 1e-10)
})
