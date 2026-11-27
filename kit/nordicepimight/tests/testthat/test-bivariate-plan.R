test_that("the optional plan validates selections and reuses unordered and directional jobs", {
  path <- tempfile()
  spec <- data.table(trait = c("A", "B"), relatives_trait = c("B", "A"), relationship = "FS",
                     parameters = "residual_covariance,bivariate_heritability",
                     methods = "prevalence,holst_ipcw", shared_observation = "TRUE")
  read <- function(d) {
    fwrite(d, path, sep = "\t", na = "NA")
    read_biv_plan(path, data.table(trait = c("A", "B")), 3L)
  }
  fit <- read(spec)
  expect_null(fit$findings)
  jobs <- biv_jobs(fit$table)
  expect_equal(jobs$kind, c("rp", "rhh", "biv", "rhh", "biv"))
  expect_equal(unique(jobs$args[[1]]$method), c("prevalence", "holst_ipcw"))
  expect_equal(jobs$job[1], "rp|A|B|auto")
  expect_equal(nrow(biv_jobs(read(copy(spec)[2, age := 15L])$table)[kind == "rp"]), 2L)
  conflict <- read(copy(spec)[2, shared_observation := "FALSE"])
  expect_equal(conflict$findings$code, "bivariate_conflict")
  for (col in c("trait", "relationship", "parameters", "methods", "shared_observation", "age")) {
    invalid <- copy(spec)
    set(invalid, j = col, value = "invalid")
    expect_equal(read(invalid)$findings$code, "bivariate_invalid")
  }
  only <- read(spec[1, .(trait, relatives_trait, parameters = "rp")])
  expect_setequal(only$table$method, RP_METHODS)
  expect_false(any(only$table$shared_observation))
  expect_equal(biv_jobs(only$table)$kind, "rp")
})
