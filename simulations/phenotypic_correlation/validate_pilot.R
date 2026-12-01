# All temporary fixture files live under the R session's workspace-local tempdir.
validate_history <- function(cfg) {
  dy <- cfg$simulation$days_per_year
  ids <- as.character(0:7)
  birth <- rep(as.IDate("1990-01-01"), 8)
  draws <- data.table(id = 0:7, assignment = c(0,0,0,rep(.9,5)),
                      timing = c(5,5,0,rep(10,5)) / (20*dy))
  stopifnot(identical(onset_days(c(NA_real_, NaN, 1e6, 1), cfg), c(Inf, Inf, Inf, 365)))
  cohort <- list(ids = ids, birth = birth, draws = draws,
                 onset1 = c(5,6,0,1461,1460,Inf,12,Inf),
                 onset2 = c(5,4,Inf,2,1461,Inf,20,Inf),
                 pedigree = data.table(id = c(ids,"ancestor"), mother = NA_character_,
                                       father = NA_character_, birth_date = birth[1]))
  observed <- prepare_inputs(cohort, cfg, "uniform50", 4L)$inputs
  h <- observed$trait_data
  stopifnot(identical(h$A$status, c(1L,0L,1L,1L,1L,0L,1L,0L)),
            identical(h$B$status, c(1L,1L,0L,1L,1L,0L,1L,0L)),
            h$A$date[1] == birth[1]+5L, h$A$age[4] == 4, h$B$age[5] == 4,
            identical(h$A$id, ids), identical(h$B$id, ids))
  fit <- function(a) nordicepimight::estimate_rp(observed, "A", "B", age = a,
                                                stratify = character(), shared_observation = TRUE)
  z <- fit(4L)
  stopifnot(all(z$n == length(ids)), z[method == "prevalence", k1] == 4/8,
            z[method == "prevalence", k2] == 4/8, z[method == "prevalence", k12] == 2/8,
            all(fit(5L)$status == "unsupported_age"))
  # Common random numbers yield nested assignment and ordered loss times.
  d <- loss_draws(0:9999, 902L)
  losses <- lapply(names(cfg$regimes), function(r) loss_days(d, cfg, r))
  names(losses) <- names(cfg$regimes)
  stopifnot(identical(d, loss_draws(9999:0, 902L)),
            all(losses$early50 <= losses$uniform50 & losses$uniform50 <= losses$late50),
            all(losses$uniform05 >= losses$uniform20 & losses$uniform20 >= losses$uniform50))
}

regen_cell <- function(cfg, scratch, reference) {
  cfg$phenotypes <- cfg$phenotypes["robust_ltm"]
  seed <- cfg$simulation$seed_base + 2L * cfg$simulation$seed_step
  meta <- run_simace(cfg, seed, scratch)
  ped <- read_transfer(scratch, "robust40")
  raw <- read_transfer(scratch, "robust_ltm")
  # Deliberately reverse the outcome rows relative to the pedigree.
  pop <- match_population(cfg, "robust_ltm", ped, raw[.N:1L])
  draws <- loss_draws(pop$people$id, seed + cfg$simulation$loss_seed_offset)
  cohort <- prepare_generation(pop, 3L, draws, cfg, "robust_ltm")
  grid <- pilot_grid(cfg, "pilot")
  fit <- fit_cell(cohort, cfg, grid[experiment == "E1" & regime == "early50"])
  old <- reference$estimates[replicate == 2 & experiment == "E1" & regime == "early50"]
  stopifnot(identical(fit$method, old$method),
            meta$pedigree_sha256 == reference$transfer[replicate == 2 & phenotype == "robust_ltm", pedigree_sha256])
  for (col in c("recorded_cases1", "recorded_cases2", "recorded_joint", "rp", "se_sandwich",
                "l95_sandwich", "u95_sandwich", "complete_rp", "realized_liability")) {
    stopifnot(identical(fit[[col]], old[[col]]))
  }
}

handoff_digest <- function(r, stem, directory, scratch) {
  tab <- read_transfer(directory, stem)
  path <- file.path(scratch, "r_fields.bin")
  stream <- file(path, "wb")
  tryCatch(for (col in tab) {
    missing <- is.na(col)
    values <- as.double(col)
    values[missing] <- 0
    writeBin(as.raw(missing), stream)
    writeBin(values, stream, size = 8L, endian = "little")
  }, finally = close(stream))
  data.table(replicate = r, stem = stem, n = nrow(tab), columns = paste(names(tab), collapse = ","),
             r_digest = unname(tools::md5sum(path)))
}

# Repeat ONLY the independent observation draws on the ten fixed E1 populations.
# Each value is one ten-cohort mean difference from the same complete tables.
# This diagnoses sensitivity to the missing loss seed, outside the performance grid.
loss_sensitivity <- function(cfg, work, e, draws_per_population = 128L) {
  s <- cfg$simulation
  conditional <- lapply(seq_len(s$replicates), function(r) {
    raw <- read_transfer(file.path(work, sprintf("r%03d", r)), "robust_ltm")
    setorder(raw, id)
    ped <- read_transfer(file.path(work, sprintf("r%03d", r)), "robust40")
    at <- which(raw$id %in% ped[generation == max(generation), id])
    a <- onset_days(raw$t1[at], cfg)
    b <- onset_days(raw$t2[at], cfg)
    boundary <- cfg$design$censoring_age * s$days_per_year
    complete <- e[experiment == "E1" & method == "prevalence" & regime == "complete" & replicate == r, rp]
    seed <- s$seed_base + r * s$seed_step
    vapply(seq_len(draws_per_population), function(k) {
      draws <- loss_draws(raw$id, seed + 1900000L + 100000L*k)
      loss <- loss_days(draws[at], cfg, "uniform05")
      counts <- case_counts(a <= loss & a < boundary, b <= loss & b < boundary)
      correlation_from_counts(counts, length(a)) - complete
    }, numeric(1))
  })
  data.table(redraw = seq_len(draws_per_population), fixed_populations = s$replicates,
             mean_recorded_minus_complete = rowMeans(do.call(cbind, conditional)))
}

validate_pilot <- function(results, cfg) {
  dir.create("results", showWarnings = FALSE)
  scratch <- tempfile("rp-validation-")
  dir.create(scratch)
  validate_history(cfg)
  regen_cell(cfg, scratch, results)
  e <- results$estimates
  overview <- e[, .(attempts = .N, estimates = sum(is.finite(rp)), intervals = sum(is.finite(l95_sandwich) &
                 is.finite(u95_sandwich)), boundaries = sum(status == "boundary"), max_root_error = max(abs(root_error)))]
  stopifnot(overview$attempts == 1560L, all(e$n == 10000L), nrow(results$transfer) == 60L,
            all(results$transfer$pedigree_n == 40000L), all(results$transfer$phenotyped_n == 30000L))
  automatic <- e[selection == "automatic"]
  explicit <- e[experiment == "E3" & selection == "explicit" & regime == "complete"]
  by <- c("replicate", "phenotype", "generation", "method", "regime")
  matched <- merge(automatic, explicit, by = by, suffixes = c("_auto","_explicit"))
  stopifnot(nrow(matched) == 180L, identical(matched$age_auto, matched$age_explicit),
            identical(matched$rp_auto, matched$rp_explicit),
            identical(matched$se_sandwich_auto, matched$se_sandwich_explicit))
  for (col in c("l95_sandwich", "u95_sandwich", "se_sandwich")) {
    stopifnot(all(is.na(e[status == "boundary"][[col]])))
  }
  empty <- e[experiment == "rare" & replicate == 9L & age == 5L]
  stopifnot(nrow(empty) == 6L, all(empty$complete_joint == 0L), all(empty$recorded_joint == 0L),
            all(empty$rp == -1), all(empty$status == "boundary"))
  hashes <- results$transfer[population == "adhd_autism", .(digests = uniqueN(pedigree_sha256)), by = replicate]
  stopifnot(all(hashes$digests == 1L), identical(sort(unique(e$seed)), cfg$simulation$seed_base +
              seq_len(cfg$simulation$replicates)*cfg$simulation$seed_step))

  recorded <- e[method == "prevalence", .(sample = "recorded", n, cases1 = recorded_cases1,
                cases2 = recorded_cases2, joint = recorded_joint, nordic = rp)]
  complete <- unique(e[, .(replicate, phenotype, generation, age, n, cases1 = complete_cases1,
                          cases2 = complete_cases2, joint = complete_joint, nordic = complete_rp)])
  complete[, sample := "complete"]
  cols <- names(recorded)
  fwrite(rbind(complete[, ..cols], recorded), file.path(scratch, "joint_tables.tsv"), sep = "\t")
  readback <- rbindlist(lapply(seq_len(cfg$simulation$replicates), function(r) {
    d <- file.path(work, sprintf("r%03d", r))
    stems <- c(names(cfg$populations), names(cfg$phenotypes))
    rbindlist(lapply(stems, function(stem) handoff_digest(r, stem, d, scratch)))
  }))
  fwrite(readback, file.path(scratch, "readback.tsv"), sep = "\t")
  run_python("validate_native.py", c(work, scratch))
  fixture <- read_transfer(scratch, "null_fixture")
  stopifnot(identical(is.na(fixture$t1), c(TRUE, FALSE, FALSE)),
            identical(is.na(fixture$t2), c(TRUE, FALSE, FALSE)),
            identical(onset_days(fixture$t1, cfg), c(Inf, Inf, 100)),
            identical(onset_days(fixture$t2, cfg), c(Inf, 100, Inf)))
  onsets <- fread(file.path(scratch, "onsets.tsv"))[, .(phenotyped_records = sum(rows),
                   null_onsets = sum(null_onsets), onset_at_finite_cap = sum(finite_cap)), by = .(phenotype, trait)]
  write_table(onsets, "no_onset")
  table_check <- fread(file.path(scratch, "table_check.tsv"))
  comparison <- table_check[, .(tables = .N, max_abs_rp_difference = max(absolute_difference),
                                min_nordic = min(nordic), min_simace = min(simace)), by = .(sample, interior)]
  write_table(comparison, "table_validation")
  r_versions <- rbindlist(lapply(c("nordicepimight","epimight","pedigreegraph","data.table","testthat",
                                   "yaml","jsonlite","Matrix"), function(pkg) {
    d <- read.dcf(file.path(.Library, pkg, "DESCRIPTION"), fields = c("Version","RemoteSha"))
    data.table(component = pkg, version_or_sha = paste(na.omit(as.vector(d)), collapse = " "))
  }))
  expected <- c(nordicepimight = "0.2.0 291f44ec318a758235b80b082993412033be7084",
                epimight = "2.2.0 779c568b59862df1e73617e73c2b396d05c3fa39",
                pedigreegraph = "0.16.0 07c84e765ef183ead99191b334b9b51672a92d89")
  stopifnot(identical(r_versions$version_or_sha[match(names(expected), r_versions$component)], unname(expected)),
            as.character(getRversion()) == "4.5.3")
  versions <- rbind(data.table(component = "R", version_or_sha = as.character(getRversion())), r_versions,
                    fread(file.path(scratch, "environment.tsv")))
  write_table(versions, "software")
  sensitivity <- loss_sensitivity(cfg, work, e)
  write_table(sensitivity, "loss_sensitivity")
  overview[, `:=`(max_complete_difference = max(abs(e[regime == "complete", rp - complete_rp])),
            automatic_age_point_se_matches = nrow(matched), normalized_files_matched = nrow(readback),
            field_values_matched = sum(readback$n * lengths(strsplit(readback$columns, ",", fixed = TRUE))),
            regenerated_exact_method_rows = 3L)]
  write_table(overview, "validation")
  print(overview)
}
