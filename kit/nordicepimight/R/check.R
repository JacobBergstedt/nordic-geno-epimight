# Step 1, check: reads every input, runs every check whose inputs are usable, and writes
# 1_check/findings.tsv, 1_check/run.yaml and, when nothing stops the run,
# 1_check/inputs.rds, the parsed inputs the later steps read, and
# 1_check/pedigree_coverage.tsv.

# `validate` runs pedsum on the pedigree file; tests that are not about the pedigree pass a
# stub that reads the file as pedsum would write it.
check_inputs <- function(study_path, dir, validate = validate_pedigree) {
  s <- read_study(study_path)
  study <- s$study
  if (is.null(study)) {
    return(list(findings = s$findings, inputs = NULL, study = NULL))
  }
  traits <- if (!is.null(study$traits)) read_traits(study$traits, study$data_folder)
  analyses <- if (!is.null(study$analyses)) {
    read_analyses(study$analyses, traits$table, study$max_degree)
  }
  biv <- if (!is.null(study$bivariate_analyses)) {
    read_biv_plan(study$bivariate_analyses, traits$table, study$max_degree)
  }
  windows <- if (!is.null(study$relative_windows)) {
    read_relative_windows(study$relative_windows, traits$table)
  }
  pedsum <- if (!is.null(study$pedigree_path)) {
    validate(study$pedigree_path, file.path(dir, "pedsum"), study$threads,
             study$multiple_birth_column)
  }
  ped <- if (!is.null(pedsum$pedigree)) {
    prepare_pedigree(pedsum$pedigree, study$stratify %||% character(), study$birth_year_bin,
                     study$pedigree_path)
  }
  files <- unique(stats::na.omit(as.character(traits$table$file_path)))
  files <- files[file.exists(files)]
  trait_files <- if (length(files) > 0) {
    read_trait_files(files, ped$pedigree, study$study_end, study$stratify %||% character(),
                     study$pedigree_path)
  }
  mismatches <- pin_mismatches()
  pins <- flag(rep(TRUE, length(mismatches)), "pins_mismatch",
               "the installed package differs from its pin", examples = mismatches)

  findings <- collect(s$findings, traits$findings, analyses$findings, windows$findings,
                      pedsum$findings, ped$findings, trait_files$findings, pins, biv$findings)
  inputs <- if (!has_stop(findings)) {
    list(study = study, traits = traits$table, analyses = analyses$table,
         biv_plan = biv$table, relative_windows = windows$table, pedigree = ped$pedigree,
         trait_data = trait_files$data,
         population = trait_files$population)
  }
  list(findings = findings, inputs = inputs, study = study)
}

input_files <- function(study_path) {
  study <- read_study(study_path)$study
  traits <- if (!is.null(study$traits)) read_traits(study$traits, study$data_folder)$table
  trait_files <- unique(stats::na.omit(as.character(traits$file_path)))
  paths <- c(site = study$path, plan_files(study), pedigree = study$pedigree_path,
             stats::setNames(trait_files, make.unique(basename(trait_files))))
  paths[file.exists(paths)]
}

# In the image, a missing file is most often a folder not bound with --bind. A trait with
# no file given is a plan error, not a missing file.
missing_file_hint <- function(findings, image = in_image()) {
  missing <- any(findings$code == "file_missing" |
                   (findings$code == "trait_file_missing" &
                      findings$message == "trait file not found"))
  if (image && missing) paste0("check: ", bind_hint(), "\n") else character()
}

plan_files <- function(study) {
  c(plan = study$plan_path, traits = study$traits, analyses = study$analyses,
    relative_windows = study$relative_windows, bivariate_analyses = study$bivariate_analyses)
}

# One checksum for the whole plan, the same at every site that runs the same plan; NULL
# when the plan file was not found. Each file is hashed with \n line ends, so a CRLF copy
# (a Windows checkout, a ZIP download, an editor's save) gives the same checksum.
plan_checksum <- function(study) {
  if (is.null(study$plan_path)) {
    return(NULL)
  }
  files <- plan_files(study)
  # One "name md5" line per file, each ended by \n, as writeLines() wrote it on Linux.
  lines <- paste0(names(files), " ", vapply(files, md5_lf, ""), "\n", collapse = "")
  md5_lf(lines, text = TRUE)
}

# The md5 of a file's bytes, or of `text`, with each \r\n read as \n.
md5_lf <- function(path, text = FALSE) {
  bytes <- if (text) charToRaw(path) else readBin(path, raw(), file.size(path))
  cr <- which(bytes == as.raw(13L))
  crlf <- cr[cr < length(bytes) & bytes[cr + 1L] == as.raw(10L)]
  if (length(crlf) > 0) bytes <- bytes[-crlf]
  plain <- tempfile()
  on.exit(unlink(plain))
  writeBin(bytes, plain)
  unname(tools::md5sum(plain))
}

# The input files whose path or content differs from what the check step recorded.
changed_inputs <- function(study_path, out) {
  recorded <- yaml::read_yaml(file.path(step_dir(out, "check"), "run.yaml"))$inputs
  was <- stats::setNames(vapply(recorded, `[[`, "", "md5"), vapply(recorded, `[[`, "", "path"))
  now <- input_files(study_path)
  now <- stats::setNames(unname(tools::md5sum(now)), unname(now))
  union(setdiff(names(now), names(was)), names(was)[is.na(now[names(was)]) |
                                                      now[names(was)] != was])
}

# Pedigree people per birth decade: how many have a trait-file row (are in the study
# population) and how many do not. Those without one can link relatives but never count
# as one (#1).
pedigree_coverage <- function(pedigree, population) {
  in_population <- pedigree$id %chin% population
  pedigree[, .(people = .N, trait_row = sum(in_population[.I]),
               no_trait_row = sum(!in_population[.I])),
           keyby = .(birth_decade = data.table::year(birth_date) %/% 10L * 10L)]
}

run_check <- function(study_path, out, dir, validate = validate_pedigree) {
  result <- check_inputs(study_path, dir, validate)
  findings <- result$findings
  write_findings(findings, file.path(dir, "findings.tsv"))
  files <- input_files(study_path)
  yaml::write_yaml(list(
    step = "check",
    site = result$study$site,
    plan_checksum = plan_checksum(result$study),
    finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    stopped = has_stop(findings),
    stops = sum(findings$severity == "STOP"),
    warnings = sum(findings$severity == "WARN"),
    inputs = lapply(files, function(p) list(path = unname(p), md5 = unname(tools::md5sum(p)))),
    kit = kit_source(),
    installed = installed_sources(),
    r_version = R.version.string
  ), file.path(dir, "run.yaml"))
  cat(paste0("  ", format_findings(findings), "\n"), sep = "")
  if (has_stop(findings)) {
    cat(sprintf("check: %d stop(s); fix them and rerun. Details in %s\n",
                sum(findings$severity == "STOP"), file.path(dir, "findings.tsv")))
    cat(missing_file_hint(findings))
    return(FALSE)
  }
  saveRDS(result$inputs, file.path(dir, "inputs.rds"))
  sets <- result$inputs$pedigree[!is.na(multiple_birth_set)]
  coverage <- pedigree_coverage(result$inputs$pedigree, result$inputs$population)
  fwrite(coverage, file.path(dir, "pedigree_coverage.tsv"), sep = "\t", na = "NA")
  cat(sprintf(paste("check: passed with %d warning(s); %d people in the study population;",
                    "%d multiple-birth sets of %d people\n"),
              sum(findings$severity == "WARN"), length(result$inputs$population),
              uniqueN(sets$multiple_birth_set), nrow(sets)))
  cat(sprintf("check: %d of %d pedigree people have no trait row, by birth decade in %s\n",
              sum(coverage$no_trait_row), sum(coverage$people),
              file.path(dir, "pedigree_coverage.tsv")))
  TRUE
}
