suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
options(warn = 1)
args <- commandArgs(trailingOnly = TRUE)
mode <- match.arg(args[1], c("smoke", "pilot", "summarize", "validate"))
work_root <- Sys.getenv("PILOT_WORK")
stopifnot(dir.exists(work_root))
stages <- c("01_configure_simulations.R", "02_run_simace.R", "04_apply_censoring.R",
            "05_prepare_epimight_inputs.R", "06_estimate_rp.R")
for (stage in stages) source(stage)
study_mode <- if (mode == "smoke") "smoke" else "pilot"
cfg <- configure(study_mode)
# Each bundle represents one independent replicate. Reject stale or incomplete
# bundles when either the generating code, the grid or an environment lock changes.
fingerprint <- unname(tools::md5sum(c(stages, "simace_adapter.py", "config/pilot.yaml",
                                      "../../pixi.lock", "../../../simace-win/pixi.lock")))
stopifnot(!anyNA(fingerprint))
stamp <- tempfile()
writeLines(fingerprint, stamp)
work <- file.path(work_root, study_mode, unname(tools::md5sum(stamp)))
unlink(stamp)
dir.create(work, recursive = TRUE, showWarnings = FALSE)
bundle_path <- function(r) file.path(work, sprintf("replicate_%03d.rds", r))
write_table <- function(x, name) {
  fwrite(x, file.path("results", paste0(name, ".tsv")), sep = "\t", na = "NA", eol = "\n")
}

load_bundle <- function(r) {
  x <- readRDS(bundle_path(r))
  stopifnot(identical(x$fingerprint, fingerprint), identical(x$mode, study_mode),
            all(x$results$estimates$replicate == r),
            nrow(x$results$estimates) == 3L * nrow(pilot_grid(cfg, study_mode)))
  x$results
}

run_one <- function(r) {
  if (file.exists(bundle_path(r))) {
    load_bundle(r)
    message("Verified existing replicate ", r)
    return(invisible(NULL))
  }
  lock <- paste0(bundle_path(r), ".lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Active or interrupted replicate lock: ", lock)
  on.exit({
    lock_path <- normalizePath(lock, winslash = "/")
    if (identical(dirname(lock_path), normalizePath(work, winslash = "/")) &&
        !length(list.files(lock_path, all.files = TRUE, no.. = TRUE))) {
      unlink(lock_path, recursive = TRUE)
    }
  }, add = TRUE)
  # Another job can finish between the existence check and lock acquisition.
  if (file.exists(bundle_path(r))) return(invisible(load_bundle(r)))
  message("Running ", study_mode, " replicate ", r)
  results <- run_replicate(cfg, study_mode, r, work)
  partial <- paste0(bundle_path(r), ".partial")
  saveRDS(list(fingerprint = fingerprint, mode = study_mode, results = results), partial)
  if (!file.rename(partial, bundle_path(r))) stop("Cannot publish replicate ", r)
  load_bundle(r)
  invisible(NULL)
}

if (mode %in% c("pilot", "smoke")) {
  reps <- if (length(args) > 1L) as.integer(args[-1L]) else seq_len(cfg$simulation$replicates)
  stopifnot(!anyNA(reps), all(reps %in% seq_len(cfg$simulation$replicates)), !anyDuplicated(reps))
  for (r in reps) run_one(r)
  if (mode == "smoke") {
    z <- load_bundle(1L)$estimates
    stopifnot(all(z$n == 1000), all(z$complete_cases1 == 107), all(z$complete_cases2 == 37),
              max(abs(z$realized_liability - 0.25524062423767235)) < 1e-14,
              all(is.finite(z$se_sandwich)))
    print(z[, .(regime, method, rp, se_sandwich, recorded_joint)])
  }
} else {
  bundles <- lapply(seq_len(cfg$simulation$replicates), load_bundle)
  results <- lapply(names(bundles[[1]]), function(name) rbindlist(lapply(bundles, "[[", name)))
  names(results) <- names(bundles[[1]])
  if (mode == "summarize") {
    source("03_compute_reference_parameters.R")
    source("07_summarize_simulations.R")
    source("08_plot_results.R")
    summarize_pilot(results, cfg)
  } else {
    source("validate_pilot.R")
    validate_pilot(results, cfg)
  }
}
