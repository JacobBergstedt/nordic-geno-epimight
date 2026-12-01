run_python <- function(script, arguments) {
  python <- Sys.getenv("PILOT_PYTHON")
  original_path <- Sys.getenv("PATH")
  original_prefix <- Sys.getenv("CONDA_PREFIX")
  on.exit(Sys.setenv(PATH = original_path, CONDA_PREFIX = original_prefix), add = TRUE)
  Sys.setenv(PATH = paste(Sys.getenv("PILOT_PYTHON_BIN"), dirname(python),
                          original_path, sep = .Platform$path.sep), CONDA_PREFIX = dirname(python))
  args <- c("-s", "-B", shQuote(script), shQuote(as.character(arguments)))
  status <- system2(python, args, env = character())
  if (status != 0L) stop(script, " failed, exit code ", status)
}

run_simace <- function(cfg, seed, directory) {
  config_path <- file.path(directory, "resolved.json")
  jsonlite::write_json(cfg, config_path, digits = NA, auto_unbox = TRUE)
  run_python("simace_adapter.py", c(config_path, seed, directory))
  fread(file.path(directory, "transfer.tsv"))
}

read_transfer <- function(directory, stem) {
  path <- file.path(directory, stem)
  schema <- fread(paste0(path, ".schema.tsv"))
  binary <- paste0(path, ".bin")
  stopifnot(!anyDuplicated(schema$column), uniqueN(schema$rows) == 1L,
            file.size(binary) == sum(schema$width * schema$rows))
  stream <- file(binary, "rb")
  on.exit(close(stream))
  fields <- lapply(seq_len(nrow(schema)), function(i) {
    x <- readBin(stream, schema$storage[i], n = schema$rows[i], size = schema$width[i],
                 endian = "little")
    stopifnot(length(x) == schema$rows[i])
    x
  })
  setDT(setNames(fields, schema$column))
}

read_population <- function(cfg, phenotype, directory) {
  ph <- cfg$phenotypes[[phenotype]]
  match_population(cfg, phenotype, read_transfer(directory, ph$population),
                   read_transfer(directory, phenotype))
}

match_population <- function(cfg, phenotype, ped, raw) {
  ph <- cfg$phenotypes[[phenotype]]
  s <- cfg$simulation
  eligible <- ped[generation >= s$G_ped - s$G_pheno]
  stopifnot(!anyDuplicated(ped$id), !anyDuplicated(raw$id), !anyNA(c(raw$id, ped$id)),
            setequal(raw$id, eligible$id), nrow(eligible) == s$N * s$G_pheno)
  for (parent in c("mother", "father")) {
    links <- ped[[parent]]
    at <- match(links, ped$id)
    founders <- ped$generation == min(ped$generation)
    stopifnot(all(links[founders] == -1L), !anyNA(at[!founders]),
              all(ped$generation[at[!founders]] == ped$generation[!founders] - 1L))
  }
  people <- raw[eligible, on = "id"]
  setorder(people, id)
  for (j in 1:2) {
    t <- people[[paste0("t", j)]]
    stopifnot(all(is.na(t) | (t >= 0 & t <= s$no_onset)))
    if (ph$model != "frailty") {
      for (g in unique(people$generation)) {
        rows <- which(people$generation == g)
        liability <- people[[paste0("liability", j)]][rows]
        # simACE uses the population SD, with divisor N, for each generation.
        z <- (liability - mean(liability)) / sqrt(mean((liability - mean(liability))^2))
        K <- population_traits(cfg, phenotype, g)$traits[[j]]$K
        stopifnot(identical(z > qnorm(K, lower.tail = FALSE),
                            is.finite(t[rows]) & t[rows] < s$no_onset))
      }
    }
  }
  # Keep ID 0, a valid founder. The simACE unknown-parent token is -1.
  ped <- ped[, .(id = as.character(id),
                 mother = fifelse(mother == -1L, NA_character_, as.character(mother)),
                 father = fifelse(father == -1L, NA_character_, as.character(father)),
                 sex = sex + 1L, generation)]
  # Dates implement attained ages only. Cohorts are analyzed individually.
  ped[, birth_date := as.IDate(sprintf("%d-01-01", 1900L + 25L * generation))]
  list(pedigree = ped, people = people)
}
