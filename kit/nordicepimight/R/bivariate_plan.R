BIV_PARAMETERS <- c("rp", "rhh", "residual_covariance", "bivariate_heritability")
BIV_TABLES <- c("rp", "rhh", "biv")

biv_pair_id <- function(first, second, age) {
  paste(first, second, fifelse(is.na(age), "auto", as.character(age)), sep = "|")
}

# Normalize an optional plan to one row per parameter, direction, horizon and method.
read_biv_plan <- function(path, traits, max_degree) {
  spec <- read_list(path, c("trait", "relatives_trait", "parameters"),
                    c("relationship", "methods", "age", "shared_observation", "compatible"),
                    "bivariate")
  if (is.null(spec$table)) return(spec)
  d <- spec$table
  csv <- function(x, default) {
    if (is.na(x)) default else unique(trimws(strsplit(x, ",", fixed = TRUE)[[1]]))
  }
  valid <- function(x) is.na(x) | toupper(x) %chin% c("TRUE", "FALSE")
  parse_row <- function(row) {
    parameters <- csv(row$parameters, character())
    methods <- csv(row$methods, RP_METHODS)
    pair <- sort(c(row$trait, row$relatives_trait), method = "radix")
    rel <- row$relationship
    needs_gene <- any(parameters != "rp")
    age <- parse_number(row$age)
    if (length(pair) != 2L || anyDuplicated(pair) || !all(pair %in% traits$trait) ||
          !length(parameters) || !all(parameters %in% BIV_PARAMETERS) ||
          !all(methods %in% RP_METHODS) || !length(methods) ||
          (!is.na(row$age) && is.na(as_whole(age, 0, .Machine$integer.max))) ||
          !valid(row$shared_observation) || !valid(row$compatible) ||
          (needs_gene && !(rel %in% RELATIONSHIPS$relationship)) ||
          (!is.na(rel) && !(rel %in% RELATIONSHIPS$relationship))) {
      stop("invalid traits, parameters, methods, relationship, age or boolean")
    }
    if (needs_gene && relationship_degree(rel) > max_degree) {
      stop("max_degree is below the requested genetic relationship degree")
    }
    rbindlist(lapply(parameters, function(par) {
      data.table(trait = row$trait, relatives_trait = row$relatives_trait,
                 relationship = if (par == "rp") NA_character_ else rel, parameter = par,
                 trait1 = pair[1], trait2 = pair[2], age = as.integer(age),
                 method = if (par == "rhh") NA_character_ else methods,
                 shared_observation = toupper(row$shared_observation) %in% "TRUE",
                 compatible = !(toupper(row$compatible) %in% "FALSE"))
    }))
  }
  rows <- lapply(seq_len(nrow(d)), function(i) tryCatch(parse_row(d[i]), error = identity))
  bad <- which(vapply(rows, inherits, logical(1), "error"))
  if (!length(rows) || length(bad)) {
    reasons <- vapply(bad, function(i) paste("row", i, conditionMessage(rows[[i]])), "")
    return(list(table = NULL, findings = finding("bivariate_invalid",
                                                 "invalid bivariate plan", path, reasons)))
  }
  plan <- unique(rbindlist(rows))
  plan[, pair_id := biv_pair_id(trait1, trait2, age)]
  conflicts <- plan[method %chin% c("holst_ipcw", "dual_cif"),
                    .(n = uniqueN(shared_observation)), by = pair_id][n > 1]
  targets <- plan[parameter %chin% BIV_PARAMETERS[3:4], .(n = uniqueN(compatible)),
                  by = .(pair_id, trait, relatives_trait, relationship, method)][n > 1]
  f <- if (nrow(conflicts) || nrow(targets)) {
    finding("bivariate_conflict", "conflicting observation or target declarations", path)
  }
  list(table = plan, findings = f)
}

# The existing cohort builder uses the union of traits and family relationships.
cohort_requests <- function(inputs) {
  cols <- c("trait", "relatives_trait", "relationship")
  old <- inputs$analyses[, ..cols]
  plan <- inputs$biv_plan
  if (is.null(plan)) return(old)
  unique(rbind(old, plan[parameter != "rp", ..cols]))
}

biv_jobs <- function(plan) {
  rows <- function(kind, data, groups) {
    if (!nrow(data)) return(NULL)
    data[, .(args = list(copy(.SD))), by = groups, .SDcols = names(data)][, kind := kind]
  }
  p <- rows("rp", plan[parameter != "rhh"], "pair_id")
  a <- rows("rhh", plan[parameter != "rp"], c("trait", "relatives_trait", "relationship"))
  b <- rows("biv", plan[parameter %chin% BIV_PARAMETERS[3:4]],
            c("pair_id", "trait", "relatives_trait", "relationship"))
  jobs <- rbindlist(list(p, a, b), fill = TRUE)
  for (col in setdiff(c("pair_id", "trait", "relatives_trait", "relationship"), names(jobs))) {
    set(jobs, j = col, value = NA_character_)
  }
  id <- function(k, pair, t, r, rel) paste(c(k, stats::na.omit(c(pair, t, r, rel))), collapse = "|")
  jobs[, job := mapply(id, kind, pair_id, trait, relatives_trait, relationship)]
  # Finish one unordered pair, then one genetic direction, before releasing its TTEs.
  jobs[, pair := vapply(args, function(s) paste(s$trait1[1], s$trait2[1], sep = "|"), "")]
  jobs[, direction := fifelse(kind == "rp", "", paste(trait, relatives_trait, relationship))]
  jobs[, priority := match(kind, BIV_TABLES)]
  setorder(jobs, pair, direction, priority, pair_id)
  jobs[kind == "rp", `:=`(trait = vapply(args, function(s) s$trait1[1], ""),
                          relatives_trait = vapply(args, function(s) s$trait2[1], ""))]
  jobs[, .(job, kind, method = kind, index_trait = trait, relatives_trait, relationship, args)]
}

run_biv_job <- function(inputs, cohort, pipeline, job, results, cache) {
  spec <- job$args[[1L]]
  age <- if (!is.na(spec$age[1])) spec$age[1]
  adjusted <- spec[method %chin% c("holst_ipcw", "dual_cif")]
  confirmed <- any(if (nrow(adjusted)) adjusted$shared_observation else spec$shared_observation)
  traits <- c(spec$trait1[1], spec$trait2[1])
  if (job$kind != "rhh" && !identical(cache$traits, traits)) {
    cache$pair <- rp_pair(inputs, traits, inputs$study$stratify)
    cache$traits <- traits
  }
  key <- job_id("rhh", spec$trait[1], spec$relatives_trait[1], spec$relationship[1])
  if (job$kind != "rp" && !identical(cache$direction, key)) {
    args <- rg_args(inputs$study$stratify, spec$trait[1], spec$relatives_trait[1],
                    spec$relationship[1])
    cache$ttes <- tryCatch(rhh_cohorts(pipeline, args), error = identity)
    cache$direction <- key
  }
  result <- switch(job$kind,
    rp = {
      p <- rp_estimates(inputs, traits[1], traits[2], unique(spec$method), age,
                        inputs$study$stratify, confirmed, pipeline, cache$pair)
      p[, `:=`(requested_age = age %||% NA_integer_, shared_observation = confirmed)]
    },
    rhh = rhh_estimates(inputs, spec$trait[1], spec$relatives_trait[1], spec$relationship[1],
                        cohort, pipeline, cache$ttes),
    biv = {
      p <- results[[paste("rp", spec$pair_id[1], sep = "|")]]
      a <- results[[key]]
      if (is.null(p) || is.null(a)) stop("a required phenotypic or genetic job failed")
      biv_direction(inputs, spec, p, a, cache$pair, cache$ttes)
    }
  )
  list(results = result)
}
