# The pinned public rg table omits its intermediate rhh. Its own stratum
# calculator retains rhh, its three CIFs, familial weights' effects and four ages.
rhh_gradient <- function(k, rc, engine) {
  calculator <- epimight::GeneticCorrelationAnalysis$new()
  inputs <- as.list(stats::setNames(k, c("pop1", "cross", "pop2")))
  f <- function(x) {
    suppressWarnings(calculator$calculate_rg(1L, x$pop1, x$cross, x$pop2,
                                             1, 1, 1, 1, 1, rc)$rhh)
  }
  drop(engine$calculate_jacobian(f, inputs))
}

rhh_cohorts <- function(pipeline, args) {
  definitions <- list(pop1 = args$h2_t1$cif_pop, cross = args$cif_cross, pop2 = args$h2_t2$cif_pop)
  lapply(definitions, function(def) do.call(pipeline$get_tte, def))
}

# cohorts contains the three native TTE tables for this one stratum. The
# additive assembly handles people present in different subsets and row orders.
rhh_person_influence <- function(point, cohorts, rc, engine = epimight:::SandwichAnalysis$new(),
                                 ids = unique(unlist(lapply(cohorts, `[[`, "person_id"),
                                                     use.names = FALSE))) {
  if (inherits(cohorts, "error")) stop(cohorts)
  k <- c(point$t1_pop_cif, point$cross_cif, point$t2_pop_cif)
  g <- rhh_gradient(k, rc, engine)
  if (any(!is.finite(g))) stop("non-finite genetic covariance gradient")
  cohorts <- cohorts[c("pop1", "cross", "pop2")]
  strata <- lapply(cohorts, function(tte) {
    list(all = data.table(row = chmatch(tte$person_id, ids), trait_age = tte$trait_age,
                          trait_status = tte$trait_status, weight = tte$weight %||% 1))
  })
  terms <- data.table(output = "rhh", cohort = names(cohorts), stratum = "all",
                      age = c(point$age_kc, point$age_kc, point$age_kf), k = k, coef = g)
  stats::setNames(drop(engine$assemble_influence(terms, strata, length(ids))), ids)
}

# Standalone stratum estimates for one direction and one relationship. Native
# h2 availability gates entry, even though h2 is absent from the rhh derivative.
estimate_rhh <- function(inputs, trait, relatives_trait, relationship, cohort = NULL,
                         pipeline = NULL) {
  rhh_estimates(inputs, trait, relatives_trait, relationship, cohort, pipeline)
}

rhh_estimates <- function(inputs, trait, relatives_trait, relationship, cohort, pipeline,
                          ttes = NULL) {
  labels <- list(trait, relatives_trait, relationship)
  if (!all(vapply(labels, function(x) is.character(x) && length(x) == 1L && !is.na(x),
                  logical(1))) || trait == relatives_trait ||
        !all(c(trait, relatives_trait) %in% inputs$traits$trait) ||
        !(relationship %in% RELATIONSHIPS$relationship)) {
    stop("supply two distinct checked traits and a supported relationship", call. = FALSE)
  }
  stratify <- inputs$study$stratify
  cohort <- cohort %||% build_cohort(inputs)$cohort
  args <- rg_args(stratify, trait, relatives_trait, relationship)
  pipeline <- pipeline %||% epimight::Pipeline$new(pool = cohort)
  native <- tryCatch(pipeline$.__enclos_env__$private$rg_estimates(args), error = identity)
  cols <- c("age_kc", "age_kf", "age_h2_t1", "age_h2_t2", "t1_pop_cif", "cross_cif",
            "t2_pop_cif", "t1_h2", "t2_h2", "rhh", "rhh_se")
  index_rows <- which(cohort$trait == trait)
  strata <- if (length(stratify)) {
    grid <- unique(cohort[index_rows, ..stratify])
    if (!nrow(grid)) grid <- grid[NA_integer_]
    setorderv(grid, stratify)
  } else {
    data.table(single = 1L)
  }
  out <- copy(strata)
  if (inherits(native, "error") || !nrow(native)) {
    for (col in cols) {
      set(out, j = col, value = if (startsWith(col, "age_")) NA_integer_ else NA_real_)
    }
  } else {
    native <- as.data.table(native)[, c(stratify, cols), with = FALSE]
    out <- if (length(stratify)) native[strata, on = stratify] else native
  }
  if ("single" %in% names(out) && !length(stratify)) out[, single := NULL]
  setnames(out, "rhh_se", "rhh_se_native")
  absent <- if (inherits(native, "error")) conditionMessage(native) else "no eligible native row"
  out[, `:=`(status = fifelse(is.finite(rhh), "ok", "no_native_point"),
             note = fifelse(is.finite(rhh), NA_character_, absent))]
  if (any(is.finite(out$rhh))) {
    ttes <- ttes %||% tryCatch(rhh_cohorts(pipeline, args), error = identity)
  }
  calculate <- function(row) {
    if (inherits(ttes, "error")) stop(ttes)
    group <- lapply(ttes, function(tte) {
      if (length(stratify)) tte[row[, ..stratify], on = stratify, nomatch = NULL] else tte
    })
    ids <- unique(unlist(lapply(group, `[[`, "person_id"), use.names = FALSE))
    ped <- sandwich_pedigree(inputs, ids)
    pedigree_variance(ped, rhh_person_influence(row, group, args$relatedness, ped$engine, ids))
  }
  variance <- rbindlist(lapply(seq_len(nrow(out)), function(i) {
    row <- out[i]
    sandwich_summary(row$rhh, row$status, row$note, calculate(row))
  }))
  out <- cbind(out, variance)
  out[, `:=`(index_trait = trait, relatives_trait = relatives_trait,
             relationship = relationship, relatedness = args$relatedness)]
  setcolorder(out, c("index_trait", "relatives_trait", "relationship", "relatedness", stratify))
  out[]
}
