# Phase 3 uses the same graph representation, ancestor trim and degree as Step 3.
sandwich_pedigree <- function(inputs, probands) {
  tryCatch({
    if (!all(c("id", "mother", "father") %in% names(inputs$pedigree))) {
      stop("sandwich inference requires checked pedigree IDs and both parent columns")
    }
    degree <- inputs$study$max_degree %||% PLAN_DEFAULTS$max_degree
    pedigree <- inputs$pedigree[, .(person_id = id, mother_id = mother, father_id = father)]
    engine <- epimight:::SandwichAnalysis$new(pedigree, probands, degree)
    list(engine = engine, built = engine$graph(), degree = degree)
  }, error = identity)
}

# psi already contains the sample-size scaling. Ancestors outside the cohorts
# keep zero contributions but can connect probands. One column per moment pass.
pedigree_variance <- function(pedigree, psi) {
  if (inherits(pedigree, "error")) stop(pedigree)
  ids <- names(psi)
  if (is.null(ids) || anyNA(ids) || anyDuplicated(ids) || any(!is.finite(psi))) {
    stop("invalid IDs or non-finite person influence contributions")
  }
  built <- pedigree$built
  at <- chmatch(ids, built$person_id)
  if (anyNA(at)) stop("person with influence is absent from the pedigree graph")
  aligned <- matrix(0, built$graph$n, 1L)
  aligned[at, 1L] <- psi
  pedigree$engine$calculate_pair_variances(built$graph, aligned, pedigree$degree)
}

SANDWICH_COLUMNS <- c("variance_sandwich", "se_sandwich", "l95_sandwich", "u95_sandwich",
                      "variance_status", "variance_note")

# Evaluate the variance only for an available, regular point. A negative pair
# sum is kept for diagnosis. A zero sum provides no usable Wald interval.
sandwich_summary <- function(point, status, note, calculate) {
  out <- data.table(variance_sandwich = NA_real_, se_sandwich = NA_real_,
                    l95_sandwich = NA_real_, u95_sandwich = NA_real_,
                    variance_status = status, variance_note = note)
  if (status != "ok") return(out)
  v <- tryCatch(calculate, error = identity)
  if (inherits(v, "error")) {
    out[, `:=`(variance_status = "variance_failed", variance_note = conditionMessage(v))]
  } else if (length(v) != 1L || !is.finite(v)) {
    out[, `:=`(variance_status = "nonfinite_variance", variance_note = "non-finite pair sum")]
  } else {
    out[, variance_sandwich := v]
    if (v < 0) {
      out[, `:=`(variance_status = "negative_variance",
                 variance_note = "negative pedigree pair sum")]
    } else if (v == 0) {
      out[, `:=`(se_sandwich = 0, variance_status = "zero_variance",
                 variance_note = "zero pair sum gives no supported Wald interval")]
    } else {
      se <- sqrt(v)
      out[, `:=`(se_sandwich = se, l95_sandwich = point - 1.96 * se,
                 u95_sandwich = point + 1.96 * se)]
    }
  }
  out
}

# One native left-limit CIF and its case-multiplier derivative. Compare against
# the actual point, including when the point came from an exact pipeline cache row.
cif_influence_at <- function(engine, time, status, weight, age, expected) {
  fit <- engine$calculate_cif_influence(as.integer(pmin(time, age)), status, weight, age)
  if (!is.finite(fit$cif) || abs(fit$cif - expected) > 1e-10) {
    stop("sandwich CIF plug-in disagrees with the point estimate at its selected age")
  }
  drop(fit$phi)
}
