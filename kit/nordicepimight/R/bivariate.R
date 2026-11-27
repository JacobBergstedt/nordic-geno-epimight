# Variances in Phase 3 already contain the sample-size factors. Align by named
# text IDs before differencing; pedigree_variance adds zero rows for ancestors.
align_biv_scores <- function(a, p) {
  if (inherits(a, "error")) stop(a)
  if (inherits(p, "error")) stop(p)
  for (v in list(a, p)) {
    if (is.null(names(v)) || anyNA(names(v)) || anyDuplicated(names(v)) || any(!is.finite(v))) {
      stop("invalid text IDs or non-finite joint influence contributions")
    }
  }
  ids <- union(names(a), names(p))
  pad <- function(v) {
    x <- stats::setNames(numeric(length(ids)), ids)
    x[match(names(v), ids)] <- v
    x
  }
  list(a = pad(a), p = pad(p))
}

# Standardized polarization avoids subtracting marginal variances of very
# different magnitudes. Preserve the signed covariance even if PSD fails.
biv_cross <- function(pedigree, scores, va, vp) {
  sa <- sqrt(va)
  sp <- sqrt(vp)
  v <- pedigree_variance(pedigree, scores$p / sp - scores$a / sa)
  correlation <- 1 - v / 2
  list(covariance = sa * sp * correlation, valid = is.finite(correlation) &&
         abs(correlation) <= 1 + sqrt(.Machine$double.eps))
}

# Compare a direct score variance to x^2 + y^2 - 2*x*y*r on a common
# numerical scale. This tolerance tests agreement; it never changes a variance.
biv_delta_agrees <- function(v, x, y, r) {
  if (!is.finite(v)) return(TRUE)
  scale <- max(abs(x), abs(y), sqrt(abs(v)))
  if (!is.finite(scale)) return(FALSE)
  if (scale == 0) return(TRUE)
  x <- x / scale
  y <- y / scale
  abs((v / scale) / scale - (x^2 + y^2 - 2 * x * y * r)) <= 4 * sqrt(.Machine$double.eps)
}

biv_intervals <- function(p, a, compatible, residual, ratio, pedigree, score_a, score_p) {
  point_status <- "ok"
  if (!compatible) point_status <- "incompatible_target"
  if (!is.finite(a$rhh)) point_status <- "missing_rhh"
  if (!is.finite(p$rp)) point_status <- "missing_rp"
  e <- h <- NA_real_
  zero <- FALSE
  if (point_status == "ok") {
    e <- p$rp - a$rhh
    # The exact independence equation also covers the solver's last-bit residual at zero.
    zero <- p$rp == 0 || isTRUE(p$k12 == p$k1 * p$k2)
    if (!zero) h <- a$rhh / p$rp
  }
  weak <- NA
  if (is.finite(p$l95_sandwich) && is.finite(p$u95_sandwich)) {
    weak <- p$l95_sandwich <= 0 && p$u95_sandwich >= 0
  }
  state <- point_status
  note <- NA_character_
  cross <- NA_real_
  if (state == "ok") {
    if (a$variance_status != "ok") state <- paste0("rhh_", a$variance_status)
    if (p$variance_status != "ok") state <- paste0("rp_", p$variance_status)
  }
  if (state == "ok") {
    fit <- tryCatch({
      scores <- align_biv_scores(score_a, score_p)
      biv_cross(pedigree, scores, a$variance_sandwich, p$variance_sandwich)
    }, error = identity)
    if (inherits(fit, "error")) {
      state <- "joint_variance_failed"
      note <- conditionMessage(fit)
    } else {
      cross <- fit$covariance
      if (!fit$valid) {
        state <- "incompatible_joint_covariance"
        note <- "joint covariance exceeds its positive-semidefinite bound"
      }
    }
  }
  res <- sandwich_summary(e, if (residual) state else "not_requested", note,
                          pedigree_variance(pedigree, scores$p - scores$a))
  hs <- state
  if (point_status == "ok" && !is.finite(h)) hs <- "nonfinite_ratio"
  if (zero) hs <- "zero_denominator"
  if (!ratio) hs <- "not_requested"
  biv <- sandwich_summary(h, hs, note,
                          pedigree_variance(pedigree, (scores$a - h * scores$p) / p$rp))
  if (state == "ok") {
    sa <- sqrt(a$variance_sandwich)
    sp <- sqrt(p$variance_sandwich)
    corr <- (cross / sa) / sp
    agree <- biv_delta_agrees(res$variance_sandwich, sa, sp, corr) &&
      biv_delta_agrees(biv$variance_sandwich, sa / p$rp, h * sp / p$rp, corr)
    if (!agree) {
      state <- "incompatible_joint_covariance"
      note <- "combined score variance and covariance delta formula disagree"
      for (d in list(res, biv)) {
        if (is.finite(d$variance_sandwich)) {
          d[, `:=`(variance_status = state, variance_note = note, se_sandwich = NA_real_,
                   l95_sandwich = NA_real_, u95_sandwich = NA_real_)]
        }
      }
    }
  }
  if (biv$variance_status == "ok" && isTRUE(weak)) {
    biv[, `:=`(l95_sandwich = NA_real_, u95_sandwich = NA_real_,
               variance_status = "weak_denominator",
               variance_note = "the phenotypic 95% interval includes zero")]
  }
  setnames(res, names(res), paste0("residual_", names(res)))
  setnames(biv, names(biv), paste0("biv_h2_", names(biv)))
  cbind(data.table(residual_covariance = if (residual) e else NA_real_,
                   bivariate_heritability = if (ratio && is.finite(h)) h else NA_real_,
                   cov_rhh_rp = cross, joint_status = state, joint_note = note,
                   zero_denominator = if (point_status == "ok" && ratio) zero else NA,
                   weak_denominator = if (ratio) weak else NA,
                   ratio_outside_unit = if (ratio && is.finite(h)) h < 0 || h > 1 else NA),
        res, biv)
}

# Match the native population endpoints to the checked phenotypic histories by ID.
# A different risk-set size alone is compatible with the union-of-IDs sandwich.
biv_population <- function(pair, group, index_first) {
  empty <- list(status = "unavailable", n_genetic = NA_integer_, n_overlap = NA_integer_,
                n_common_margins = NA_integer_, n_cross = NA_integer_)
  if (inherits(group, "error") || is.null(group)) return(empty)
  ids <- unique(unlist(lapply(group, `[[`, "person_id"), use.names = FALSE))
  overlap <- sum(pair$person_id %chin% ids)
  common <- length(Reduce(intersect, list(pair$person_id, group$pop1$person_id,
                                          group$pop2$person_id)))
  matches <- function(tte, i) {
    pos <- chmatch(tte$person_id, pair$person_id)
    keep <- !is.na(pos)
    all(as.integer(tte$trait_age[keep]) == as.integer(pair[[paste0("time", i)]][pos[keep]]) &
          tte$trait_status[keep] == pair[[paste0("status", i)]][pos[keep]])
  }
  order <- if (index_first) c(1L, 2L) else c(2L, 1L)
  same <- setequal(group$pop1$person_id, pair$person_id) &&
    setequal(group$pop2$person_id, pair$person_id)
  status <- if (same) "aligned" else "partial_overlap"
  if (!isTRUE(matches(group$pop1, order[1])) || !isTRUE(matches(group$pop2, order[2]))) {
    status <- "incompatible_definitions"
  }
  if (!common) status <- "disjoint_populations"
  list(status = status, n_genetic = length(ids), n_overlap = overlap,
       n_common_margins = common, n_cross = nrow(group$cross))
}

# All methods share the stratum's native genetic score and the union pedigree.
biv_stratum <- function(inputs, pair, group, p_rows, a, request) {
  pop <- biv_population(pair, group, request$trait[1] == request$trait1[1])
  rc <- a$relatedness
  ids <- unique(c(pair$person_id, if (!inherits(group, "error")) {
    unlist(lapply(group, `[[`, "person_id"), use.names = FALSE)
  }))
  # Bind as promises so missing points and incompatible rows need no pedigree passes.
  evaluate <- function(ped, score_a) {
    rbindlist(lapply(seq_len(nrow(p_rows)), function(i) {
      p <- p_rows[i]
      wanted <- request[method == p$method]
      history <- if (is.finite(p$age) && nrow(pair)) rp_observation(pair, p$age)$n else NA_integer_
      target <- pop$status
      if (isTRUE(history > 0L)) target <- "incompatible_observation"
      if (!all(wanted$compatible)) target <- "declared_incompatible"
      ok <- !(target %chin% c("declared_incompatible", "incompatible_observation",
                              "incompatible_definitions", "disjoint_populations"))
      joint <- biv_intervals(p, a, ok, "residual_covariance" %chin% wanted$parameter,
                             "bivariate_heritability" %chin% wanted$parameter, ped, score_a,
                             rp_person_influence(pair, p, ped$engine))
      row <- copy(p[, c(inputs$study$stratify, "trait1", "trait2", "method", "age", "max_age", "n",
                        "status", "note", "observation", "rp", SANDWICH_COLUMNS), with = FALSE])
      cols <- c("age", "max_age", "n", "status", "note", SANDWICH_COLUMNS)
      setnames(row, cols, paste0("rp_", cols))
      gene <- copy(a[, c("index_trait", "relatives_trait", "relationship", "relatedness", RG_AGES,
                         "rhh", "status", "note", SANDWICH_COLUMNS), with = FALSE])
      cols <- c("status", "note", SANDWICH_COLUMNS)
      setnames(gene, cols, paste0("rhh_", cols))
      row[, `:=`(requested_age = wanted$age[1], shared_observation = p$shared_observation,
                 compatibility = target, n_history_conflicts = history, n_genetic = pop$n_genetic,
                 n_overlap = pop$n_overlap, n_common_margins = pop$n_common_margins,
                 n_cross = pop$n_cross, cif_ages_differ = p$age != a$age_kc | p$age != a$age_kf,
                 h2_ages_differ = p$age != a$age_h2_t1 | p$age != a$age_h2_t2)]
      cbind(row, gene, joint)
    }))
  }
  evaluate(sandwich_pedigree(inputs, ids), rhh_person_influence(a, group, rc))
}

biv_direction <- function(inputs, request, p, a, pair, ttes) {
  strata <- inputs$study$stratify
  p <- p[method %chin% request$method]
  groups <- unique(p[, ..strata])
  rbindlist(lapply(seq_len(nrow(groups)), function(i) {
    key <- groups[i]
    # Step 2 reads strata as text; the checked pedigree can retain integer birth years.
    native_key <- lapply(key, as.character)
    gene <- a[native_key, on = strata]
    if (is.na(gene$status)) {
      gene[, `:=`(index_trait = request$trait[1], relatives_trait = request$relatives_trait[1],
                  relationship = request$relationship[1], relatedness = a$relatedness[1],
                  status = "no_native_point", variance_status = "no_native_point",
                  note = "no eligible index stratum")]
    }
    group <- if (inherits(ttes, "error")) {
      ttes
    } else {
      lapply(ttes, function(tte) tte[native_key, on = strata, nomatch = NULL])
    }
    biv_stratum(inputs, pair[key, on = strata, nomatch = NULL], group,
                p[key, on = strata], gene, request)
  }))
}
