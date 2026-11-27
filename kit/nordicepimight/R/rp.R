RP_METHODS <- c("prevalence", "holst_ipcw", "dual_cif")
RP_WEIGHT_COLUMNS <- c("weight_min", "weight_median", "weight_max", "weight_ess")

rp_stratum <- function(pair, group, methods, age, shared_observation, cache, pedigree) {
  n <- nrow(pair)
  max_age <- if (n) as.integer(min(max(pair$time1), max(pair$time2))) else NA_integer_
  horizon <- age %||% max_age
  unavailable <- if (!n) {
    list(status = "no_eligible_people", note = "no probands eligible for both traits")
  } else if (horizon > max_age) {
    list(status = "unsupported_age", note = "requested age exceeds common observed follow-up")
  }
  adjusted <- NULL
  incompatible <- NA_integer_
  if (is.null(unavailable)) {
    case1 <- pair$status1 == 1L & pair$time1 < horizon
    case2 <- pair$status2 == 1L & pair$time2 < horizon
    if (any(methods != "prevalence")) {
      check <- rp_observation(pair, horizon)
      incompatible <- check$n
      if (check$n) {
        adjusted <- list(status = "incompatible_observation",
                         note = sprintf("%d inconsistent histories, %d non-death competing recodes",
                                        check$conflicts, check$recoded))
      } else if (!shared_observation) {
        adjusted <- list(status = "unknown_observation",
                         note = "shared Step 0 coverage unconfirmed")
      }
    }
  }
  estimate <- function(method) {
    value <- unavailable
    if (is.null(value) && method != "prevalence") value <- adjusted
    if (is.null(value)) {
      value <- switch(method,
                      prevalence = list(k = c(mean(case1), mean(case2), mean(case1 & case2))),
                      holst_ipcw = rp_ipcw(pair, horizon, case1, case2),
                      dual_cif = rp_cif(pair, horizon, cache, group))
    }
    k <- value$k %||% rep(NA_real_, 3L)
    out <- tetrachoric_from_risks(k[1L], k[2L], k[3L])
    if (!is.null(value$status)) out[, `:=`(status = value$status, note = value$note)]
    observation <- if (method != "prevalence" && is.null(unavailable) && is.null(adjusted)) {
      "compatible with shared Step 0 observation"
    } else {
      NA_character_
    }
    out[, `:=`(method = method, age = horizon, max_age = max_age, n = n,
               observation = observation, n_incompatible = incompatible,
               n_resolved = value$n_resolved %||% NA_integer_)]
    for (s in RP_WEIGHT_COLUMNS) set(out, j = s, value = value[[s]] %||% NA_real_)
    variance <- sandwich_summary(out$rp, out$status, out$note, pedigree_variance(
      pedigree, rp_person_influence(pair, out, pedigree$engine, value$process)
    ))
    cbind(out, variance)
  }
  rbindlist(lapply(methods, estimate))
}

# One result per requested method and stratum, on the eligibility intersection.
# inputs is the object written by check to 1_check/inputs.rds.
estimate_rp <- function(inputs, trait1, trait2, methods = RP_METHODS, age = NULL,
                        stratify = inputs$study$stratify, shared_observation = FALSE,
                        pipeline = NULL) {
  rp_estimates(inputs, trait1, trait2, methods, age, stratify, shared_observation, pipeline)
}

rp_estimates <- function(inputs, trait1, trait2, methods, age, stratify, shared_observation,
                         pipeline, pair = NULL) {
  traits <- c(trait1, trait2)
  if (!is.character(traits) || length(trait1) != 1L || length(trait2) != 1L ||
        anyDuplicated(traits) || !all(traits %in% inputs$traits$trait)) {
    stop("supply two different traits in the checked trait list", call. = FALSE)
  }
  traits <- sort(traits, method = "radix")
  if (!is.character(methods) || !length(methods) || !all(methods %in% RP_METHODS)) {
    stop("methods must name prevalence, holst_ipcw or dual_cif", call. = FALSE)
  }
  methods <- unique(methods)
  if (!is.null(age)) {
    age <- as_whole(age, 0, .Machine$integer.max)
    if (is.na(age)) stop("age must be one non-negative integer", call. = FALSE)
  }
  if (!is.logical(shared_observation) || length(shared_observation) != 1L ||
        is.na(shared_observation)) stop("shared_observation must be TRUE or FALSE", call. = FALSE)
  stratify <- as.character(stratify)
  reserved <- c("person_id", "time1", "time2", "status1", "status2", "recoded1", "recoded2",
                "trait1", "trait2", "age", "max_age", "n", "method", "note", "status", "rp",
                "observation", "n_resolved", "n_incompatible", RP_WEIGHT_COLUMNS, SANDWICH_COLUMNS,
                "k1", "k2", "k12", "p00", "p10", "p01", "p11", "tau1", "tau2", "root_error",
                "drp_dk1", "drp_dk2", "drp_dk12")
  if (anyDuplicated(stratify) || !all(stratify %in% names(inputs$pedigree)) ||
        any(stratify %in% reserved)) stop("invalid or conflicting stratum columns", call. = FALSE)
  pair <- pair %||% rp_pair(inputs, traits, stratify)
  cache <- vector("list", 2L)
  if ("dual_cif" %in% methods && !is.null(pipeline)) {
    cache <- lapply(1:2, function(i) rp_cached_margin(pipeline, traits[i], pair, i, stratify))
  }
  analyze <- function(rows, group) {
    rp_stratum(rows, group, methods, age, shared_observation, cache,
               sandwich_pedigree(inputs, rows$person_id))
  }
  if (length(stratify)) {
    strata <- unique(inputs$pedigree[id %chin% inputs$population, ..stratify])
    if (anyNA(strata)) stop("missing stratum value in the study population", call. = FALSE)
    setorderv(strata, stratify)
    out <- pair[strata, analyze(.SD[!is.na(person_id)], .BY), on = stratify, by = .EACHI]
  } else {
    out <- analyze(pair, list())
  }
  out[, `:=`(trait1 = traits[1L], trait2 = traits[2L])]
  setcolorder(out, c("trait1", "trait2", stratify, "age", "max_age", "method", "n",
                     "k1", "k2", "k12", "rp", "status", "note"))
  out[]
}
