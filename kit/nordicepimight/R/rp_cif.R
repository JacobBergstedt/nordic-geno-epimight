# Reuse a populated Pipeline's unrounded population CIF only in strata with
# exactly the same probands, statuses and integer ages as the paired analysis.
rp_cached_margin <- function(pipeline, trait, pair, index, stratify) {
  args <- cif_args(stratify, trait)
  curve <- pipeline$get_results("cif", args)
  if (is.null(curve)) return(NULL)
  source <- copy(do.call(pipeline$get_tte, args))
  source[, trait_age := as.integer(trait_age)]
  target <- pair[, c("person_id", stratify), with = FALSE]
  target[, `:=`(trait_age = as.integer(pair[[paste0("time", index)]]),
                trait_status = pair[[paste0("status", index)]])]
  curve <- copy(curve[, c(stratify, "age", "cif"), with = FALSE])
  for (s in stratify) {
    set(source, j = s, value = as.character(source[[s]]))
    set(target, j = s, value = as.character(target[[s]]))
    set(curve, j = s, value = as.character(curve[[s]]))
  }
  source <- source[, names(target), with = FALSE]
  difference <- rbind(fsetdiff(source, target), fsetdiff(target, source))
  if (!nrow(difference)) return(curve)
  if (!length(stratify)) return(NULL)
  curve[!unique(difference[, ..stratify]), on = stratify]
}

rp_cif_at_age <- function(engine, id, time, status, horizon, cache = NULL, group = list()) {
  if (!is.null(cache)) {
    if (length(group)) {
      cache <- cache[lapply(group, as.character), on = names(group), nomatch = NULL]
    }
    value <- cache[age == horizon, cif]
    if (length(value) == 1L && is.finite(value)) return(value)
  }
  before <- time < horizon
  # The caller has checked support. A zero needs evidence in the endpoint
  # records; an absent CIF row can also mean a gap between reported jump ages.
  if (!any(before & status == 1L)) return(0)
  tte <- data.table(person_id = id, trait_age = as.integer(pmin(time, horizon)),
                    trait_status = fifelse(before, status, 0L))
  # Capping at h creates an ordinary trailing row carrying F(h-), including
  # when h was between reported ages. No event in bin h enters the estimate.
  value <- engine$run(tte = tte)[age == horizon, cif]
  if (length(value) != 1L || !is.finite(value)) stop("EPIMIGHT returned no supported CIF at age")
  value
}

rp_cif <- function(pair, horizon, cache, group) {
  engine <- epimight::CumulativeIncidenceAnalysis$new()
  dual <- rp_dual_endpoint(pair)
  list(k = c(rp_cif_at_age(engine, pair$person_id, pair$time1, pair$status1, horizon,
                           cache[[1L]], group),
             rp_cif_at_age(engine, pair$person_id, pair$time2, pair$status2, horizon,
                           cache[[2L]], group),
             rp_cif_at_age(engine, pair$person_id, dual$time, dual$status, horizon)))
}
