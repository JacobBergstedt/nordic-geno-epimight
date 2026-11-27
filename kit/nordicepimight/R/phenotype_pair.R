# Start from the exact dated, checked rows. apply_rules changes the effective
# age (including a trait2 recode); its original date column can then be stale.
rp_proband_outcomes <- function(inputs, trait_name) {
  def <- inputs$traits[trait == trait_name]
  rows <- copy(inputs$trait_data[[def$file_path]])
  rows[, birth_date := inputs$pedigree$birth_date[chmatch(id, inputs$pedigree$id)]]
  onsets <- if (def$exclude_trait2 != "none") {
    path <- inputs$traits[trait == def$trait2, file_path]
    inputs$trait_data[[path]][status == 1L]
  }
  ruled <- apply_rules(rows, def, onsets, inputs$study$study_end)$probands
  at <- chmatch(ruled$id, rows$id)
  recoded <- ruled$status == 2L & (rows$status[at] != 2L | ruled$age != rows$age[at])
  data.table(person_id = ruled$id, time = ruled$age, status = ruled$status, recoded = recoded)
}

rp_pair <- function(inputs, traits, stratify) {
  outcomes <- lapply(traits, function(trait) rp_proband_outcomes(inputs, trait))
  if (any(vapply(outcomes, function(x) anyDuplicated(x$person_id) > 0L, logical(1)))) {
    stop("duplicate person in checked phenotype records", call. = FALSE)
  }
  pair <- merge(outcomes[[1L]], outcomes[[2L]], by = "person_id", suffixes = c("1", "2"))
  at <- chmatch(pair$person_id, inputs$pedigree$id)
  for (s in stratify) set(pair, j = s, value = inputs$pedigree[[s]][at])
  pair
}

# Step 0 specifies death while unaffected (2), first loss/end (0), and
# diagnosis winning same-day ties. Check the shared clock only as far as needed.
rp_observation <- function(pair, horizon) {
  ended1 <- pair$status1 != 1L & pair$time1 < horizon
  ended2 <- pair$status2 != 1L & pair$time2 < horizon
  contradiction <- (ended1 & pair$time1 < pair$time2) | (ended2 & pair$time2 < pair$time1) |
    (ended1 & ended2 & pair$status1 != pair$status2)
  recoded <- (pair$recoded1 & ended1) | (pair$recoded2 & ended2)
  list(n = sum(contradiction | recoded), recoded = sum(recoded), conflicts = sum(contradiction))
}

# With a common observation end the later dated record resolves the dual TTE.
# Only the part before the horizon is used; a diagnosis already attained is permanent.
rp_dual_endpoint <- function(pair) {
  both <- pair$status1 == 1L & pair$status2 == 1L
  death <- pair$status1 == 2L | pair$status2 == 2L
  data.table(time = pmax(pair$time1, pair$time2),
             status = fifelse(both, 1L, fifelse(death, 2L, 0L)))
}
