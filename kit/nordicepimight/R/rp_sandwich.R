# For each marginal or joint indicator, differentiate the normalized complete-
# pair estimate and its fitted reverse KM. At a tie, a completion contributes
# to neither the same-time loss hazard nor its own inverse-survival multiplier.
rp_ipcw_influence <- function(indicators, k, process) {
  z <- sweep(indicators, 2L, k) * (process$weight / sum(process$weight))
  by_time <- rowsum(z, process$index)
  later <- process$remaining
  hazard <- process$hazard
  at <- process$index
  for (j in seq_len(ncol(z))) {
    tail_sum <- c(rev(cumsum(rev(by_time[-1L, j]))), 0)
    sensitivity <- tail_sum / pmax(1, later)
    before <- c(0, utils::head(cumsum(hazard * sensitivity), -1L))
    z[, j] <- z[, j] - before[at] +
      (!process$resolved) * (1 - hazard[at]) * sensitivity[at]
  }
  z
}

rp_risk_influence <- function(pair, method, horizon, k, engine, process = NULL) {
  if (method == "dual_cif") {
    dual <- rp_dual_endpoint(pair)
    unit <- rep(1, nrow(pair))
    return(cbind(cif_influence_at(engine, pair$time1, pair$status1, unit, horizon, k[1L]),
                 cif_influence_at(engine, pair$time2, pair$status2, unit, horizon, k[2L]),
                 cif_influence_at(engine, dual$time, dual$status, unit, horizon, k[3L])))
  }
  x <- with(pair, status1 == 1L & time1 < horizon)
  y <- with(pair, status2 == 1L & time2 < horizon)
  indicators <- cbind(x, y, x & y)
  if (method == "prevalence") return(sweep(indicators, 2L, k) / nrow(pair))
  rp_ipcw_influence(indicators, k, process %||% rp_pair_weights(pair, horizon))
}

# Regenerate one signed contribution per eligible person from a Phase 2 row.
rp_person_influence <- function(pair, point, engine = epimight:::SandwichAnalysis$new(),
                                process = NULL) {
  g <- c(point$drp_dk1, point$drp_dk2, point$drp_dk12)
  if (any(!is.finite(g))) stop("non-finite tetrachoric gradient")
  k <- c(point$k1, point$k2, point$k12)
  phi <- rp_risk_influence(pair, point$method, point$age, k, engine, process)
  stats::setNames(drop(phi %*% g), pair$person_id)
}
