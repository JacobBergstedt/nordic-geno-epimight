# Reverse Kaplan-Meier on one observation per person. At an exact tie the
# clinical/horizon completions leave before the censor hazard is formed.
# A complete pair is weighted by 1 / P(C >= B), the left limit at its resolution.
rp_pair_weights <- function(pair, horizon) {
  unresolved <- (pair$status1 == 0L & pair$time1 < horizon) |
    (pair$status2 == 0L & pair$time2 < horizon)
  record <- data.table(time = pmin(pmax(pair$time1, pair$time2), horizon), lost = unresolved)
  jumps <- record[, .(n = .N, losses = sum(lost)), keyby = time]
  at_risk <- rev(cumsum(rev(jumps$n)))
  after_completions <- at_risk - (jumps$n - jumps$losses)
  hazard <- jumps$losses / pmax(1, after_completions)
  g_left <- c(1, utils::head(cumprod(1 - hazard), -1L))
  index <- match(record$time, jumps$time)
  probability <- g_left[index]
  list(resolved = !unresolved, weight = fifelse(unresolved, 0, 1 / probability),
       index = index, hazard = hazard, remaining = at_risk - jumps$n)
}

rp_ipcw <- function(pair, horizon, case1, case2) {
  observed <- rp_pair_weights(pair, horizon)
  w <- observed$weight[observed$resolved]
  ok <- length(w) > 0L && all(is.finite(w) & w > 0)
  if (!ok) {
    return(list(k = rep(NA_real_, 3L), n_resolved = length(w), status = "no_ipcw_support",
                note = "no resolved pairs with supported inverse censoring weights"))
  }
  weights <- observed$weight
  total <- sum(w)
  list(k = c(sum(weights[case1]), sum(weights[case2]), sum(weights[case1 & case2])) / total,
       process = observed, n_resolved = length(w), weight_min = min(w),
       weight_median = stats::median(w), weight_max = max(w), weight_ess = total^2 / sum(w^2))
}
