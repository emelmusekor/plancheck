# plancheck_core.R -- independent re-implementation in R (base R + stats only) of the core rules of the
# plan-check template (plan_check_template.py). Written from the rules as described in the manuscript and
# the template's comments, not translated line by line. Random streams differ from the Python original
# (R's Mersenne-Twister with set.seed, not NumPy's PCG64), so results agree only within Monte Carlo error.
# SIMULATED DATA ONLY.

# Rate and its Monte Carlo standard error sqrt(p(1-p)/n).
mc_rate <- function(x) {
  x <- as.logical(x); n <- length(x); p <- mean(x)
  c(rate = p, mcse = sqrt(p * (1 - p) / n), n = n)
}

# Single-estimand judgement: bias, coverage, rejection rate, each with MCSE; failed fits (non-finite) dropped and counted.
judge_estimand <- function(est, lo, hi, p, truth,
                           crit = list(rel_bias = .10, small_truth = .05, small_bias_sd = .10,
                                       cov_lo = .91, cov_hi = .98, power = .80, typeI = .05, typeI_k = 2)) {
  ok <- is.finite(est) & is.finite(lo) & is.finite(hi) & is.finite(p)
  est <- est[ok]; lo <- lo[ok]; hi <- hi[ok]; p <- p[ok]; n <- length(est)
  err <- est - truth; s <- sd(est)
  cv <- mc_rate(lo <= truth & truth <= hi); rj <- mc_rate(p < .05)
  small <- abs(truth) < crit$small_truth
  bias_stat <- if (small) abs(mean(err)) / s else mean(err) / truth
  bias_ok <- abs(bias_stat) < if (small) crit$small_bias_sd else crit$rel_bias
  rate_ok <- if (small) abs(rj[["rate"]] - crit$typeI) <= crit$typeI_k * sqrt(.05 * .95 / n) else rj[["rate"]] >= crit$power
  list(n = n, failed = sum(!ok), truth = truth, mean = mean(est), bias = mean(err), bias_mcse = s / sqrt(n),
       coverage = cv[["rate"]], cov_mcse = cv[["mcse"]], reject = rj[["rate"]], rej_mcse = rj[["mcse"]],
       bias_ok = bias_ok, cov_ok = cv[["rate"]] >= crit$cov_lo && cv[["rate"]] <= crit$cov_hi, rate_ok = rate_ok)
}

# Three-way verdict of a rate against a threshold. The variance p(1-p) is floored at thr(1-thr), so a rate of
# 0 or 1 is not given a zero MCSE; within 2 MCSE of the threshold the verdict is "undetermined".
# kind = "min": rate must reach thr; kind = "max": rate must not exceed thr.
verdict <- function(p, thr, n, kind = c("min", "max")) {
  kind <- match.arg(kind)
  se <- sqrt(max(p * (1 - p), thr * (1 - thr)) / n)
  if (abs(p - thr) <= 2 * se) return("undetermined")
  pass <- if (kind == "min") p >= thr else p <= thr
  if (pass) "met" else "not met"
}

# Run R replications of one scenario. one_rep(i) must return a list (one data set analysed with every planned
# analysis). Replication i uses set.seed(seed + i), so the same index gives the same random numbers whatever the
# other settings are (common random numbers across a sensitivity grid).
run_reps <- function(R, seed, one_rep) {
  lapply(seq_len(R), function(i) { set.seed(seed + i, kind = "Mersenne-Twister", normal.kind = "Inversion"); one_rep(i) })
}

# Count plan endings: ends is a character vector (one ending per replication), endings the full list of endings.
count_endings <- function(ends, endings) {
  R <- length(ends)
  share <- vapply(endings, function(e) mean(ends == e), numeric(1))
  data.frame(ending = endings, share = share, mcse = sqrt(share * (1 - share) / R), row.names = NULL)
}

# Plan-level judgement: target rate where the conclusion is true must be >= true_min, where false <= false_max.
judge_plan <- function(p_true, p_false, R, true_min = .80, false_max = .05) {
  c(true_verdict = verdict(p_true, true_min, R, "min"), false_verdict = verdict(p_false, false_max, R, "max"))
}

# Difference between two independent simulation estimates of a rate (different RNGs). The SE uses the pooled rate,
# so that a cell that is 0 in one run and small in the other does not get a zero SE.
compare_rates <- function(p_r, R_r, p_py, R_py) {
  pbar <- (p_r * R_r + p_py * R_py) / (R_r + R_py)
  se <- sqrt(pbar * (1 - pbar) * (1 / R_r + 1 / R_py))
  d <- p_r - p_py
  data.frame(R_value = p_r, Py_value = p_py, diff = d, se_diff = se,
             within_2se = abs(d) <= 2 * se + 1e-12)
}
