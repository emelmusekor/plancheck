# scale_plan.R -- independent R re-implementation of the questionnaire ("scale") plan (Supplementary Note 13, Table S48).
# Eight items, loading .70; traits A (items 1-4) and B (items 5-8, reverse-worded, already recoded); trait correlation .50
# (two_traits, claim true) or a single trait (one_trait, claim false); outcome y = .30 * B (or the single trait) + noise;
# items 5-8 also load w on a wording factor; N = 300.
# Step 1: Horn's parallel analysis, 95th percentile of eigenvalues of 1,000 random normal N x 8 data sets (thresholds computed
# once); number of dimensions = number of leading eigenvalues above their thresholds, counted from the first.
# Step 2 (if two dimensions): OLS of y on the two subscale means; target ending "two dimensions, B significant" (p < .05).
# Criteria: target rate >= .80 in two_traits, <= .05 in one_trait, three-way verdict (plancheck_core.R).
# Run: Rscript scale_plan.R [R] [seed]    (default R = 1000, seed = 20261210). SIMULATED DATA ONLY.
args <- commandArgs(trailingOnly = TRUE)
here <- if (length(a <- grep("^--file=", commandArgs(), value = TRUE))) dirname(sub("^--file=", "", a)) else "."
source(file.path(here, "plancheck_core.R"))
R <- if (length(args) >= 1) as.integer(args[1]) else 1000L
seed <- if (length(args) >= 2) as.integer(args[2]) else 20261210L
N <- 300; P <- 8; LAM <- .70; RHO <- .50; GAM <- .30; WS <- seq(0, .5, by = .1)
PA_SETS <- 1000; PA_SEED <- seed + 999999L
ENDINGS <- c("one dimension", "two dimensions, B significant", "two dimensions, B not significant",
             "three or more dimensions", "failed fit")
TARGET <- ENDINGS[2]

t0 <- Sys.time()
set.seed(PA_SEED, kind = "Mersenne-Twister", normal.kind = "Inversion")
ev_rand <- t(vapply(seq_len(PA_SETS), function(i)
  eigen(cor(matrix(rnorm(N * P), N, P)), symmetric = TRUE, only.values = TRUE)$values, numeric(P)))
pa_thr <- apply(ev_rand, 2, quantile, probs = .95, type = 7)
cat("PA thresholds:", round(pa_thr, 4), "\n")

n_dims <- function(ev) { above <- ev > pa_thr; if (!above[1]) 0L else { k <- which(!above); if (length(k)) k[1] - 1L else P } }

slope_B_p <- function(x, y) {
  X <- cbind(1, rowMeans(x[, 1:4]), rowMeans(x[, 5:8]))
  f <- lm.fit(X, y); rss <- sum(f$residuals^2); df <- N - 3
  se <- sqrt(rss / df * solve(crossprod(X))[3, 3])
  unname(2 * pt(-abs(f$coefficients[3] / se), df))
}

one_rep <- function(scen, w) {                   # random numbers drawn in the same order whatever w and the scenario
  Z <- matrix(rnorm(N * 2), N, 2); M <- rnorm(N); E <- matrix(rnorm(N * P), N, P); ey <- rnorm(N)
  A <- Z[, 1]; B <- if (scen == "two_traits") RHO * Z[, 1] + sqrt(1 - RHO^2) * Z[, 2] else A
  x <- cbind(LAM * A + sqrt(1 - LAM^2) * E[, 1:4], LAM * B + w * M + sqrt(1 - LAM^2 - w^2) * E[, 5:8])
  y <- GAM * B + sqrt(1 - GAM^2) * ey
  res <- tryCatch(list(k = n_dims(eigen(cor(x), symmetric = TRUE, only.values = TRUE)$values), p = slope_B_p(x, y)),
                  error = function(e) list(k = NA_integer_, p = NA_real_))
  end <- if (is.na(res$k) || !is.finite(res$p) || res$k == 0) "failed fit" else if (res$k == 1) "one dimension" else
    if (res$k >= 3) "three or more dimensions" else if (res$p < .05) TARGET else ENDINGS[3]
  c(k = res$k, p = res$p, end = end)
}

scen_off <- c(two_traits = 0L, one_trait = 100000L)   # replication i of scenario s: set.seed(seed + off_s + i), same for every w
rows <- list()
for (w in WS) {
  r <- list()
  for (s in names(scen_off)) {
    reps <- run_reps(R, seed + scen_off[[s]], function(i) one_rep(s, w))
    m <- do.call(rbind, reps); k <- as.integer(m[, "k"]); p <- as.numeric(m[, "p"])
    ce <- count_endings(m[, "end"], ENDINGS)
    r[[s]] <- c(setNames(ce$share, paste0("share:", ENDINGS)),
                pa_0 = mean(k == 0), pa_1 = mean(k == 1), pa_2 = mean(k == 2), pa_3plus = mean(k >= 3),
                step2_alone_reject = mean(p < .05))
  }
  pt_ <- r$two_traits[[paste0("share:", TARGET)]]; pf_ <- r$one_trait[[paste0("share:", TARGET)]]
  v <- judge_plan(pt_, pf_, R)
  for (s in names(scen_off)) rows[[length(rows) + 1]] <- data.frame(w = w, scenario = s, R = R, t(r[[s]]), check.names = FALSE,
    plan_rate_target = r[[s]][[paste0("share:", TARGET)]],
    verdict = if (s == "two_traits") v[["true_verdict"]] else v[["false_verdict"]])
  cat(sprintf("w=%.1f true %.3f (%s) false %.3f (%s)\n", w, pt_, v[["true_verdict"]], pf_, v[["false_verdict"]]))
}
res <- do.call(rbind, rows)
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
write.csv(res, file.path(here, "r_scale_plan_sensitivity.csv"), row.names = FALSE)
writeLines(c(sprintf("R=%d seed=%d PA_SETS=%d PA_SEED=%d elapsed_seconds=%.1f", R, seed, PA_SETS, PA_SEED, el),
             paste("PA thresholds:", paste(round(pa_thr, 4), collapse = " ")), R.version.string),
           file.path(here, "r_scale_plan_runinfo.txt"))
cat(sprintf("elapsed %.1f s\n", el))
