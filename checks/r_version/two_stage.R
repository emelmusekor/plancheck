# two_stage.R -- independent R re-implementation of the two-stage test plan (manuscript Table 2).
# Plan: Levene's test of equal variances with medians (Brown-Forsythe; one-way ANOVA F on absolute deviations
# from the group medians), alpha = .05; if not significant compare means by Student's t, otherwise Welch's t.
# Conclusion counted: "the groups differ" (the chosen test has p < .05). Groups n = 20 (SD = ratio) and 60 (SD = 1);
# mean difference 0 (conclusion false) or 0.8 (true). SIMULATED DATA ONLY.
# Run: Rscript two_stage.R [R] [seed]      (default R = 50000, seed = 20261206)
args <- commandArgs(trailingOnly = TRUE)
here <- if (length(a <- grep("^--file=", commandArgs(), value = TRUE))) dirname(sub("^--file=", "", a)) else "."
source(file.path(here, "plancheck_core.R"))
R <- if (length(args) >= 1) as.integer(args[1]) else 50000L
seed <- if (length(args) >= 2) as.integer(args[2]) else 20261206L
n1 <- 20; n2 <- 60; delta <- 0.8; ratios <- c(1, 1.5, 2, 3); alpha <- .05

row_var <- function(m) { mu <- rowMeans(m); rowSums((m - mu)^2) / (ncol(m) - 1) }
row_median <- function(m) apply(m, 1, median)

t_tests <- function(x, y) {                     # x, y: R x n matrices; returns Student and Welch p values per row
  m1 <- rowMeans(x); m2 <- rowMeans(y); v1 <- row_var(x); v2 <- row_var(y); a <- ncol(x); b <- ncol(y)
  sp <- ((a - 1) * v1 + (b - 1) * v2) / (a + b - 2)
  ts <- (m1 - m2) / sqrt(sp * (1 / a + 1 / b))
  se2 <- v1 / a + v2 / b; tw <- (m1 - m2) / sqrt(se2)
  dfw <- se2^2 / ((v1 / a)^2 / (a - 1) + (v2 / b)^2 / (b - 1))
  list(student = 2 * pt(-abs(ts), a + b - 2), welch = 2 * pt(-abs(tw), dfw))
}

levene_median_p <- function(x, y) {              # one-way ANOVA F test on |obs - group median|, df = (1, N - 2)
  zx <- abs(x - row_median(x)); zy <- abs(y - row_median(y)); a <- ncol(zx); b <- ncol(zy)
  mx <- rowMeans(zx); my <- rowMeans(zy); g <- (a * mx + b * my) / (a + b)
  ssb <- a * (mx - g)^2 + b * (my - g)^2
  ssw <- rowSums((zx - mx)^2) + rowSums((zy - my)^2)
  pf((ssb / 1) / (ssw / (a + b - 2)), 1, a + b - 2, lower.tail = FALSE)
}

t0 <- Sys.time(); out <- list(); k <- 0
for (ratio in ratios) for (truth in c("false", "true")) {
  k <- k + 1
  set.seed(seed + k, kind = "Mersenne-Twister", normal.kind = "Inversion")
  mu <- if (truth == "true") delta else 0
  x <- matrix(rnorm(R * n1, mu, ratio), R, n1, byrow = TRUE)
  y <- matrix(rnorm(R * n2, 0, 1), R, n2, byrow = TRUE)
  pl <- levene_median_p(x, y); tt <- t_tests(x, y)
  plan <- ifelse(pl < alpha, tt$welch, tt$student)
  out[[k]] <- data.frame(sd_ratio = ratio, conclusion_is = truth, R = R,
                         pretest_significant = mean(pl < alpha), student_always = mean(tt$student < alpha),
                         welch_always = mean(tt$welch < alpha), plan_as_written = mean(plan < alpha))
  cat(sprintf("%4.1f %-5s pre %.4f stu %.4f wel %.4f plan %.4f\n", ratio, truth, out[[k]]$pretest_significant,
              out[[k]]$student_always, out[[k]]$welch_always, out[[k]]$plan_as_written))
}
res <- do.call(rbind, out)
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
write.csv(res, file.path(here, "r_second_chain_pretest.csv"), row.names = FALSE)
writeLines(c(sprintf("R=%d seed=%d (row k uses set.seed(seed + k), k = 1..8) elapsed_seconds=%.1f", R, seed, el),
             R.version.string), file.path(here, "r_second_chain_pretest_runinfo.txt"))
cat(sprintf("elapsed %.1f s\n", el))
