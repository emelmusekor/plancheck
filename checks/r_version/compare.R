# compare.R -- compares the R results with the published Python outputs; writes comparison_tables.md
here <- if (length(a <- grep("^--file=", commandArgs(), value = TRUE))) dirname(sub("^--file=", "", a)) else "."
source(file.path(here, "plancheck_core.R"))
fmt <- function(df) {
  num <- vapply(df, is.numeric, logical(1)); df[num] <- lapply(df[num], function(v) sprintf("%.4f", v))
  c(paste("|", paste(names(df), collapse = " | "), "|"), paste0(paste(rep("|---", ncol(df)), collapse = ""), "|"),
    apply(df, 1, function(r) paste("|", paste(r, collapse = " | "), "|")))
}
L <- character()
# two-stage
r <- read.csv(file.path(here, "r_second_chain_pretest.csv")); py <- read.csv(file.path(here, "py_second_chain_pretest.csv"))
cols <- c("pretest_significant", "student_always", "welch_always", "plan_as_written")
ts <- do.call(rbind, lapply(seq_len(nrow(r)), function(i) do.call(rbind, lapply(cols, function(cn)
  cbind(data.frame(sd_ratio = sprintf("%.1f", r$sd_ratio[i]), conclusion = r$conclusion_is[i], rate = cn),
        compare_rates(r[i, cn], r$R[i], py[i, cn], py$R[i]))))))
L <- c(L, "## Two-stage test (Table 2), R = 50,000 per row in both", "", fmt(ts), "",
       sprintf("Within 2 SE: %d of %d. Largest |diff|/SE: %.2f.", sum(ts$within_2se), nrow(ts), max(abs(ts$diff) / ts$se_diff)), "")
# scale plan
r <- read.csv(file.path(here, "r_scale_plan_sensitivity.csv"), check.names = FALSE)
py <- read.csv(file.path(here, "py_scale_plan_sensitivity.csv"), check.names = FALSE)
cols <- c(grep("^share:", names(py), value = TRUE), "pa_0", "pa_1", "pa_2", "pa_3plus", "step2_alone_reject")
sc <- do.call(rbind, lapply(seq_len(nrow(r)), function(i) {
  j <- which(abs(py$w - r$w[i]) < 1e-9 & py$scenario == r$scenario[i])
  do.call(rbind, lapply(cols, function(cn) cbind(data.frame(w = sprintf("%.1f", r$w[i]), scenario = r$scenario[i], rate = cn),
    compare_rates(r[i, cn], r$R[i], py[j, cn], py$R[j]))))
}))
key <- sc[sc$rate %in% c("share:two dimensions, B significant", "share:one dimension", "pa_2", "step2_alone_reject"), ]
L <- c(L, "## Questionnaire plan (Table S48), R = 1,000 per cell in both",
       "", "Key columns (all compared columns are in comparison_scale_all.csv):", "", fmt(key), "",
       sprintf("All columns: within 2 SE in %d of %d comparisons (%d comparisons have both values 0 or both 1 and SE 0). Largest |diff|/SE: %.2f.",
               sum(sc$within_2se), nrow(sc), sum(sc$se_diff == 0), max(abs(sc$diff[sc$se_diff > 0]) / sc$se_diff[sc$se_diff > 0])), "")
write.csv(sc, file.path(here, "comparison_scale_all.csv"), row.names = FALSE)
write.csv(ts, file.path(here, "comparison_two_stage.csv"), row.names = FALSE)
# verdicts
v <- merge(r[, c("w", "scenario", "plan_rate_target", "verdict")], py[, c("w", "scenario", "plan_rate_target", "verdict")],
           by = c("w", "scenario"), suffixes = c("_R", "_Py"))
v$same <- v$verdict_R == v$verdict_Py
L <- c(L, "## Plan-level verdicts (questionnaire plan)", "", fmt(v), "", sprintf("Same verdict in %d of %d cells.", sum(v$same), nrow(v)))
writeLines(L, file.path(here, "comparison_tables.md"))
cat(L, sep = "\n")
