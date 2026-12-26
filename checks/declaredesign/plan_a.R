# Plan A of the running example, written with DeclareDesign (Blair et al., 2019) instead of plancheck.  SIMULATED DATA ONLY.
# Rscript plan_a.R [data sets per scenario] [seed]      (1,000 data sets take about two minutes)
library(DeclareDesign)

plan_a <- function(data) {
  effect <- function(fit) summary(fit)$coefficients["program", c("Estimate", "Pr(>|t|)")]
  low  <- effect(lm(y ~ program * high, data))                       # reference group: low prior knowledge
  high <- effect(lm(y ~ program * I(1 - high), data))
  p_interaction <- summary(lm(y ~ program * high, data))$coefficients["program:high", "Pr(>|t|)"]
  ending <- if (p_interaction >= .05) "no difference shown"
    else if (low[1] > high[1] && low[1] > 0 && low[2] < .05)
      if (high[2] >= .05) "only the low group" else if (high[1] > 0) "both groups" else "another pattern"
    else "another pattern"
  data.frame(estimate = as.numeric(ending == "only the low group"))
}

d_low <- .5; d_high <- 0; N <- 1024
design <-
  declare_model(N = N, program = rep(0:1, N / 2), high = rep(0:1, each = N / 2),
                y = program * ifelse(high == 1, d_high, d_low) + rnorm(N)) +
  declare_inquiry(only_low = as.numeric(d_low > 0 && d_high == 0)) +
  declare_estimator(handler = label_estimator(plan_a), inquiry = "only_low", label = "plan A")

args <- as.integer(commandArgs(TRUE))
R <- if (length(args) > 0) args[1] else 1000L
seed <- if (length(args) > 1) args[2] else 20270104L
set.seed(seed)
scenarios <- redesign(design, d_low = c(.5, 0), d_high = c(0, .5, .2, -.2))
rates <- diagnose_design(scenarios, sims = R, bootstrap_sims = 0,
                         diagnosands = declare_diagnosands(conclusion_rate = mean(estimate)))
out <- rates$diagnosands_df[, c("d_low", "d_high", "conclusion_rate")]
out$mcse <- sqrt(out$conclusion_rate * (1 - out$conclusion_rate) / R)
print(out, row.names = FALSE, digits = 3)
write.csv(out, sprintf("plan_a_seed%d_R%d.csv", seed, R), row.names = FALSE)
