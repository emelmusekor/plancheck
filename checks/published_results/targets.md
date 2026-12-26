# Validation targets (written before any simulation code), 2026-12-12

Purpose: check that the template's machinery (generate -> planned analyses -> chained choice -> count endings, seeds spawned from one base seed, rates with MCSE) reproduces published simulation results. Targets and criteria below are fixed before running and will not be changed afterwards.

## Agreement criterion (both papers)

Primary (as specified): the published value lies inside the 95% Monte Carlo interval of my estimate, estimate +- 1.96 x MCSE, MCSE = sqrt(p(1-p)/R).
- Rochon-type rates: R = 20,000 per cell (MCSE <= .0036 < .005).
- Nylund-type rates: R = 1,200 per cell (MCSE <= .0145 < .015).

Secondary (pre-specified, reported beside the primary; justification): the published values are themselves Monte Carlo estimates with their own error and are rounded. Rochon et al. used 100,000 pairs (SE <= .0016) and three decimals; Nylund et al. used 500 replications (SE up to .022) and whole percentages. The primary criterion ignores the published error, which matters for Nylund (published SE larger than mine). Secondary: |reproduced - published| <= 1.96 x sqrt(MCSE_mine^2 + SE_pub^2) + rounding half-unit (.0005 Rochon, .005 Nylund), with SE_pub = sqrt(p(1-p)/R_pub) evaluated at the published p (for p = 0 or 1, at p = 1/R_pub). A cell counts as "agree" in the report only under the primary criterion; the secondary is shown as a separate column.

## Paper 1: Rochon, Gondan & Kieser (2012), BMC Medical Research Methodology 12:81

Design copied from the paper (Methods; Results "Entire two-stage procedure"):
- Two equally sized samples, n_X = n_Y = n.
- Pretest: Shapiro-Wilk at alpha_pre. Strategy I: t test if BOTH samples pass (p >= alpha_pre), else Mann-Whitney U. Strategy II: t test if the pooled residuals (x - mean x, y - mean y; 2n values) pass, else U.
- Main test: Student's t (equal variances) or Mann-Whitney U, two-sided alpha = .05. The paper used R 2.14.0 (wilcox.test: exact p for n < 50 without ties, normal approximation with continuity correction otherwise). I mirror this: exact U for n < 50, asymptotic with continuity correction for n = 50.
- Ending counted: share of pairs in which the chosen test is significant. Paper: 100,000 pairs per cell.
- Type I (Table 3): both samples from the same distribution: Exp(1); Uniform[0,1]; N(0,1).
- Power (Table 4): Exp(rate 1) vs Exp(rate 2); U[0,1] vs U[0.2,1.2]; N(0,1) vs N(0.6,1).

Cells (alpha_pre = .050 throughout):

| id | table | strategy | distribution | n | published |
|---|---|---|---|---|---|
| R1 | Table 3 (Type I) | I | exponential | 20 | .050 |
| R2 | Table 3 (Type I) | I | uniform | 20 | .050 |
| R3 | Table 3 (Type I) | I | normal | 20 | .051 |
| R4 | Table 4 (power) | I | exponential 1 vs 2 | 10 | .254 |
| R5 | Table 4 (power) | I | exponential 1 vs 2 | 30 | .610 |
| R6 | Table 4 (power) | I | exponential 1 vs 2 | 50 | .835 |
| R7 | Table 4 (power) | I | uniform shift .2 | 10 | .292 |
| R8 | Table 4 (power) | I | uniform shift .2 | 30 | .714 |
| R9 | Table 4 (power) | I | uniform shift .2 | 50 | .894 |
| R10 | Table 4 (power) | I | normal shift .6 | 10 | .245 |
| R11 | Table 4 (power) | I | normal shift .6 | 30 | .625 |
| R12 | Table 4 (power) | I | normal shift .6 | 50 | .842 |
| R13 | Table 4 (power) | II | exponential 1 vs 2 | 20 | .454 |
| R14 | Table 4 (power) | II | uniform shift .2 | 20 | .542 |
| R15 | Table 4 (power) | II | normal shift .6 | 20 | .459 |

The power cells were preferred because rates far from .05 test more than the Type I cells (where any correct-ish procedure lands near .05).

## Paper 2: Nylund, Asparouhov & Muthen (2007), Structural Equation Modeling 14(4), 535-569

Design copied from the paper (Monte Carlo and population specifications, Tables 1-2; Data analysis models):
- LCA with binary items; conditional item probabilities from Table 2 (p. 548):
  - 8-item simple: item probabilities .85 for the two marker items of each class (items 1-2 class 1, 3-4 class 2, 5-6 class 3, 7-8 class 4), otherwise .10 (odd items) / .20 (even items).
  - 8-item simple, equal sizes: class sizes .25 each. 8-item simple, unequal: .05, .10, .15, .75 (classes 1-4).
  - 10-item complex, unequal: class 1 .85 on all 10 items; class 2 .85 on items 1-5, .20/.10 (even/odd) on 6-10; class 3 .10/.20 on items 1-5, .85 on 6-10; class 4 .10/.20 everywhere (odd .10, even .20). Sizes .05, .10, .15, .75.
- Analysis models: 2- to 6-class LCA (Data Analysis Models, p. 551). BIC = -2logL + p log n, p = (K-1) + K x items. Lowest BIC chooses k.
- Estimation in the paper: Mplus 4.1, ML-EM, random starts "starts = 70 7" (70 initial-stage starts, 7 best to convergence). Mine: NumPy EM, 70 random starts run 20 EM iterations, the 7 best continued to convergence (relative log-likelihood change < 1e-8 or 5,000 iterations), best log-likelihood kept. Item probabilities bounded to [1e-6, 1-1e-6] (Mplus bounds thresholds at +-15). Nonconverged or degenerate fits are recorded, not dropped silently.
- Paper replications: 500 per cell. Ending counted: share of replications in which BIC chose the true k (= 4).

Cells (Table 7, LCA with categorical outcomes, BIC block, p. 557):

| id | model | n | published % correct (k = 4) |
|---|---|---|---|
| N1 | 8-item simple, equal | 200 | 100 |
| N2 | 8-item simple, unequal | 500 | 27 |
| N3 | 8-item simple, unequal | 1000 | 88 |
| N4 | 10-item complex, unequal | 200 | 8 (also stated in text, p. 557) |
| N5 | 10-item complex, unequal | 500 | 76 |

Table 7 was extracted from a PDF text layer with a scrambled layout; the values were decoded as BIC rows of the categorical block (2-6 classes): 8-item unequal n=500: 1 72 27 0 0; n=1000: 0 12 88 0 0; 10-item complex n=200: 0 92 8 0 0; n=500: 0 24 76 0 0; 8-item equal n=200: 0 0 100 0 0. The n=200 complex value (8%) is confirmed in the running text. N2-N5 are informative (far from 0/100); N1 is a sanity cell.

Also recorded (not an agreement test): the share choosing each k from 2 to 6.
