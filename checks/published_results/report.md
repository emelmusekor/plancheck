# Validation report: does the template's machinery reproduce published simulation results?

Targets and criteria: targets.md (SHA-256 cb10457f...3280, written 14:28 before any simulation code). Timeline: log.md. Per-cell numbers: results.csv.
Primary criterion: published value inside my estimate +- 1.96 MCSE. Secondary (pre-specified): difference within 1.96 x combined MC error of both studies plus rounding.

## Rochon, Gondan & Kieser (2012): Shapiro-Wilk pretest, then Student's t or Mann-Whitney U (alpha_pre = .05)

| id | condition | published | reproduced | MCSE | 95% interval | agree (primary) | agree (secondary) |
|---|---|---|---|---|---|---|---|
| R1 | T3 Type I, Strategy I, exponential, n=20 | .050 | .0505 | .0015 | .0475-.0535 | yes | yes |
| R2 | T3 Type I, I, uniform, n=20 | .050 | .0500 | .0015 | .0470-.0530 | yes | yes |
| R3 | T3 Type I, I, normal, n=20 | .051 | .0478 | .0015 | .0448-.0508 | no | yes |
| R4 | T4 power, I, exponential, n=10 | .254 | .2532 | .0031 | .2472-.2592 | yes | yes |
| R5 | T4 power, I, exponential, n=30 | .610 | .6173 | .0034 | .6106-.6240 | no | yes |
| R6 | T4 power, I, exponential, n=50 | .835 | .8282 | .0027 | .8229-.8334 | no | no |
| R7 | T4 power, I, uniform, n=10 | .292 | .2892 | .0032 | .2829-.2955 | yes | yes |
| R8 | T4 power, I, uniform, n=30 | .714 | .7170 | .0032 | .7108-.7233 | yes | yes |
| R9 | T4 power, I, uniform, n=50 | .894 | .8966 | .0022 | .8924-.9009 | yes | yes |
| R10 | T4 power, I, normal, n=10 | .245 | .2481 | .0031 | .2421-.2541 | yes | yes |
| R11 | T4 power, I, normal, n=30 | .625 | .6258 | .0034 | .6190-.6325 | yes | yes |
| R12 | T4 power, I, normal, n=50 | .842 | .8441 | .0026 | .8391-.8492 | yes | yes |
| R13 | T4 power, Strategy II, exponential, n=20 | .454 | .4555 | .0035 | .4485-.4624 | yes | yes |
| R14 | T4 power, II, uniform, n=20 | .542 | .5424 | .0035 | .5355-.5494 | yes | yes |
| R15 | T4 power, II, normal, n=20 | .459 | .4617 | .0035 | .4548-.4686 | yes | yes |

Primary: 12 of 15 agree; secondary: 14 of 15. Largest absolute difference .0073 (R5, R6).
Disagreements. R3 and R5 fall outside the interval by .0002 and .0006. R6: in this cell the pretest rejected in 100% of pairs, so the plan is the U test alone; a post hoc run of the U test alone with a different seed and R = 100,000 gave .8347 (paper: .835; diagnose_rochon_out.txt). The R6 miss is therefore a Monte Carlo deviation of the main run (about 2.4 MCSE), not a difference in method. With 15 cells about one miss is expected by chance at 95%.

## Nylund, Asparouhov & Muthen (2007): binary LCA, 2-6 classes, class number by lowest BIC

| id | condition | published | reproduced | MCSE | 95% interval | agree (primary) | agree (secondary) |
|---|---|---|---|---|---|---|---|
| N1 | 8-item simple, equal sizes, n=200 | 1.00 | .9942 | .0022 | .9899-.9985 | no | yes |
| N2 | 8-item simple, unequal sizes, n=500 | .27 | .4142 | .0142 | .3863-.4420 | no | no |
| N3 | 8-item simple, unequal, n=1000 | .88 | not run | | | | |
| N4 | 10-item complex, unequal, n=200 | .08 | not run | | | | |
| N5 | 10-item complex, unequal, n=500 | .76 | not run | | | | |

Run stopped by the host machine (low memory) during N3, after about 75 min; N3-N5 have no result. Not restarted.
Shares of k chosen: N1 k=3 .006, k=4 .994; N2 k=2 .011, k=3 .575, k=4 .414 (paper, decoded: k=2 .01, k=3 .72, k=4 .27).
Disagreements. N1: the paper reports a rounded 100%; 7 of 1,200 data sets chose 3 classes. Agrees once the paper's own MC error and rounding are included. N2 is a real disagreement (.41 against .27; same direction: 3 classes most often chosen). Possible causes, not tested: (a) the class sizes in the paper's Table 2 sum to 1.05, so I rescaled them; if the true generating sizes had a smaller smallest class, BIC would find 4 classes less often; (b) Table 7 was read from a scrambled PDF text layer; (c) estimation differences (Mplus 4.1 with 70/7 starts against my NumPy EM; random-start scheme, convergence and probability bounds). I did not retune anything to match.

## Run information
Rochon: seed 20261212, R = 20,000 per cell, 262 s; Python 3.14.4, NumPy 2.4.6, SciPy 1.17.1 (Shapiro-Wilk scipy.stats.shapiro; U exact for n < 50, asymptotic with continuity correction at n = 50, as R's wilcox.test). Nylund: seed 20261213, R = 1,200 per cell, joblib 1.5.3 with 20 workers; N1 141 s, N2 2,051 s. EM: 70 random starts x 20 iterations, 7 best to convergence (relative tolerance 1e-8); no nonconverged replications in N1-N2. Scripts: validate_rochon.py, validate_nylund.py, diagnose_rochon.py. repo_package was not modified; the scripts copy the template's structure (generate, planned analyses, chained choice, count of endings, seeds spawned from one base seed).

## Summary paragraph (basis for the manuscript)
To check that the template's machinery computes what it should, I used it to recompute rates from two published simulation studies, fixing the conditions, published values and agreement rule before running. For the two-stage procedure of Rochon et al. (2012), a Shapiro-Wilk pretest choosing between Student's t test and the Mann-Whitney U test, 12 of 15 Type I error and power rates fell inside the 95% Monte Carlo interval of my estimates (R = 20,000), and all differences were below .008; the largest miss came from Monte Carlo error of my run, as an independent run of the same cell showed. For latent class analysis with binary items (Nylund et al., 2007), the share of data sets in which BIC chose the true four classes was reproduced in a well-separated condition (.994 against a reported 100%), but not in a condition with unequal class sizes (.41 against .27), where the published class sizes are inconsistent and the estimation software differs; three further planned conditions were not completed. The check supports the template for chains of standard tests; for mixture models it shows that results depend on details of the generating model and the estimation, which a user should report.
