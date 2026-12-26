# R port of the plan-check core (independent re-implementation)

Written in base R + stats (no extra packages) from the rules described in the manuscript and the template comments; not a line-by-line translation of the Python scripts. Random streams differ from Python (R Mersenne-Twister, Inversion normals), so agreement is expected only within Monte Carlo error.

Files
- `plancheck_core.R` - rate + MCSE, single-estimand judgement (bias, coverage, rejection), three-way verdict (variance floored at thr(1-thr), "undetermined" within 2 MCSE), seeded replication runner, counting of plan endings, plan-level judgement, comparison of two independent rates.
- `two_stage.R` - Levene (medians) -> Student or Welch t; n = 20/60, SD ratio 1, 1.5, 2, 3; mean difference 0 or 0.8; alpha .05; R = 50,000 per row.
- `scale_plan.R` - eight items, parallel analysis (1,000 random sets, 95th percentile), OLS on two subscale means; w = 0 to 0.5; N = 300; R = 1,000 per cell; same random numbers for every w.
- `compare.R` - compares with the published CSVs (`py_*.csv`, copied from `repo_package/outputs_recovery_v7/`) and writes `comparison_tables.md`, `comparison_two_stage.csv`, `comparison_scale_all.csv`.

How to run (from this folder; about 1.5 + 1 minutes)

    "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" two_stage.R        # optional args: R seed
    "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" scale_plan.R       # optional args: R seed
    "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" compare.R

If R has trouble with non-ASCII characters in a path, copy the folder to a path without them.
