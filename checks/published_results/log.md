# Validation log

- 2026-12-12 14:26 Read template (plan_check_template.py, second_chain_pretest.py), tutorial v4_13 two-stage section, Rochon 2012 (Methods, Results incl. Tables 3-4), Nylund 2007 (design, Tables 1-2, analysis models, starts, Table 7).
- 14:27 pip list: numpy 2.4.6, scipy 1.17.1, scikit-learn 1.9.0, joblib 1.5.3; no LCA package (stepmix/poLCA not installed) -> NumPy EM to be written. 22 logical cores.
- 14:28 targets.md written before any simulation code. SHA-256 cb10457fc51d24c1450866a2e1702bb32150bb91702bb85fa1ad7e9d91123280
- 14:29 validate_rochon.py written; smoke test R=500 (output to [scratch folder], not used). Full run started: R=20000, seed 20261212.
- 14:30 Nylund smoke test failed: the unequal class sizes in Table 2 (.05, .10, .15, .75) sum to 1.05, not 1 (paper inconsistency, not noticed when writing targets.md). Decision before any real run: rescale proportionally (.048, .095, .143, .714). Recorded as a possible source of disagreement for N2-N5; not tuned afterwards.
- 14:31 validate_nylund.py smoke test R=20 ([scratch folder], not used; 46 s). Full run started: R=1200 per cell, seed 20261213, 20 parallel jobs.
- 14:34 Rochon full run finished (rochon_results.csv). Post hoc diagnosis script diagnose_rochon.py written after seeing results (labeled post hoc); running.
- 14:44 Rochon: primary criterion met in 12/15 cells (misses R3, R5, R6); secondary met in 14/15 (miss R6). Post hoc diagnosis (diagnose_rochon_out.txt): at n=50 exponential the plan chose U in 100% of pairs, so R6 equals U-only power; an independent R=100,000 run of U alone gave .8347 (paper .835), so the R6 miss (.8282) is a Monte Carlo deviation of the main run (about 2.4 MCSE), not a coding or method difference. With 15 cells and 95% intervals about 0.75 misses are expected by chance; R3 and R5 miss by .0002-.0006 beyond the interval edge.
- 15:17 Nylund full run stopped by the session host (system low on memory) during cell N3, after about 75 min. Only N1 and N2 finished (stdout kept as nylund_partial_stdout.txt; the script writes its CSV at the end, so none). Not restarted without the user's go-ahead. N3-N5 not reproduced. results.csv = Rochon 15 cells + Nylund N1, N2.
- 15:17 report.md and results.csv written.
