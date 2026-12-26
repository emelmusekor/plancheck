# R re-implementation vs published Python results

**Summary.** An independent R implementation of the two-stage test plan and of the questionnaire plan reproduced the published rates within Monte Carlo error. In the two-stage test 31 of 32 rates lay within 2 SE of the Python value; the one outside (Student's t always, SD ratio 1.5, conclusion true: R .7247, Python .7176, 2.5 SE) is about what chance gives among 32 comparisons, and three extra R runs with other seeds (diagnostic only, not used in the tables) gave .7219, .7198 and .7233. The plan-level rates the manuscript quotes (.075/.614 at ratio 1.5, .058/.388 and .049/.201 at ratios 2 and 3) were matched (R: .075/.619, .056/.388, .051/.202). In the questionnaire plan all 120 compared rates agreed within 2 SE (largest 1.87 SE), the target rate was .953 to .984 with two traits and .000 with one trait, and all 12 verdicts were the same ("met"). Nothing was tuned after seeing the results.

## Run info
- R 4.6.2 (2026-10-29 ucrt), base R + stats only (no CRAN packages installed; user library [scratch folder] left empty). RNG: Mersenne-Twister, Inversion.
- Two-stage: R = 50,000 per row, seed 20261206, row k uses set.seed(seed + k); 87 s.
- Questionnaire plan: R = 1,000 per cell, seed 20261210 (replication i: set.seed(seed + i) for two_traits, seed + 100000 + i for one_trait, the same for every w); parallel-analysis thresholds from 1,000 random sets with seed 21261209: 1.3279 1.2124 1.1314 1.0631 1.0061 0.9494 0.8922 0.8315 (Python: 1.3335 1.2130 1.1315 1.0668 1.0064 0.9491 0.8912 0.8288); 58 s.
- Python reference: repo_package/outputs_recovery_v7/second_chain_pretest.csv and scale_plan_sensitivity.csv (Python 3.14.4, numpy 2.4.6, scipy 1.17.1).
- SE of a difference: sqrt(pbar(1-pbar)(1/R_R + 1/R_Py)) with the pooled rate pbar; when both rates are 0 (or both 1) the SE is 0 and the difference is 0.
- Check of the test code: Student, Welch and Levene p values equal t.test(var.equal = TRUE), t.test() and anova(lm(|dev from median| ~ group)) to 6 decimals on test rows.

## Two-stage test (Table 2), R = 50,000 per row in both

| sd_ratio | conclusion | rate | R_value | Py_value | diff | se_diff | within_2se |
|---|---|---|---|---|---|---|---|
| 1.0 | false | pretest_significant | 0.0447 | 0.0452 | -0.0005 | 0.0013 | TRUE |
| 1.0 | false | student_always | 0.0499 | 0.0484 | 0.0015 | 0.0014 | TRUE |
| 1.0 | false | welch_always | 0.0492 | 0.0488 | 0.0004 | 0.0014 | TRUE |
| 1.0 | false | plan_as_written | 0.0502 | 0.0492 | 0.0010 | 0.0014 | TRUE |
| 1.0 | true | pretest_significant | 0.0448 | 0.0432 | 0.0016 | 0.0013 | TRUE |
| 1.0 | true | student_always | 0.8645 | 0.8661 | -0.0016 | 0.0022 | TRUE |
| 1.0 | true | welch_always | 0.8522 | 0.8547 | -0.0025 | 0.0022 | TRUE |
| 1.0 | true | plan_as_written | 0.8635 | 0.8656 | -0.0021 | 0.0022 | TRUE |
| 1.5 | false | pretest_significant | 0.5006 | 0.5001 | 0.0005 | 0.0032 | TRUE |
| 1.5 | false | student_always | 0.1089 | 0.1098 | -0.0009 | 0.0020 | TRUE |
| 1.5 | false | welch_always | 0.0520 | 0.0506 | 0.0014 | 0.0014 | TRUE |
| 1.5 | false | plan_as_written | 0.0752 | 0.0747 | 0.0005 | 0.0017 | TRUE |
| 1.5 | true | pretest_significant | 0.5016 | 0.4985 | 0.0031 | 0.0032 | TRUE |
| 1.5 | true | student_always | 0.7247 | 0.7176 | 0.0071 | 0.0028 | FALSE |
| 1.5 | true | welch_always | 0.5715 | 0.5662 | 0.0053 | 0.0031 | TRUE |
| 1.5 | true | plan_as_written | 0.6186 | 0.6137 | 0.0049 | 0.0031 | TRUE |
| 2.0 | false | pretest_significant | 0.9100 | 0.9068 | 0.0032 | 0.0018 | TRUE |
| 2.0 | false | student_always | 0.1512 | 0.1523 | -0.0011 | 0.0023 | TRUE |
| 2.0 | false | welch_always | 0.0490 | 0.0511 | -0.0021 | 0.0014 | TRUE |
| 2.0 | false | plan_as_written | 0.0563 | 0.0581 | -0.0018 | 0.0015 | TRUE |
| 2.0 | true | pretest_significant | 0.9093 | 0.9077 | 0.0016 | 0.0018 | TRUE |
| 2.0 | true | student_always | 0.6084 | 0.6101 | -0.0017 | 0.0031 | TRUE |
| 2.0 | true | welch_always | 0.3764 | 0.3766 | -0.0002 | 0.0031 | TRUE |
| 2.0 | true | plan_as_written | 0.3875 | 0.3879 | -0.0004 | 0.0031 | TRUE |
| 3.0 | false | pretest_significant | 0.9987 | 0.9985 | 0.0002 | 0.0002 | TRUE |
| 3.0 | false | student_always | 0.2054 | 0.2040 | 0.0014 | 0.0026 | TRUE |
| 3.0 | false | welch_always | 0.0508 | 0.0491 | 0.0017 | 0.0014 | TRUE |
| 3.0 | false | plan_as_written | 0.0509 | 0.0494 | 0.0015 | 0.0014 | TRUE |
| 3.0 | true | pretest_significant | 0.9987 | 0.9986 | 0.0001 | 0.0002 | TRUE |
| 3.0 | true | student_always | 0.4652 | 0.4646 | 0.0006 | 0.0032 | TRUE |
| 3.0 | true | welch_always | 0.2015 | 0.2006 | 0.0009 | 0.0025 | TRUE |
| 3.0 | true | plan_as_written | 0.2017 | 0.2008 | 0.0009 | 0.0025 | TRUE |

Within 2 SE: 31 of 32. Largest |diff|/SE: 2.50.

## Questionnaire plan (Table S48), R = 1,000 per cell in both

Key columns (all compared columns are in comparison_scale_all.csv):

| w | scenario | rate | R_value | Py_value | diff | se_diff | within_2se |
|---|---|---|---|---|---|---|---|
| 0.0 | two_traits | share:one dimension | 0.0030 | 0.0030 | 0.0000 | 0.0024 | TRUE |
| 0.0 | two_traits | share:two dimensions, B significant | 0.9840 | 0.9780 | 0.0060 | 0.0061 | TRUE |
| 0.0 | two_traits | pa_2 | 0.9970 | 0.9970 | 0.0000 | 0.0024 | TRUE |
| 0.0 | two_traits | step2_alone_reject | 0.9870 | 0.9810 | 0.0060 | 0.0056 | TRUE |
| 0.0 | one_trait | share:one dimension | 1.0000 | 1.0000 | 0.0000 | 0.0000 | TRUE |
| 0.0 | one_trait | share:two dimensions, B significant | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.0 | one_trait | pa_2 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.0 | one_trait | step2_alone_reject | 0.3840 | 0.3560 | 0.0280 | 0.0216 | TRUE |
| 0.1 | two_traits | share:one dimension | 0.0030 | 0.0020 | 0.0010 | 0.0022 | TRUE |
| 0.1 | two_traits | share:two dimensions, B significant | 0.9830 | 0.9790 | 0.0040 | 0.0061 | TRUE |
| 0.1 | two_traits | pa_2 | 0.9970 | 0.9980 | -0.0010 | 0.0022 | TRUE |
| 0.1 | two_traits | step2_alone_reject | 0.9860 | 0.9810 | 0.0050 | 0.0057 | TRUE |
| 0.1 | one_trait | share:one dimension | 1.0000 | 1.0000 | 0.0000 | 0.0000 | TRUE |
| 0.1 | one_trait | share:two dimensions, B significant | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.1 | one_trait | pa_2 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.1 | one_trait | step2_alone_reject | 0.3680 | 0.3410 | 0.0270 | 0.0214 | TRUE |
| 0.2 | two_traits | share:one dimension | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.2 | two_traits | share:two dimensions, B significant | 0.9840 | 0.9750 | 0.0090 | 0.0063 | TRUE |
| 0.2 | two_traits | pa_2 | 1.0000 | 1.0000 | 0.0000 | 0.0000 | TRUE |
| 0.2 | two_traits | step2_alone_reject | 0.9840 | 0.9750 | 0.0090 | 0.0063 | TRUE |
| 0.2 | one_trait | share:one dimension | 1.0000 | 1.0000 | 0.0000 | 0.0000 | TRUE |
| 0.2 | one_trait | share:two dimensions, B significant | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.2 | one_trait | pa_2 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.2 | one_trait | step2_alone_reject | 0.3340 | 0.3200 | 0.0140 | 0.0210 | TRUE |
| 0.3 | two_traits | share:one dimension | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.3 | two_traits | share:two dimensions, B significant | 0.9780 | 0.9690 | 0.0090 | 0.0072 | TRUE |
| 0.3 | two_traits | pa_2 | 1.0000 | 1.0000 | 0.0000 | 0.0000 | TRUE |
| 0.3 | two_traits | step2_alone_reject | 0.9780 | 0.9690 | 0.0090 | 0.0072 | TRUE |
| 0.3 | one_trait | share:one dimension | 1.0000 | 1.0000 | 0.0000 | 0.0000 | TRUE |
| 0.3 | one_trait | share:two dimensions, B significant | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.3 | one_trait | pa_2 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.3 | one_trait | step2_alone_reject | 0.3120 | 0.3040 | 0.0080 | 0.0206 | TRUE |
| 0.4 | two_traits | share:one dimension | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.4 | two_traits | share:two dimensions, B significant | 0.9700 | 0.9540 | 0.0160 | 0.0086 | TRUE |
| 0.4 | two_traits | pa_2 | 1.0000 | 1.0000 | 0.0000 | 0.0000 | TRUE |
| 0.4 | two_traits | step2_alone_reject | 0.9700 | 0.9540 | 0.0160 | 0.0086 | TRUE |
| 0.4 | one_trait | share:one dimension | 1.0000 | 1.0000 | 0.0000 | 0.0000 | TRUE |
| 0.4 | one_trait | share:two dimensions, B significant | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.4 | one_trait | pa_2 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.4 | one_trait | step2_alone_reject | 0.2700 | 0.2660 | 0.0040 | 0.0198 | TRUE |
| 0.5 | two_traits | share:one dimension | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.5 | two_traits | share:two dimensions, B significant | 0.9530 | 0.9380 | 0.0150 | 0.0102 | TRUE |
| 0.5 | two_traits | pa_2 | 1.0000 | 1.0000 | 0.0000 | 0.0000 | TRUE |
| 0.5 | two_traits | step2_alone_reject | 0.9530 | 0.9380 | 0.0150 | 0.0102 | TRUE |
| 0.5 | one_trait | share:one dimension | 1.0000 | 1.0000 | 0.0000 | 0.0000 | TRUE |
| 0.5 | one_trait | share:two dimensions, B significant | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.5 | one_trait | pa_2 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | TRUE |
| 0.5 | one_trait | step2_alone_reject | 0.2280 | 0.2290 | -0.0010 | 0.0188 | TRUE |

All columns: within 2 SE in 120 of 120 comparisons (90 comparisons have both values 0 or both 1 and SE 0). Largest |diff|/SE: 1.87.

## Plan-level verdicts (questionnaire plan)

| w | scenario | plan_rate_target_R | verdict_R | plan_rate_target_Py | verdict_Py | same |
|---|---|---|---|---|---|---|
| 0.0000 | one_trait | 0.0000 | met | 0.0000 | met | TRUE |
| 0.0000 | two_traits | 0.9840 | met | 0.9780 | met | TRUE |
| 0.1000 | one_trait | 0.0000 | met | 0.0000 | met | TRUE |
| 0.1000 | two_traits | 0.9830 | met | 0.9790 | met | TRUE |
| 0.2000 | one_trait | 0.0000 | met | 0.0000 | met | TRUE |
| 0.2000 | two_traits | 0.9840 | met | 0.9750 | met | TRUE |
| 0.3000 | one_trait | 0.0000 | met | 0.0000 | met | TRUE |
| 0.3000 | two_traits | 0.9780 | met | 0.9690 | met | TRUE |
| 0.4000 | one_trait | 0.0000 | met | 0.0000 | met | TRUE |
| 0.4000 | two_traits | 0.9700 | met | 0.9540 | met | TRUE |
| 0.5000 | one_trait | 0.0000 | met | 0.0000 | met | TRUE |
| 0.5000 | two_traits | 0.9530 | met | 0.9380 | met | TRUE |

Same verdict in 12 of 12 cells.
