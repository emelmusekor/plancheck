# Simulation protocol and criteria: checking the plan behind the conclusion "the program helps only students with low prior knowledge"

Author: DoYong Kim, Incheon Seokjung Elementary School, Incheon, Republic of Korea. ORCID 0009-0001-9832-1771
Written: 26 December 2026. All data in this study will be simulated.

## 1. Status when this file was written

- No code for this example existed and no data set had been simulated for it.
- The general software existed: the Python package plancheck, version 0.2.0 (SHA-256 of the wheel: b7990cfc4195117d968b7da9312dd90ad48ce4ba7829247702d1cab47b86e0f4). Its tests and its other examples had been run. None of them concerns this plan.
- Calculations with the normal approximation had been made (power formulas for the single tests, evaluated without simulation). They are given in section 8 and are the basis of the expectations stated there. The cell sizes, the size of the "smaller effect", and the 95% interval of plan B were fixed with these calculations in view. (With a 90% interval, that is, two one-sided tests at .05, the rate of the false conclusion at an effect equal to the bound would be .05 by construction, and the criterion in section 6 could never be met.)
- Known earlier work, read as abstracts only at this point: simulations of subgroup-specific and interaction tests in randomized trials (Brookes et al., 2001, https://doi.org/10.3310/hta5330), sample sizes for interactions of different shapes (Sommet et al., 2023, https://doi.org/10.1177/25152459231178728), and equivalence tests (Lakens, 2017, https://doi.org/10.1177/1948550617697177). The components of this example are known. The example illustrates how the rate of a whole conclusion is counted; it proposes no new test.
- This file was drafted and deposited by an AI assistant (Claude, Anthropic) at the author's direction.

## 2. Aim

To count how often each of two analysis plans, followed as written, ends in its hoped-for conclusion when that conclusion is true, and in each way in which it can be false.

## 3. Data-generating model

A two-arm experiment (control, program) with students in two prior-knowledge groups (low, high), n students in each of the four cells. The outcome is normal with SD 1 in every cell. The control mean is 0 in both groups. The program effect is dL in the low group and dH in the high group, in SD units. All values are set by the author and do not come from data.

Cell sizes: n = 64, 128, 256, 512, 1024 (total N = 256, 512, 1024, 2048, 4096).

## 4. The two plans

Both plans fit one linear model with four cell means and a pooled error variance (4n - 4 degrees of freedom). All tests are two-sided at alpha = .05 unless stated.

**Plan A (non-significance rule)**
1. Test the interaction dL - dH. If p >= .05, the plan ends in "no difference between the groups shown".
2. Otherwise test the program effect in each group.
   - Interaction positive, effect in the low group significant and positive, effect in the high group not significant: "helps only the low group" (target).
   - Interaction positive, both effects significant and positive: "helps both groups, the low group more".
   - Anything else: "another pattern".

**Plan B (equivalence rule)**
1. As in plan A.
2. Otherwise, with the interaction positive and the effect in the low group significant and positive:
   - the 95% confidence interval of the effect in the high group lies inside (-0.20, 0.20), that is, two one-sided tests at .025 reject an effect of 0.20 SD or larger in either direction: "helps only the low group" (target);
   - otherwise, the effect in the high group is significant and positive: "helps both groups, the low group more";
   - otherwise: "helps the low group, high group unresolved".
   - Interaction negative, or effect in the low group not significant and positive: "another pattern".

Plan B was chosen as the revised plan now, before any result of plan A.

## 5. The claim and its scenarios

The claim has three parts. P1: the program has an effect in the low group. P2: it has no effect in the high group (plan A), or an effect smaller than 0.20 SD in either direction (plan B). P3: the effect is larger in the low group.

| Scenario | dL | dH | P1 | P2 | P3 | Claim |
|---|---|---|---|---|---|---|
| only the low group | 0.5 | 0 | true | true | true | true |
| no effect | 0 | 0 | false | true | false | false |
| same effect | 0.5 | 0.5 | true | false | false | false |
| smaller effect in the high group | 0.5 | 0.2 | true | false | true | false |
| only the high group | 0 | 0.5 | false | false | false | false |

A rate is called a Type I error rate only in the last scenario, where every part is false. In the others it is the rate of a false claim.

A second set varies dH over 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50 with dL = 0.5. It is descriptive and has no criterion. For plan B the claim is true for dH below 0.20.

## 6. Performance measures and criteria

The main measure is the share of data sets that end in the target, with its Monte Carlo standard error (MCSE). The denominator is all data sets. The share of every other ending is also reported.

For each plan and each n:
- target rate at least .80 in the scenario in which the claim is true;
- target rate at most .05 in each of the four scenarios in which it is false;
- a rate within two MCSEs of its threshold is "undetermined". The MCSE used for this verdict is computed with p(1 - p) not smaller than its value at the threshold.

A plan is acceptable at a given n only if all five verdicts are "met". The thresholds .80 and .05 are conventions chosen by the author.

The usual single checks are reported next to these rates: power of the interaction test, power of the test in the low group, and rejection rate of the test in the high group.

## 7. Runs

- R = 5,000 data sets per scenario and n (MCSE at most .0071, and .0031 at a rate of .05). Seed 20261226 for the five scenarios and 20261227 for the second set. Both plans are applied to the same data sets.
- Software: plancheck 0.2.0 with Python, NumPy, and SciPy; exact versions will be recorded with the output.
- Check of the code: the same target rates will be computed by numerical integration over the two effect estimates and the pooled variance, without simulation. There are 50 such rates (2 plans, 5 cell sizes, 5 scenarios). Each simulated count is compared with the computed rate by a two-sided exact binomial test. The code is taken as correct if at most 6 of the 50 p values are below .05 and none is below .0005.
- The full run is made once. If an error in the code is found, it is corrected, the run is repeated with the same seeds, and both the error and the first output are reported.

## 8. Expectations, from the normal approximation

- The power of the interaction test at dL = 0.5 and dH = 0 is about .52, .81, and .98 at n = 64, 128, and 256, and above .99 at n = 512 and 1024.
- Plan A: I expect the target rate in the scenario "smaller effect in the high group" to be above .05 at n = 64 to 512 (about .11 at n = 512) and below .05 at n = 1024, and the other three false scenarios to meet the criterion at every n. Plan A would then be acceptable only at n = 1024, although a check that used only the scenario "no effect" would accept it from n = 256.
- Plan B: the interval cannot fit inside the bounds at n = 64 and 128, apart from rare samples. I expect a target rate of about .24 at n = 256, just below .80 at n = 512, and .99 at n = 1024, with all four false rates at or below about .025. Plan B would then be acceptable only at n = 1024.
- Second set: at n = 1024 and dH = 0.10, I expect plan A to end in "helps only the low group" in more than a third of data sets, although its claim of no effect in the high group is false there.

These expectations can be wrong. The results will be reported whether or not they agree with them.

## 9. Reporting

All rates of both plans, all n, and all scenarios will be reported, in the article or its supplement, with the code and the output files. Any analysis added after the results are seen will be labeled as added.
