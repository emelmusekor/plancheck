# plancheck

Check a chained analysis plan by Monte Carlo simulation, before you collect data.

Many analysis plans are chains: a first step (a pretest, a model-selection rule, a class or factor count) decides what the
next step does, and the study reports the conclusion the chain ends in. Each step can look fine when it is checked alone
and the chain can still reach the hoped-for conclusion too rarely when it is true, or too often when it is false.
`plancheck` runs the plan you write, as written, on data you simulate in a scenario where the conclusion you hope
to report is true and in one or more where it is false, and counts how often the plan ends in each of its possible conclusions.
It also reports the usual per-estimand checks (bias, coverage, power or Type I error, each with its Monte Carlo
standard error).

`plancheck` is a simulation aid. It is not a new statistical method. General tools can run the same simulations: in R,
DeclareDesign (Blair et al., 2019) evaluates any summary of a declared design, and SimDesign organizes simulation loops.
plancheck is for Python and is limited to one question, how often a plan ends in each of its conclusions.

The program printed in the accompanying tutorial is `examples/tutorial_listing.py`. The package grew out of the template
script of an earlier version of that work (`plan_check_template.py`, in the archive https://doi.org/10.5281/zenodo.25112668)
and uses the same judging rules.

## Install

```
pip install https://github.com/emelmusekor/plancheck/releases/download/v0.3.0/plancheck-0.3.0-py3-none-any.whl
pip install "plancheck[mixture] @ https://github.com/emelmusekor/plancheck/releases/download/v0.3.0/plancheck-0.3.0-py3-none-any.whl"   # adds scikit-learn, used by `examples/toy_mixture.py`
```

Python 3.10 or later; numpy and scipy. Not on PyPI.

## Quick start (runs in a few seconds)

`examples/quickstart.py`: with skewed scores, a normality pretest decides between Student's t and Mann-Whitney's U.

```python
import numpy as np
from scipy import stats
from plancheck import Plan, Criteria, run

SCEN = {"true": "shifted", "false": "no_shift"}

def truths(s):                                     # 1 the estimand and its true value in each scenario
    return {"mean_diff": 0.5 if s == "shifted" else 0.0}

def generate(rng, n, s):                           # 2 the data: skewed scores, two groups of n
    shift = truths(s)["mean_diff"]
    return rng.exponential(1, n) + shift, rng.exponential(1, n)

def analyses(d):                                   # 3 everything the plan computes
    a, b = d
    t = stats.ttest_ind(a, b); ci = t.confidence_interval()
    return {"mean_diff": (a.mean() - b.mean(), ci.low, ci.high, t.pvalue),
            "normal_p": min(stats.shapiro(a).pvalue, stats.shapiro(b).pvalue),
            "mw_p": stats.mannwhitneyu(a, b).pvalue}

def conclude(r):                                   # 5 how the plan ends in one data set
    p = r["mw_p"] if r["normal_p"] < .05 else r["mean_diff"][3]
    return "groups differ" if p < .05 else "no difference"

plan = Plan(scenarios=SCEN, generate=generate, analyses=[analyses], truths=truths,
            conclude=conclude, endings=["groups differ", "no difference"], target="groups differ")

if __name__ == "__main__":
    res = run(plan, n=40, R=500, seed=1, criteria=Criteria(plan_true=.80, plan_false=.05))   # 4 the criteria
    print(res.report())
    print(res.verdicts())
```

## The five things you write

| | What | In plancheck |
|---|---|---|
| 1 | The estimands and their true values in each scenario | `truths(scenario) -> {name: value}` |
| 2 | The generating model (every number in it is an assumption; record its source) | `generate(rng, n, scenario) -> data` |
| 3 | The planned analyses, exactly as you will run them on real data | `analyses=[f(data) -> {...}]`; an entry named like an estimand is `(estimate, lower, upper, p)` with the limits of a **95%** interval; any other entry (a BIC table, a pretest p value) is kept for step 5. An analysis that needs its own random seed takes a `seed` argument. |
| 4 | The criteria, written down and dated before the full run | `Criteria(...)` |
| 5 | Every way the plan can end, the ending you hope to report, and the rule that picks the ending in one data set | `endings=[...]`, `target="..."`, `conclude(row) -> ending` |

The scenarios are named once: `scenarios={"true": name, "false": name}`, where "true" is the scenario in which the
target conclusion is right. If the conclusion can be false in several ways, give a list: `"false": [name1, name2, ...]`.
Each false scenario is counted and judged on its own, and adding one at the end of the list does not change the data of the
others. Look a scenario up in a dictionary, as the examples do: a function with `if s == "a": ... else: ...` accepts a misspelled
name without a message and simulates the wrong scenario.

An analysis that raises an exception is recorded, not skipped: its estimands become NaN, and `row["failed"]` holds its name and
the error. Begin `conclude` with `if row["failed"]: return "failed fit"` if an analysis can fail. Without this line the data set
gets an ordinary ending, because a comparison such as `p < .05` is simply False for NaN; the report warns if this ending is the
target. NaN in an entry that is not an estimand is not noticed. To see the full traceback of an error, call your functions on
one data set: `analysis(generate(np.random.default_rng(1), n, scenario))`.

A plan whose analysis does not run never reaches the target, and a target rate of 0 would look like a met criterion. If an
analysis fails, or an estimand is not finite, in more than `max_failed` (.05) of the data sets of a scenario, its verdict is
therefore **withheld**, and the report prints a warning. A result that is wrong but finite cannot be noticed by the package:
compare your analysis function with established software on one data set, including unequal groups and missing values if the
study may have them.

## Reading the output

`res.report()` prints two blocks.

*Per estimand and scenario*: truth, mean estimate, bias (MCSE), coverage (MCSE), rejection rate (MCSE), the number of
usable replications, and three flags: `bias` (relative bias below .10, or |bias|/SD below .10 for a truth near 0),
`cover` (coverage in [.91, .98]) and `power` (rejection at least .80) or `type I` (within 2 MCSE of .05 when the truth is
near 0). These check each step alone.

*How the plan ends*: the share of data sets ending in each conclusion, per scenario, with MCSE sqrt(p(1-p)/R), the
denominator being all R data sets (failed fits included). Then the plan-level criteria: the target must be reached in at
least `plan_true` (.80) of data sets where it is true and in at most `plan_false` (.05) where it is false. Each side gets
one of these verdicts:

- **met**: the rate is on the right side of the threshold by more than 2 MCSE;
- **undetermined**: the rate is within 2 MCSE of the threshold (increase R, or report it as undetermined);
- **not met**: the rate is on the wrong side by more than 2 MCSE;
- **withheld**: an analysis failed in too many data sets of this scenario (see above).

For the verdict the MCSE uses max(p(1-p), thr(1-thr)) so that a rate of 0 or 1 does not get a zero MCSE; the MCSE printed next
to a rate, and `mcse_true` and `mcse_false` in `verdicts()`, are sqrt(p(1-p)/R).
The plan tells a true from a false scenario only as far as their target rates differ. With several false scenarios the plan
is acceptable only if every one of them is **met**; `p_false` is the highest of their rates.

`res.estimand_table()`, `res.plan_table()`, `res.verdicts()` return the same numbers as Python objects;
`res.tabulate(fn)` gives the distribution of any quantity per scenario (for example the class number a selection rule
picks: the check of that step alone); `res.to_csv(path)` writes one row per data set, and the run record (seed,
settings, criteria, package versions, time) to `<path>_runinfo.json`.

To see how the answer depends on one assumption, `sweep(make_plan, {"w": [0, .1, .2]}, n=..., R=..., seed=...)` runs
`make_plan(w=...)` for every value with the same random streams. Its report has one line per value: the rate where the
conclusion is true and the highest rate among the false scenarios, with the name of that scenario if there are several.

## Reproducibility

One `numpy.random.SeedSequence(seed)` is spawned once per scenario and then R times; replication i of a scenario always
uses the same stream, whatever `workers` is, and the rows are returned in order. The same seed gives the same output, and
`workers > 1` gives the same output as `workers = 1`. For `workers > 1` the functions of the plan must be picklable:
define them at module level (use `functools.partial` rather than a lambda or closure to fix a parameter) and guard the
script with `if __name__ == "__main__":`. Every row is kept in memory, about 1 KB per data set for a small plan; with a large
R, run the grid points of a sweep one at a time.

## A note on compound conclusions

The target is one ending, and an ending is usually a compound conclusion: "two classes **and** a significant slope".
Its rate is not the product of the step-alone rates, because the steps use the same data set and the second step's
estimand may not exist unless the first step went one particular way (a slope on classes that are not there). That is
why plancheck counts endings data set by data set instead of combining per-step results. Two consequences:
(1) list every ending, including the ones the plan does not describe ("three or more classes", "failed fit"); a plan
that is silent there has a gap that the table shows; (2) the false scenario must be one in which the compound claim is
false for the reason a reader would worry about (for example, no classes at all), not merely one in which some
parameter is zero. A compound claim is usually false in more than one way; list each way as a false scenario of its own.

## Examples

| File | Plan | Notes |
|---|---|---|
| `examples/tutorial_listing.py` | interaction test, then the effect in each group; five false scenarios | the program printed in the tutorial; less than a minute |
| `examples/tutorial_plan_b.py` | the same with an equivalence rule for "no effect in the high group" | plan B of the tutorial |
| `examples/tutorial_sweep.py` | plan A for several effects in the high group | how to use `sweep()` |
| `examples/tutorial_classrooms.py` | plan A with students in classrooms, analyzed with and without them | why flags for coverage and Type I error have to be resolved first; output in `results/classrooms/` |
| `examples/quickstart.py` | normality pretest, then t or Mann-Whitney | seconds |
| `examples/pretest_ttest.py` | Levene's test, then Student's or Welch's t; swept over the SD ratio | same decisions as `second_chain_pretest.py` of the archive on the same data; `results/two_stage/` was made with a faster vectorized script |
| `examples/scale_plan.py` | parallel analysis, then regression on two subscale means; swept over a wording-factor loading | reproduces `scale_plan_sensitivity.py` of the archive |
| `examples/subgroup_claim.py` | interaction test, then the effect in each group; the claim "helps only the low group" with four false scenarios | protocol in `criteria/`, output in `results/subgroup_claim/`; rates also computed without simulation |
| `examples/subgroup_added.py` | the same plans with a harmful effect in the high group | added after the results of the protocol were known; output in `results/subgroup_added/` |
| `examples/rochon_check.py` | Shapiro-Wilk pretest, then t or Mann-Whitney | 15 published rates (Rochon et al., 2012) recomputed; output in `results/rochon_check/` |
| `examples/mixture_regression.py` | Gaussian mixture with BIC, then logistic regression of the classes; three false scenarios, two rules | protocol in `criteria/`, output in `results/mixture_regression/`; run on GitHub with `.github/workflows/simulate_mixture.yml` |
| `examples/mixture_direct_effects.py` | the same with a model that includes the direct effects of the covariate, then a likelihood-ratio test (rule 3) | protocol in `criteria/`, output (`revision_*`) in `results/mixture_regression/`; run on GitHub with `.github/workflows/simulate_mixture_revision.yml` |
| `examples/mediation_claim.py` | two regressions; the claim "the effect is fully mediated" with six false scenarios | output in `results/mediation_claim/`; shows a scenario that a larger sample does not repair |
| `examples/toy_mixture.py` | Gaussian mixture with BIC, then logistic regression of the class split | needs scikit-learn; reproduces `plan_check_template.py` of the archive |

All examples use simulated data only.

## Tests

From a copy of this repository:

```
pip install ".[test,mixture]"
pytest tests
```

The tests run on Linux, macOS, and Windows with every change (`.github/workflows/tests.yml`).

See `docs/api.md` for the API reference. MIT license. Author: DoYong Kim (ORCID 0009-0001-9832-1771). The code was written with
an AI assistant (Claude, Anthropic).

`checks/` holds an earlier check against published results, made with the code from which the package was developed
(`checks/published_results`), a second implementation of two examples in R (`checks/r_version`), the first plan of the
tutorial written with the R package DeclareDesign (`checks/declaredesign`), and an independent program for the example on full
mediation (`checks/mediation`).

`criteria/` holds protocols deposited before the simulation they describe was written or run.
