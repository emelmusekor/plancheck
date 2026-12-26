"""Example (b): a two-stage test, written for plancheck.  SIMULATED DATA ONLY.  Re-implements second_chain_pretest.py.

Plan as written: (1) Levene's test (medians) of equal variances, alpha = .05; (2) if not significant, Student's t test,
otherwise Welch's t test.  Target ending: "groups differ" (the chosen test has p < .05).
Assumption swept: the SD ratio of the smaller group (n = 20) to the larger (n = 60).

    python pretest_ttest.py --R 2000                 # four SD ratios, a few seconds each
    python pretest_ttest.py --R 50000 --workers 4    # the published setting
"""
import argparse
from functools import partial

import numpy as np
from scipy import stats

from plancheck import Plan, sweep

N1, N2, SD2, DELTA = 20, 60, 1.0, 0.8
SCENARIOS = {"true": "difference", "false": "no_difference"}
ENDINGS = ("groups differ", "no difference")


def truths(scenario):
    t = DELTA if scenario == SCENARIOS["true"] else 0.0
    return {"diff_student": t, "diff_welch": t}


def generate(rng, n, scenario, ratio=1.0):
    """n is not used: the group sizes are fixed at N1 and N2 (pass n = N1 + N2)."""
    delta = DELTA if scenario == SCENARIOS["true"] else 0.0
    return rng.normal(delta, ratio * SD2, N1), rng.normal(0.0, SD2, N2)


def _student(a, b):
    n1, n2 = len(a), len(b)
    sp2 = ((n1 - 1) * a.var(ddof=1) + (n2 - 1) * b.var(ddof=1)) / (n1 + n2 - 2)
    se, df = np.sqrt(sp2 * (1 / n1 + 1 / n2)), n1 + n2 - 2
    return a.mean() - b.mean(), se, df


def _welch(a, b):
    v1, v2 = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    df = (v1 + v2) ** 2 / (v1 ** 2 / (len(a) - 1) + v2 ** 2 / (len(b) - 1))
    return a.mean() - b.mean(), np.sqrt(v1 + v2), df


def _ci(est, se, df):
    tc = stats.t.ppf(0.975, df)
    return (est, est - tc * se, est + tc * se, 2 * stats.t.sf(abs(est / se), df))


def levene(d):
    """Step 1.  With two groups, Levene's test with medians is Student's t test on absolute deviations from the median."""
    a, b = d
    e, se, df = _student(np.abs(a - np.median(a)), np.abs(b - np.median(b)))
    return {"levene_p": float(2 * stats.t.sf(abs(e / se), df))}


def student(d):
    return {"diff_student": _ci(*_student(*d))}


def welch(d):
    return {"diff_welch": _ci(*_welch(*d))}


def conclude(row):
    p = row["diff_welch"][3] if row["levene_p"] < 0.05 else row["diff_student"][3]
    return "groups differ" if p < 0.05 else "no difference"


def make_plan(ratio=1.0):
    return Plan(scenarios=SCENARIOS, generate=partial(generate, ratio=ratio), analyses=[levene, student, welch],
                truths=truths, conclude=conclude, endings=ENDINGS, target="groups differ", settings=dict(ratio=ratio))


def summary_rows(sw):
    """The columns of second_chain_pretest.py: per ratio and scenario, P(pretest significant), Student always,
    Welch always, plan as written."""
    out = []
    for params, res in sw.results:
        tab = {(t["scenario"], t["estimand"]): t for t in res.estimand_table()}
        for truth, s in (("false", SCENARIOS["false"]), ("true", SCENARIOS["true"])):
            lev = np.mean([r["levene_p"] < 0.05 for r in res.rows[s]])
            out.append(dict(sd_ratio=params["ratio"], conclusion_is=truth, R=res.R, pretest_significant=float(lev),
                            student_always=tab[(s, "diff_student")]["rej"], welch_always=tab[(s, "diff_welch")]["rej"],
                            plan_as_written=res.shares()[s]["groups differ"]))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=int, default=2000); ap.add_argument("--seed", type=int, default=20261206)
    ap.add_argument("--workers", type=int, default=1); ap.add_argument("--out", default=None)
    a = ap.parse_args()
    sw = sweep(make_plan, {"ratio": [1.0, 1.5, 2.0, 3.0]}, n=N1 + N2, R=a.R, seed=a.seed, workers=a.workers)
    print(f"{'SD ratio':>8s} {'conclusion':>10s} {'pretest sig.':>12s} {'Student':>8s} {'Welch':>8s} {'plan':>8s}")
    for r in summary_rows(sw):
        print(f"{r['sd_ratio']:8.1f} {r['conclusion_is']:>10s} {r['pretest_significant']:12.4f} {r['student_always']:8.4f} "
              f"{r['welch_always']:8.4f} {r['plan_as_written']:8.4f}")
    print(sw.report())
    if a.out:
        sw.to_csv(a.out)
