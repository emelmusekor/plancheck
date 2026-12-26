"""Quick start: a normality pretest decides between Student's t and Mann-Whitney's U.  SIMULATED DATA ONLY."""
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
