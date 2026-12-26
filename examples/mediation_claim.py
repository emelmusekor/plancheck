"""The conclusion "the effect of X on Y is fully mediated by M".  SIMULATED DATA ONLY.  Added after the protocols were published.

Plan: regress M on X (path a), and Y on X and M (direct effect c and path b).  If a and b are significant, the plan ends in "full
mediation" when c is not significant and in "partial mediation" when it is.

    python mediation_claim.py                          # N = 200 and 1,600, R = 5,000; one to two minutes
"""
import argparse
import os

import numpy as np
from scipy import stats

from plancheck import Criteria, Plan, run

# paths a, b, c, and the effect of an unmeasured cause on both M and Y; X and all residuals have an SD of 1
PATHS = {"full mediation": (.4, .4, 0, 0),                              # the claim is true
         "no effects": (0, 0, 0, 0),                                    # the claim is false ...
         "M does not affect Y": (.4, 0, 0, 0), "X does not affect M": (0, .4, 0, 0),
         "direct effect of 0.1": (.4, .4, .1, 0), "direct effect of -0.1": (.4, .4, -.1, 0),
         "common cause of M and Y": (.4, 0, 0, .6)}                     # ... in six ways


def truths(scenario):
    a, b, c, _ = PATHS[scenario]
    return {"a": a, "b": b, "c": c}


def generate(rng, n, scenario):
    a, b, c, cause = PATHS[scenario]
    x, u = rng.normal(size=(2, n))
    m = a * x + cause * u + rng.normal(size=n)
    return x, m, c * x + b * m + cause * u + rng.normal(size=n)


def ols(y, *predictors):
    """(estimate, lower, upper, p) of every coefficient after the intercept."""
    X = np.column_stack([np.ones(len(y)), *predictors])
    XtX = np.linalg.inv(X.T @ X)
    est, df = XtX @ X.T @ y, len(y) - X.shape[1]
    se = np.sqrt(np.diag(XtX) * ((y - X @ est) ** 2).sum() / df)
    half, p = stats.t.ppf(.975, df) * se, 2 * stats.t.sf(np.abs(est / se), df)
    return list(zip(est, est - half, est + half, p))[1:]


def paths(d):
    x, m, y = d
    (a,), (c, b) = ols(m, x), ols(y, x, m)
    return {"a": a, "b": b, "c": c}


def conclude(row):
    if row["a"][3] < .05 and row["b"][3] < .05:
        return "full mediation" if row["c"][3] >= .05 else "partial mediation"
    return "mediation not shown"


plan = Plan(scenarios={"true": "full mediation", "false": [s for s in PATHS if s != "full mediation"]}, truths=truths, generate=generate,
            analyses=[paths], conclude=conclude, endings=["full mediation", "partial mediation", "mediation not shown"], target="full mediation")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, nargs="+", default=[200, 1600])
    ap.add_argument("--R", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=20270108)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--out")
    o = ap.parse_args()
    for n in o.n:
        res = run(plan, n=n, R=o.R, seed=o.seed, workers=o.workers, criteria=Criteria(plan_true=.80, plan_false=.05))
        print(res, "\n")
        if o.out:
            os.makedirs(o.out, exist_ok=True)
            res.to_csv(os.path.join(o.out, f"plan_n{n}.csv"), table="plan")
            res.to_csv(os.path.join(o.out, f"estimands_n{n}.csv"), table="estimands")
