"""Example (c): the questionnaire ("scale") plan, written for plancheck.  SIMULATED DATA ONLY.
Re-implements plan_check_example_scale.py and scale_plan_sensitivity.py.

Eight items, traits A (items 1-4) and B (items 5-8, reverse-worded).  Step 1: Horn's parallel analysis (95th percentile of
1,000 random data sets).  Step 2, only if two dimensions: OLS of y on the two subscale means.  Target ending:
"two dimensions, B significant".  Assumption swept: w, the loading of items 5-8 on a wording factor.

    python scale_plan.py --R 200                    # six values of w, under a minute
    python scale_plan.py --R 1000 --seed 20261210   # the published setting
"""
import argparse
from functools import lru_cache, partial

import numpy as np
from scipy import stats

from plancheck import Plan, sweep

LAM, RHO_AB, GAMMA, N_ITEMS = 0.70, 0.50, 0.30, 8
PA_SETS, PA_SEED = 1000, 20261210
SCENARIOS = {"true": "two_traits", "false": "one_trait"}
ENDINGS = ("one dimension", "two dimensions, B significant", "two dimensions, B not significant",
           "three or more dimensions", "failed fit")


def pop_cov(scenario, w):
    if scenario == SCENARIOS["true"]:
        Phi = np.array([[1, RHO_AB, 0], [RHO_AB, 1, 0], [0, 0, 1.0]])
        L = np.zeros((9, 3)); L[:4, 0] = LAM; L[4:8, 1] = LAM; L[4:8, 2] = w; L[8, 1] = GAMMA
    else:
        Phi = np.eye(2)
        L = np.zeros((9, 2)); L[:8, 0] = LAM; L[4:8, 1] = w; L[8, 0] = GAMMA
    C = L @ Phi @ L.T
    C[np.diag_indices(9)] = 1.0
    return C


# 1 truths (closed form from the population covariance matrix)
def truths(scenario, w=0.0):
    C = pop_cov(scenario, w)
    S = np.zeros((2, 9)); S[0, :4] = 0.25; S[1, 4:8] = 0.25
    beta = np.linalg.solve(S @ C @ S.T, S @ C[:, 8])
    tot = np.zeros(9); tot[:8] = 1 / 8
    return {"corr_total_y": float((tot @ C[:, 8]) / np.sqrt(tot @ C @ tot * C[8, 8])), "slope_B": float(beta[1])}


# 2 generating model (same draws in the same order whatever w and the scenario)
def generate(rng, n, scenario, w=0.0):
    Z = rng.standard_normal((n, 2)); M = rng.standard_normal(n)
    E = rng.standard_normal((n, N_ITEMS)); ey = rng.standard_normal(n)
    if scenario == SCENARIOS["true"]:
        A = Z[:, 0]; B = RHO_AB * Z[:, 0] + np.sqrt(1 - RHO_AB ** 2) * Z[:, 1]
    else:
        A = B = Z[:, 0]
    x = np.empty((n, N_ITEMS))
    x[:, :4] = LAM * A[:, None] + np.sqrt(1 - LAM ** 2) * E[:, :4]
    x[:, 4:] = LAM * B[:, None] + w * M[:, None] + np.sqrt(1 - LAM ** 2 - w ** 2) * E[:, 4:]
    y = GAMMA * B + np.sqrt(1 - GAMMA ** 2) * ey
    return dict(x=x, y=y)


# 3 planned analyses
def total_score(d):
    t = d["x"].mean(1)
    r, p = stats.pearsonr(t, d["y"]); n = len(t)
    z, se = np.arctanh(r), 1 / np.sqrt(n - 3)
    return {"corr_total_y": (r, np.tanh(z - 1.959964 * se), np.tanh(z + 1.959964 * se), p)}


@lru_cache(maxsize=None)
def pa_thresholds(n, n_items=N_ITEMS, sets=PA_SETS, seed=PA_SEED):
    rng = np.random.default_rng(seed)
    ev = np.empty((sets, n_items))
    for i in range(sets):
        ev[i] = np.sort(np.linalg.eigvalsh(np.corrcoef(rng.standard_normal((n, n_items)), rowvar=False)))[::-1]
    return np.percentile(ev, 95, axis=0)


def parallel_then_regression(d):
    """Chained analysis.  Extra "pa_excess": eigenvalue k minus its threshold.  Estimand slope_B: run on every data set;
    the plan uses it only where step 1 returns two dimensions."""
    n = len(d["y"])
    ev = np.sort(np.linalg.eigvalsh(np.corrcoef(d["x"], rowvar=False)))[::-1]
    excess = ev - pa_thresholds(n)
    X = np.column_stack([np.ones(n), d["x"][:, :4].mean(1), d["x"][:, 4:].mean(1)])
    XtXi = np.linalg.inv(X.T @ X); b = XtXi @ X.T @ d["y"]
    res = d["y"] - X @ b; s2 = res @ res / (n - 3)
    se = np.sqrt(s2 * XtXi[2, 2]); tc = stats.t.ppf(0.975, n - 3)
    return {"pa_excess": {k + 1: float(excess[k]) for k in range(N_ITEMS)},
            "slope_B": (b[2], b[2] - tc * se, b[2] + tc * se, 2 * stats.t.sf(abs(b[2] / se), n - 3))}


def n_dimensions(excess):
    """Leading eigenvalues above their thresholds, counted from the first.  Can be 0."""
    k = 0
    for j in sorted(excess):
        if excess[j] > 0:
            k = j
        else:
            break
    return k


# 5 how the plan ends
def conclude(row):
    if row.get("pa_excess") is None or not np.isfinite(row["slope_B"][3]):
        return "failed fit"
    k = n_dimensions(row["pa_excess"])
    if k == 0:
        return "failed fit"          # not a case the plan describes
    if k == 1:
        return "one dimension"
    if k >= 3:
        return "three or more dimensions"
    return "two dimensions, B significant" if row["slope_B"][3] < 0.05 else "two dimensions, B not significant"


def make_plan(w=0.0):
    return Plan(scenarios=SCENARIOS, generate=partial(generate, w=w), analyses=[total_score, parallel_then_regression],
                truths=partial(truths, w=w), conclude=conclude, endings=ENDINGS,
                target="two dimensions, B significant", settings=dict(w=w))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=int, default=200); ap.add_argument("--n", type=int, default=300)
    ap.add_argument("--seed", type=int, default=20261210); ap.add_argument("--w", default="0,0.1,0.2,0.3,0.4,0.5")
    ap.add_argument("--workers", type=int, default=1); ap.add_argument("--out", default=None)
    a = ap.parse_args()
    sw = sweep(make_plan, {"w": [float(x) for x in a.w.split(",")]}, n=a.n, R=a.R, seed=a.seed, workers=a.workers)
    print(sw.report())
    if a.out:
        sw.to_csv(a.out)
