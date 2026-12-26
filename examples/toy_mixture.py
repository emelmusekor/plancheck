"""Example (a): the toy plan of plan_check_template.py, written for plancheck.  SIMULATED DATA ONLY.

Four planned analyses on one data set: a Welch two-group comparison, a Pearson correlation with missing x, and a chained
analysis -- a Gaussian mixture with 1-5 classes, class number by lowest BIC, then a logistic regression of the modal
two-class split on a covariate z.  Target ending: "two classes, significant slope".
Needs scikit-learn (pip install plancheck[mixture]).

    python toy_mixture.py --R 20                  # about a minute
    python toy_mixture.py --R 20 --direct 0.4 --kmin 2
"""
import argparse
from functools import partial

import numpy as np
from scipy import stats

from plancheck import Plan, run

DELTA, RHO, BETA, SEP, N_IND, P_MISSING_X = 0.5, 0.30, 0.80, 4.0, 4, 0.10
SCENARIOS = {"true": "structure", "false": "null"}
ENDINGS = ("one class", "two classes, significant slope", "two classes, slope not significant",
           "three or more classes", "failed fit")


# 1 truths
def truths(scenario):
    return {"mean_diff": DELTA, "corr_xy": RHO, "slope_z": BETA if scenario == SCENARIOS["true"] else 0.0}


# 2 generating model
def generate(rng, n, scenario, direct=0.0):
    g = rng.integers(0, 2, n)
    out = DELTA * g + rng.normal(0, 1, n)
    xy = rng.multivariate_normal([0, 0], [[1, RHO], [RHO, 1]], n)
    x = np.where(rng.random(n) < P_MISSING_X, np.nan, xy[:, 0]); y = xy[:, 1]
    z = rng.normal(0, 1, n)
    if scenario == SCENARIOS["true"]:
        c = (rng.random(n) < 1 / (1 + np.exp(-(-0.95 + BETA * z)))).astype(int)
    else:
        c = np.zeros(n, int)
    shift = np.full(N_IND, SEP / np.sqrt(N_IND))
    ind = rng.normal(0, 1, (n, N_IND)) + np.outer(c, shift) + direct * z[:, None]
    return dict(g=g, out=out, x=x, y=y, z=z, ind=ind)


# 3 planned analyses
def two_group(d):
    a, b = d["out"][d["g"] == 1], d["out"][d["g"] == 0]
    diff = a.mean() - b.mean()
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = np.sqrt(va + vb); df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    tcrit = stats.t.ppf(0.975, df)
    return {"mean_diff": (diff, diff - tcrit * se, diff + tcrit * se, 2 * stats.t.sf(abs(diff / se), df))}


def correlation(d):
    ok = np.isfinite(d["x"]) & np.isfinite(d["y"])
    r, p = stats.pearsonr(d["x"][ok], d["y"][ok]); n = int(ok.sum())
    z, se = np.arctanh(r), 1 / np.sqrt(n - 3)
    return {"corr_xy": (r, np.tanh(z - 1.959964 * se), np.tanh(z + 1.959964 * se), p)}


def _logit_fit(x, yb):
    X = np.column_stack([np.ones_like(x), x]); b = np.zeros(2)
    for _ in range(50):
        mu = 1 / (1 + np.exp(-X @ b)); W = mu * (1 - mu) + 1e-9
        step = np.linalg.solve(X.T @ (X * W[:, None]) + 1e-9 * np.eye(2), X.T @ (yb - mu))
        b = b + step
        if np.max(np.abs(step)) < 1e-8:
            break
    mu = 1 / (1 + np.exp(-X @ b)); W = mu * (1 - mu) + 1e-9
    cov = np.linalg.inv(X.T @ (X * W[:, None]) + 1e-9 * np.eye(2))
    return b[1], np.sqrt(cov[1, 1])


def mixture_then_regression(d, seed, n_init=2, tol=1e-8):
    """Chained analysis: BIC of 1-5 classes (an extra, read by conclude), then the slope of the two-class split on z."""
    from sklearn.mixture import GaussianMixture
    X = (d["ind"] - d["ind"].mean(0)) / d["ind"].std(0)
    bic, fits = {}, {}
    for k in range(1, 6):
        gm = GaussianMixture(k, covariance_type="full", n_init=n_init, tol=tol, max_iter=2000, random_state=seed).fit(X)
        bic[k] = gm.bic(X); fits[k] = gm
    lab = fits[2].predict(X)
    if X[lab == 1, 0].mean() < X[lab == 0, 0].mean():
        lab = 1 - lab
    zs = (d["z"] - d["z"].mean()) / d["z"].std()
    b, se = _logit_fit(zs, lab.astype(float))
    p = 2 * stats.norm.sf(abs(b / se)) if se > 0 else np.nan
    return {"bic": bic, "slope_z": (b, b - 1.959964 * se, b + 1.959964 * se, p)}


def choose_k(bic, k_min):
    return min((k for k in bic if k >= k_min), key=bic.get)


# 5 how the plan ends
def conclude(row, k_min=1):
    if row.get("bic") is None or not np.isfinite(row["slope_z"][3]):
        return "failed fit"
    k = choose_k(row["bic"], k_min)
    if k == 1:
        return "one class"
    if k >= 3:
        return "three or more classes"
    return "two classes, significant slope" if row["slope_z"][3] < 0.05 else "two classes, slope not significant"


def make_plan(direct=0.0, k_min=1, n_init=2, tol=1e-8):
    return Plan(scenarios=SCENARIOS, generate=partial(generate, direct=direct),
                analyses=[two_group, correlation, partial(mixture_then_regression, n_init=n_init, tol=tol)],
                truths=truths, conclude=partial(conclude, k_min=k_min), endings=ENDINGS,
                target="two classes, significant slope",
                settings=dict(direct=direct, k_min=k_min, n_init=n_init, tol=tol))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=int, default=20); ap.add_argument("--n", type=int, default=300)
    ap.add_argument("--seed", type=int, default=20260613); ap.add_argument("--direct", type=float, default=0.0)
    ap.add_argument("--kmin", type=int, default=1); ap.add_argument("--ninit", type=int, default=2)
    ap.add_argument("--tol", type=float, default=1e-8); ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    res = run(make_plan(a.direct, a.kmin, a.ninit, a.tol), n=a.n, R=a.R, seed=a.seed, workers=a.workers)
    print(res.report())
    print("step 1 alone, BIC class number:", {s: {k: round(v[0], 3) for k, v in t.items()}
                                              for s, t in res.tabulate(lambda r: choose_k(r["bic"], a.kmin) if r.get("bic") else None).items()})
    if a.out:
        res.to_csv(a.out)
