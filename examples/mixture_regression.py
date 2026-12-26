"""A plan whose later step depends on an earlier one: a mixture model, then a regression on the classes.
SIMULATED DATA ONLY.  Protocol: criteria/protocol_mixture_regression_2026-12-26.md

Hoped-for conclusion: "two groups of persons exist, and membership is related to z".
Rule 1 (planned) lets BIC choose among two to four classes, rule 2 (revised) among one to four.

    python mixture_regression.py --R 25                   # direct effect 0.2; one to several minutes
    python mixture_regression.py --R 1000 --direct 0.2 --workers 4 --out ../results/mixture_regression
"""
import argparse
import csv
import json
import os
from dataclasses import replace
from functools import partial

import numpy as np
from scipy import stats

from plancheck import Plan, run

# 1. The scenarios
TRUE = "two classes, related"
FALSE = ["no classes", "two classes, unrelated", "three classes"]
TARGET = "two classes, related to z"
ENDINGS = ("one class", TARGET, "two classes, not related", "three or more classes", "failed fit")
MEANS = np.array([[0, 0, 0, 0], [2, 2, 2, 2], [2, 2, -2, -2]], float)


def truths(scenario):
    """The slope of the regression on the true classes, where there are two of them."""
    return {TRUE: {"slope, classes known": 0.8}, "two classes, unrelated": {"slope, classes known": 0.0}}.get(scenario, {})


# 2. The data
def generate(rng, n, scenario, direct):
    z = rng.normal(0, 1, n)
    if scenario == "no classes":
        c = np.zeros(n, int)
    elif scenario == "two classes, unrelated":
        c = (rng.random(n) < .30).astype(int)
    else:
        c = (rng.random(n) < 1 / (1 + np.exp(.95 - .8 * z))).astype(int)
        if scenario == "three classes":
            c = c * (1 + (rng.random(n) < .5))
    return {"z": z, "c": c, "ind": MEANS[c] + direct * z[:, None] + rng.normal(0, 1, (n, 4))}


# 3. The analyses
def logistic(z, y):
    """Slope of a logistic regression of y (0/1) on z: estimate, Wald limits, p."""
    X, b = np.column_stack([np.ones_like(z), z]), np.zeros(2)
    if not 0 < y.sum() < len(y):
        return (np.nan,) * 4
    for _ in range(50):
        mu = 1 / (1 + np.exp(-X @ b))
        info = X.T @ (X * (mu * (1 - mu))[:, None])
        step = np.linalg.solve(info, X.T @ (y - mu))
        b = b + step
        if np.abs(step).max() < 1e-9:
            break
    se = np.sqrt(np.linalg.inv(info)[1, 1])
    return b[1], b[1] - 1.959964 * se, b[1] + 1.959964 * se, 2 * stats.norm.sf(abs(b[1] / se))


def known_classes(d):
    """The regression alone, on the true classes.  Without two true classes it cannot be run."""
    return {"slope, classes known": logistic(d["z"], d["c"].astype(float))} if set(d["c"]) == {0, 1} else {}


def start(X, k, rng):
    """Starting classes: k-means++ centers and a few steps of k-means."""
    C = X[[rng.integers(len(X))]]
    while len(C) < k:
        d2 = ((X[:, None] - C) ** 2).sum(2).min(1)
        C = np.vstack([C, X[rng.choice(len(X), p=d2 / d2.sum())]])
    for _ in range(20):
        lab = ((X[:, None] - C) ** 2).sum(2).argmin(1)
        C = np.array([X[lab == j].mean(0) if (lab == j).any() else X[rng.integers(len(X))] for j in range(k)])
    return np.eye(k)[lab]


def fit_mixture(X, k, rng, starts=10, tol=1e-8, max_iter=2000):
    """EM for a Gaussian mixture with unrestricted covariances: (BIC, class probabilities) of the best of all starts.
    Every start is run to convergence.  The starts are computed side by side: P[class, start, person]."""
    n, p = X.shape
    i, j = np.triu_indices(p)
    F = np.column_stack([np.ones(n), X, X[:, i] * X[:, j]])           # the log density of a class is linear in F
    Ft, double = np.ascontiguousarray(F.T), np.where(i == j, 1, 2)
    P = np.stack([start(X, k, rng).T for _ in range(starts if k > 1 else 1)], axis=1)
    old, best = np.full(P.shape[1], -np.inf), (-np.inf, None)
    for step in range(max_iter):
        M = P.reshape(-1, n) @ F + 1e-12                              # M step: weighted moments of every class
        w, m = M[:, 0], M[:, 1:p + 1] / M[:, [0]]
        S = np.zeros((len(M), p, p))
        S[:, i, j] = S[:, j, i] = M[:, p + 1:] / w[:, None]
        S += 1e-6 * np.eye(p) - m[:, :, None] * m[:, None, :]
        Q = np.linalg.inv(S)
        Qm = (Q @ m[:, :, None])[:, :, 0]
        const = np.log(w / n) - .5 * (p * np.log(2 * np.pi) + np.linalg.slogdet(S)[1] + (m * Qm).sum(1))
        L = np.column_stack([const, Qm, -.5 * Q[:, i, j] * double]) @ Ft                     # E step
        L = L.reshape(P.shape)
        top = L.max(0)
        P = np.exp(np.maximum(L - top, -50))                          # subnormal numbers would slow the program down
        s = P.sum(0)
        P /= s
        ll = (top + np.log(s)).mean(1)
        done = (np.abs(ll - old) < tol) | (step == max_iter - 1)
        old = ll
        if done.any():
            for r in np.flatnonzero(done):
                if ll[r] > best[0]:
                    best = (ll[r], P[:, r].T.copy())
            P, old = np.ascontiguousarray(P[:, ~done]), ll[~done]
            if not len(old):
                break
    npar = k - 1 + k * p + k * p * (p + 1) // 2
    return -2 * n * best[0] + npar * np.log(n), best[1]


def mixture_then_regression(d, seed):
    X = (d["ind"] - d["ind"].mean(0)) / d["ind"].std(0)
    rng = np.random.default_rng(seed)
    fits = {k: fit_mixture(X, k, rng) for k in (1, 2, 3, 4)}
    return {"bic": {k: f[0] for k, f in fits.items()}, "slope": logistic(d["z"], fits[2][1].argmax(1).astype(float))}


# 4. The conclusion
SMALLEST = {1: 2, 2: 1}                      # rule: smallest number of classes that BIC may choose


def chosen(row, k_min):
    return min(range(k_min, 5), key=row["bic"].get)


def conclude(row, k_min):
    if row["failed"] or not np.isfinite([*row["bic"].values(), *row["slope"]]).all():
        return "failed fit"
    k = chosen(row, k_min)
    if k == 2:
        return TARGET if row["slope"][3] < .05 else "two classes, not related"
    return "one class" if k == 1 else "three or more classes"


def make_plan(direct, rule):
    return Plan(scenarios={"true": TRUE, "false": FALSE}, truths=truths, generate=partial(generate, direct=direct),
                analyses=[known_classes, mixture_then_regression], conclude=partial(conclude, k_min=SMALLEST[rule]), endings=ENDINGS,
                target=TARGET, settings={"direct": direct, "rule": rule})


def both_rules(direct, n, R, seed, workers=1):
    """Results of the two rules, applied to the same fitted models."""
    first = run(make_plan(direct, 1), n=n, R=R, seed=seed, workers=workers)
    second = replace(first, plan=make_plan(direct, 2), run_info={**first.run_info, "settings": {"direct": direct, "rule": 2}},
                     rows={s: [{**r, "ending": conclude(r, SMALLEST[2])} for r in rows] for s, rows in first.rows.items()})
    return {1: first, 2: second}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=300); ap.add_argument("--R", type=int, default=100)
    ap.add_argument("--direct", type=float, default=0.2); ap.add_argument("--seed", type=int, default=20261230)
    ap.add_argument("--workers", type=int, default=1); ap.add_argument("--out", default=None)
    a = ap.parse_args()
    results = both_rules(a.direct, a.n, a.R, a.seed, a.workers)
    rows = []
    for rule, res in results.items():
        v, sh = res.verdicts(), res.shares()
        print(f"rule {rule}, direct effect {a.direct}")
        for d in [dict(scenario=TRUE, p=v["p_true"], mcse=v["mcse_true"], verdict=v["verdict_true"])] + v["false"]:
            s = d["scenario"]
            alone = [t["rej"] for t in res.estimand_table() if t["scenario"] == s]
            rows.append({"rule": rule, "direct": a.direct, "n": a.n, "R": a.R, "scenario": s, "target_rate": d["p"], "mcse": d["mcse"],
                         "verdict": d["verdict"], "regression_alone": alone[0] if alone else "", **{f"ending: {e}": sh[s][e] for e in ENDINGS}})
            print(f"  {s:24s} {d['p']:.3f} ({d['mcse']:.3f})  {d['verdict']:12s}  endings {[round(sh[s][e], 3) for e in ENDINGS]}")
    if a.out:
        os.makedirs(a.out, exist_ok=True)
        stem = os.path.join(a.out, f"mixture_n{a.n}_direct{a.direct:.1f}")
        with open(stem + ".csv", "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
        with open(stem + "_runinfo.json", "w", encoding="utf-8", newline="\n") as fh:
            json.dump(results[1].run_info, fh, indent=2, default=str)
