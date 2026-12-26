"""The revised plan of the mixture example: the model includes the direct effects of z (rule 3).  SIMULATED DATA ONLY.
Protocol: criteria/protocol_mixture_revision_2026-12-26.md.  Scenarios and data are those of mixture_regression.py.

In class k the indicators are normal with mean a_k + b_k z and an unrestricted covariance matrix; the probability of class k
follows a multinomial logistic model in z.  BIC chooses among one to four classes.  With two classes, a likelihood-ratio test
compares the model with one in which the class probabilities do not depend on z.

    python mixture_direct_effects.py --R 25               # N = 300, direct effect 0.2; one to several minutes
"""
import argparse
import csv
import json
import os
from functools import partial

import numpy as np
from scipy import stats

from mixture_regression import ENDINGS, FALSE, TARGET, TRUE, generate, start
from plancheck import Plan, run

LEVEL = .025


def fit(X, z, k, P, related=True, tol=1e-8, max_iter=3000):
    """EM from the starting probabilities P[class, start, person]; all starts are run to convergence, side by side.
    Returns (log likelihood, P[class, person], parameters) of the best one."""
    n, p = X.shape
    i, j = np.triu_indices(p)
    double = np.where(i == j, 1, 2)
    F = np.column_stack([np.ones(n), z, z * z, X, X * z[:, None], X[:, i] * X[:, j]])     # a class density is linear in F
    Ft, T = np.ascontiguousarray(F.T), np.column_stack([np.ones(n), z])
    ns = P.shape[1]
    G = np.zeros((k, ns, 2))                                          # logistic coefficients, last class = reference
    if k > 1:
        w = np.clip(P.mean(2), 1e-6, None)
        G[:, :, 0] = np.log(w / w[-1])
    old, best = np.full(ns, -np.inf), (-np.inf, None, None)
    for step in range(max_iter):
        ns = P.shape[1]
        M = P.reshape(-1, n) @ F + 1e-10                              # M step: weighted moments of every class
        w = M[:, 0]
        S2 = np.stack([M[:, 0], M[:, 1], M[:, 1], M[:, 2]], 1).reshape(-1, 2, 2) + 1e-9 * np.eye(2)
        C = np.stack([M[:, 3:3 + p], M[:, 3 + p:3 + 2 * p]], 1)       # sums of (1, z) x'
        B = np.linalg.solve(S2, C)                                    # intercepts and direct effects
        S = np.zeros((len(M), p, p))
        S[:, i, j] = S[:, j, i] = M[:, 3 + 2 * p:]
        S = (S - B.transpose(0, 2, 1) @ C) / w[:, None, None]
        S = (S + S.transpose(0, 2, 1)) / 2 + 1e-6 * np.eye(p)
        Q = np.linalg.inv(S)
        BQ = B @ Q
        BQB = BQ @ B.transpose(0, 2, 1)
        const = -.5 * (p * np.log(2 * np.pi) + np.linalg.slogdet(S)[1])
        coef = np.column_stack([const - .5 * BQB[:, 0, 0], -BQB[:, 0, 1], -.5 * BQB[:, 1, 1], BQ[:, 0], BQ[:, 1],
                                -.5 * Q[:, i, j] * double])
        if k > 1:
            if related:
                for _ in range(2 if step else 8):
                    G = newton(G, P, T)
            else:
                w_ = P.mean(2)
                G[:, :, 0] = np.log(w_ / w_[-1])
        eta = G @ T.T                                                 # E step
        eta -= np.log(np.exp(eta - eta.max(0)).sum(0)) + eta.max(0)
        L = (coef @ Ft).reshape(k, ns, n) + eta
        top = L.max(0)
        P = np.exp(np.maximum(L - top, -50))
        s = P.sum(0)
        P /= s
        ll = (top + np.log(s)).sum(1)
        done = (np.abs(ll - old) < tol * n) | ~np.isfinite(ll) | (step == max_iter - 1)
        old = ll
        if done.any():
            for r in np.flatnonzero(done):
                if np.isfinite(ll[r]) and ll[r] > best[0]:
                    q = np.arange(k) * ns + r
                    best = (float(ll[r]), P[:, r].copy(), (B[q].copy(), S[q].copy(), G[:, r].copy()))
            P, G, old = np.ascontiguousarray(P[:, ~done]), G[:, ~done], ll[~done]
            if not len(old):
                break
    return best


def newton(G, P, T):
    """One Newton step of the multinomial logistic regression of the class probabilities on z, for every start."""
    k, ns, _ = G.shape
    eta = G @ T.T
    pr = np.exp(eta - eta.max(0))
    pr /= pr.sum(0)
    grad = ((P - pr)[:-1] @ T).transpose(1, 0, 2).reshape(ns, -1)
    H = np.empty((ns, k - 1, 2, k - 1, 2))
    TT = np.column_stack([T[:, 0], T[:, 1], T[:, 1], T[:, 1] ** 2])
    for a in range(k - 1):
        for b in range(a, k - 1):
            v = pr[a] * ((a == b) - pr[b])
            H[:, a, :, b, :] = H[:, b, :, a, :] = (v @ TT).reshape(ns, 2, 2)
    d = np.linalg.solve(H.reshape(ns, 2 * (k - 1), -1) + 1e-8 * np.eye(2 * (k - 1)), grad[:, :, None])[:, :, 0]
    G = G.copy()
    G[:-1] += np.clip(d, -2, 2).reshape(ns, k - 1, 2).transpose(1, 0, 2)
    return G


def fits(d, seed, starts=10):
    """The models with one to four classes, and the model with two classes unrelated to z."""
    X, z, rng = (d["ind"] - d["ind"].mean(0)) / d["ind"].std(0), d["z"], np.random.default_rng(seed)
    out = {}
    for k in (1, 2, 3, 4):
        P = np.stack([start(X, k, rng).T for _ in range(starts if k > 1 else 1)], axis=1)
        out[k] = fit(X, z, k, P)
        if k == 2:
            null = fit(X, z, 2, np.concatenate([P, out[2][1][:, None]], axis=1), related=False)
            again = fit(X, z, 2, null[1][:, None].copy())             # the larger model must not fit worse
            out[2] = max(out[2], again, key=lambda r: r[0])
    return X, out, null


def analysis(d, seed):
    n = len(d["z"])
    _, out, null = fits(d, seed)
    lr = max(2 * (out[2][0] - null[0]), 0)
    return {"bic": {k: -2 * f[0] + (18 * k + 2 * (k - 1)) * np.log(n) for k, f in out.items()}, "p_related": float(stats.chi2.sf(lr, 1))}


def conclude(row):
    if row["failed"] or not np.isfinite([*row["bic"].values(), row["p_related"]]).all():
        return "failed fit"
    k = min(row["bic"], key=row["bic"].get)
    if k == 2:
        return TARGET if row["p_related"] < LEVEL else "two classes, not related"
    return "one class" if k == 1 else "three or more classes"


def truths(scenario):
    return {}


def make_plan(direct):
    return Plan(scenarios={"true": TRUE, "false": FALSE}, truths=truths, generate=partial(generate, direct=direct),
                analyses=[analysis], conclude=conclude, endings=ENDINGS, target=TARGET, settings={"direct": direct, "rule": 3})


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=300); ap.add_argument("--R", type=int, default=25)
    ap.add_argument("--direct", type=float, default=0.2); ap.add_argument("--seed", type=int, default=20270102)
    ap.add_argument("--workers", type=int, default=1); ap.add_argument("--out", default=None)
    a = ap.parse_args()
    res = run(make_plan(a.direct), n=a.n, R=a.R, seed=a.seed, workers=a.workers)
    v, sh, rows = res.verdicts(), res.shares(), []
    print(f"rule 3, N = {a.n}, direct effect {a.direct}")
    for d in [dict(scenario=TRUE, p=v["p_true"], mcse=v["mcse_true"], verdict=v["verdict_true"])] + v["false"]:
        s = d["scenario"]
        rows.append({"rule": 3, "direct": a.direct, "n": a.n, "R": a.R, "scenario": s, "target_rate": d["p"], "mcse": d["mcse"],
                     "verdict": d["verdict"], **{f"ending: {e}": sh[s][e] for e in ENDINGS}})
        print(f"  {s:24s} {d['p']:.3f} ({d['mcse']:.3f})  {d['verdict']:12s}  endings {[round(sh[s][e], 3) for e in ENDINGS]}")
    if a.out:
        os.makedirs(a.out, exist_ok=True)
        stem = os.path.join(a.out, f"revision_n{a.n}_direct{a.direct:.1f}")
        with open(stem + ".csv", "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
        with open(stem + "_runinfo.json", "w", encoding="utf-8", newline="\n") as fh:
            json.dump(res.run_info, fh, indent=2, default=str)
