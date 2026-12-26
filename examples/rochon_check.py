"""Fifteen published rates of Rochon, Gondan & Kieser (2012, Tables 3 and 4), recomputed with plancheck.  SIMULATED DATA ONLY.

Plan: Shapiro-Wilk pretest at .05; Student's t test if it is passed, otherwise the Mann-Whitney U test.  Strategy I tests
both samples, strategy II the pooled residuals.  The list of rates and the rule for agreement are those of
checks/published_results/targets.md, written on 12 December 2026 for the first version of this check, which used the code
that plancheck was developed from.  This file repeats the check with the package and a new seed.

    python rochon_check.py --part 0 --parts 4 --out results      # a quarter of the plans
"""
import argparse
import csv
import math
import os
from functools import lru_cache, partial

import numpy as np
from scipy import stats
from scipy.special import ndtr, stdtr

from plancheck import Plan, run

RATES = [("R1", "I", "exponential", 20, "false", .050), ("R2", "I", "uniform", 20, "false", .050), ("R3", "I", "normal", 20, "false", .051),
         ("R4", "I", "exponential", 10, "true", .254), ("R5", "I", "exponential", 30, "true", .610), ("R6", "I", "exponential", 50, "true", .835),
         ("R7", "I", "uniform", 10, "true", .292), ("R8", "I", "uniform", 30, "true", .714), ("R9", "I", "uniform", 50, "true", .894),
         ("R10", "I", "normal", 10, "true", .245), ("R11", "I", "normal", 30, "true", .625), ("R12", "I", "normal", 50, "true", .842),
         ("R13", "II", "exponential", 20, "true", .454), ("R14", "II", "uniform", 20, "true", .542), ("R15", "II", "normal", 20, "true", .459)]
SCENARIOS = {"true": "distributions differ", "false": "same distribution"}


def generate(rng, n, scenario, dist):
    differ = scenario == SCENARIOS["true"]
    if dist == "exponential":
        return rng.exponential(1, n), rng.exponential(0.5 if differ else 1, n)
    if dist == "uniform":
        return rng.uniform(0, 1, n), rng.uniform(0, 1, n) + (0.2 if differ else 0)
    return rng.normal(0, 1, n), rng.normal(0.6 if differ else 0, 1, n)


@lru_cache(maxsize=None)
def u_cdf(n):
    """P(U <= u) for u = 0 ... n*n under the null, two samples of n without ties (counts of the q-binomial coefficient)."""
    c = np.zeros(n * n + 1); c[0] = 1
    for i in range(1, n + 1):
        k = n + i
        if k <= n * n:
            c[k:] -= c[:-k].copy()                        # multiply by 1 - q^(n+i)
        for j in range(i, n * n + 1):                     # divide by 1 - q^i
            c[j] += c[j - i]
    return np.cumsum(c) / c.sum()


def u_test(x, y):
    """Two-sided p value as in wilcox.test of R: exact below 50 per group, otherwise normal with continuity correction."""
    n = len(x)
    ranks = np.empty(2 * n); ranks[np.argsort(np.concatenate([x, y]))] = np.arange(1, 2 * n + 1)
    u = ranks[:n].sum() - n * (n + 1) / 2
    u = min(u, n * n - u)
    if n < 50:
        return min(1.0, 2 * u_cdf(n)[int(u)])
    return min(1.0, 2 * ndtr((u + 0.5 - n * n / 2) / math.sqrt(n * n * (2 * n + 1) / 12)))


def two_stage(d, strategy):
    x, y = d
    if strategy == "I":
        passed = stats.shapiro(x).pvalue >= .05 and stats.shapiro(y).pvalue >= .05
    else:
        passed = stats.shapiro(np.concatenate([x - x.mean(), y - y.mean()])).pvalue >= .05
    if passed:
        n = len(x)
        t = (x.mean() - y.mean()) / math.sqrt((x.var(ddof=1) + y.var(ddof=1)) / n)
        return {"passed": True, "p": 2 * stdtr(2 * n - 2, -abs(t))}
    return {"passed": False, "p": u_test(x, y)}


def no_estimand(scenario):
    return {}


def conclude(row):
    return "the groups differ" if row["p"] < .05 else "no difference shown"


def make_plan(strategy, dist):
    return Plan(scenarios=SCENARIOS, generate=partial(generate, dist=dist), analyses=[partial(two_stage, strategy=strategy)],
                truths=no_estimand, conclude=conclude, endings=["the groups differ", "no difference shown"], target="the groups differ")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=int, default=20000); ap.add_argument("--seed", type=int, default=20261229)
    ap.add_argument("--part", type=int, default=0); ap.add_argument("--parts", type=int, default=1); ap.add_argument("--out", default=None)
    a = ap.parse_args(); rows = []
    for i, (name, strategy, dist, n, side, published) in enumerate(RATES):
        if i % a.parts != a.part:
            continue
        v = run(make_plan(strategy, dist), n=n, R=a.R, seed=a.seed + i).verdicts()
        p, se = v[f"p_{side}"], v[f"mcse_{side}"]
        se_pub = math.sqrt(published * (1 - published) / 100000)
        rows.append(dict(id=name, strategy=strategy, distribution=dist, n=n, rate="power" if side == "true" else "type I", published=published,
                         plancheck=p, mcse=round(se, 5), agree_primary=abs(p - published) <= 1.96 * se,
                         agree_secondary=abs(p - published) <= 1.96 * math.hypot(se, se_pub) + .0005, R=a.R, seed=a.seed + i))
        print(*rows[-1].values(), flush=True)
    if a.out:
        with open(os.path.join(a.out, f"part{a.part}.csv"), "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
