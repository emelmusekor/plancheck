"""Exact conclusion rates of the running example for other assumptions, by the integration of examples/subgroup_claim.py.
Added after the results were known.  Writes exact_added.csv."""
import csv
import os
import sys

import numpy as np
from scipy.special import chdtri, ndtr, stdtrit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "examples"))
from subgroup_claim import BOUND, exact_rate  # noqa: E402


def plan_b_rate(n, low, high, level, nodes=200):
    """As exact_rate("B", ...), with an interval of any level for the effect in the high group (n per cell)."""
    x, w = np.polynomial.legendre.leggauss(nodes)
    df, se = 4 * n - 4, np.sqrt(2 / n)
    s = np.sqrt(chdtri(df, 1 - (x + 1) / 2) / df)
    c, ci = stdtrit(df, .975) * s * se, stdtrit(df, (1 + level) / 2) * s * se
    half = np.maximum(BOUND - ci, 0)
    h = half[:, None] * x[None, :]
    dens = np.exp(-0.5 * ((h - high) / se) ** 2) / (se * np.sqrt(2 * np.pi))
    p = ndtr((low - np.maximum(c[:, None], h + np.sqrt(2) * c[:, None])) / se)
    return float(w / 2 @ (half * ((dens * p) @ w)))


rows = []
def add(what, plan, N, low, high, rate):
    rows.append({"what": what, "plan": plan, "N": N, "low": low, "high": high, "rate": round(rate, 4)})


for low in (.3, .4, .5, .6):
    for N in (256, 512, 1024, 2048, 4096, 8192):
        for high in (0, .2, -.2):
            for p in "AB":
                add("effect in the low group", p, N, low, high, exact_rate(p, N // 4, low, high))
for N in (1024, 2048, 4096):
    for high in (0, .2, -.2):
        assert abs(plan_b_rate(N // 4, .5, high, .95) - exact_rate("B", N // 4, .5, high)) < 1e-6
        add("plan B with a 90% interval", "B", N, .5, high, plan_b_rate(N // 4, .5, high, .90))
for low in (.3, .4, .5):
    a = next(n for n in range(64, 5000) if max(exact_rate("A", n, low, h, 60) for h in (.2, -.2)) <= .05 and exact_rate("A", n, low, 0, 60) >= .8)
    b = next(n for n in range(64, 5000) if exact_rate("B", n, low, 0, 60) >= .8)
    add("smallest total N that meets the criteria", "A", 4 * a, low, 0, exact_rate("A", a, low, 0))
    add("smallest total N that meets the criteria", "B", 4 * b, low, 0, exact_rate("B", b, low, 0))
for N in (256, 1024, 4096):
    for high in (-.2, -.5):
        add("no effect in the low group, harm in the high group", "A", N, 0, high, exact_rate("A", N // 4, 0, high))
with open(os.path.join(HERE, "exact_added.csv"), "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
