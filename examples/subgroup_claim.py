"""Example: the conclusion "the program helps only students with low prior knowledge".  SIMULATED DATA ONLY.

Protocol and criteria: criteria/protocol_subgroup_claim_2026-12-26.md, deposited before this file was written.
Two plans are followed on the same data sets.  Both start with the interaction test.  Plan A then reads a
non-significant effect in the high group as "no effect"; plan B asks for a 95% interval inside (-0.20, 0.20).
The claim can be false in four ways, and each is a false scenario of its own.

    python subgroup_claim.py --R 500 --n 128                      # a quick look at one cell size
    python subgroup_claim.py --R 5000 --n 128 --out results       # the setting of the protocol, one n at a time
"""
import argparse
import csv
import json
import os

import numpy as np
from scipy.special import stdtr, stdtrit

from plancheck import Plan, run

TRUE = "only the low group"
EFFECTS = {TRUE: (0.5, 0.0), "no effect": (0.0, 0.0), "same effect": (0.5, 0.5),
           "smaller effect in the high group": (0.5, 0.2), "only the high group": (0.0, 0.5)}
SWEEP = {f"dH = {d:.2f}": (0.5, d) for d in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50)}
ALL = {**EFFECTS, **SWEEP}
BOUND, ALPHA = 0.20, 0.05
TARGET = "helps only the low group"
ENDINGS = {"A": (TARGET, "helps both groups, the low group more", "no difference between the groups shown", "another pattern"),
           "B": (TARGET, "helps both groups, the low group more", "helps the low group, high group unresolved",
                 "no difference between the groups shown", "another pattern")}


def truths(scenario):
    low, high = ALL[scenario]
    return {"interaction": low - high, "low": low, "high": high}


def generate(rng, n, scenario):
    """Four cells of n: control and program in the low group, control and program in the high group."""
    low, high = ALL[scenario]
    return rng.normal(0, 1, (4, n)) + np.array([0, low, 0, high])[:, None]


def cell_means_model(y):
    """One linear model with four cell means and a pooled error variance."""
    n, m = y.shape[1], y.mean(1)
    df = 4 * n - 4
    s2 = ((y - m[:, None]) ** 2).sum() / df
    tc = stdtrit(df, 1 - ALPHA / 2)
    out = {}
    for name, est, k in (("interaction", (m[1] - m[0]) - (m[3] - m[2]), 4), ("low", m[1] - m[0], 2), ("high", m[3] - m[2], 2)):
        se = np.sqrt(s2 * k / n)
        out[name] = (est, est - tc * se, est + tc * se, 2 * stdtr(df, -abs(est / se)))
    return out


def _conclude(row, rule):
    (d, _, _, pd), (l, _, _, pl), (h, lo, hi, ph) = row["interaction"], row["low"], row["high"]
    if pd >= ALPHA:
        return "no difference between the groups shown"
    if d <= 0 or pl >= ALPHA or l <= 0:
        return "another pattern"
    if rule == "A":
        if ph >= ALPHA:
            return TARGET
        return "helps both groups, the low group more" if h > 0 else "another pattern"
    if -BOUND < lo and hi < BOUND:
        return TARGET
    return "helps both groups, the low group more" if ph < ALPHA and h > 0 else "helps the low group, high group unresolved"


def conclude_a(row):
    return _conclude(row, "A")


def conclude_b(row):
    return _conclude(row, "B")


def make_plan(rule, false=tuple(EFFECTS)[1:]):
    return Plan(scenarios={"true": TRUE, "false": list(false)}, generate=generate, analyses=[cell_means_model], truths=truths,
                conclude=conclude_a if rule == "A" else conclude_b, endings=ENDINGS[rule], target=TARGET,
                settings=dict(rule=rule, bound=BOUND, alpha=ALPHA))


def exact_rate(rule, n, low, high, nodes=200):
    """The rate of the target without simulation.  Given the pooled SD s, the two effect estimates are independent normals;
    integrate over the effect in the high group (Gauss-Legendre) and over s (its chi-square quantiles, Gauss-Legendre)."""
    from scipy.special import chdtri, ndtr
    x, w = np.polynomial.legendre.leggauss(nodes)
    u, wu = (x + 1) / 2, w / 2
    df, se = 4 * n - 4, np.sqrt(2 / n)
    s = np.sqrt(chdtri(df, 1 - u) / df)
    c = stdtrit(df, 1 - ALPHA / 2) * s * se                      # smallest significant simple effect, given s
    half = c if rule == "A" else np.maximum(BOUND - c, 0)        # the high-group estimate must lie in (-half, half)
    h = half[:, None] * x[None, :]
    dens = np.exp(-0.5 * ((h - high) / se) ** 2) / (se * np.sqrt(2 * np.pi))
    p_low = ndtr((low - np.maximum(c[:, None], h + np.sqrt(2) * c[:, None])) / se)
    return float(wu @ (half * ((dens * p_low) @ w)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=128); ap.add_argument("--R", type=int, default=500)
    ap.add_argument("--seed", type=int, default=20261226); ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--sweep", action="store_true", help="the second set of the protocol: dH from 0.05 to 0.50")
    ap.add_argument("--out", default=None, help="folder for the CSV files and the run record")
    a = ap.parse_args()
    rows = []
    for rule in "AB":
        plan = make_plan(rule, tuple(SWEEP)) if a.sweep else make_plan(rule)
        res = run(plan, n=a.n, R=a.R, seed=a.seed, workers=a.workers)
        v, sh = res.verdicts(), res.shares()
        verdicts = {TRUE: v["verdict_true"], **{f["scenario"]: f["verdict"] for f in v["false"]}}
        single = {(t["scenario"], t["estimand"]): t["rej"] for t in res.estimand_table()}
        for s in plan.scenario_names:
            p = sh[s][TARGET]
            rows.append({"plan": rule, "n": a.n, "R": a.R, "scenario": s, "dL": ALL[s][0], "dH": ALL[s][1], "target_count": round(p * a.R),
                         "target_rate": p, "mcse": np.sqrt(p * (1 - p) / a.R), "exact": exact_rate(rule, a.n, *ALL[s]),
                         "verdict": "" if a.sweep else verdicts[s], **{f"rej_{e}": single[(s, e)] for e in ("interaction", "low", "high")},
                         **{f"ending: {e}": sh[s].get(e, "") for e in ENDINGS["B"]}})
        print(f"plan {rule}, n = {a.n} per cell")
        for r in (r for r in rows if r["plan"] == rule):
            print(f"  {r['scenario']:34s} {r['target_rate']:.4f} ({r['mcse']:.4f})  exact {r['exact']:.4f}  {r['verdict']}")
    if a.out:
        os.makedirs(a.out, exist_ok=True)
        stem = os.path.join(a.out, f"subgroup_{'sweep' if a.sweep else 'main'}_n{a.n}")
        with open(stem + ".csv", "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
        with open(stem + "_runinfo.json", "w", encoding="utf-8", newline="\n") as fh:
            json.dump(res.run_info, fh, indent=2, default=str)
