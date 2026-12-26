"""An addition to subgroup_claim.py, made after its results were known.  SIMULATED DATA ONLY.

The protocol lists four ways in which "helps only the low group" can be false.  It lacks a fifth: the program harms the high
group.  This file runs the two plans of the protocol, unchanged, with negative effects in the high group.

    python subgroup_added.py --R 5000 --n 128 --out results
"""
import argparse
import csv
import json
import os

import numpy as np

import subgroup_claim as G
from plancheck import run

HARM = {f"dH = {d:.2f}": (0.5, d) for d in (-0.05, -0.10, -0.15, -0.20, -0.25, -0.30, -0.40, -0.50)}
G.ALL.update(HARM)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=128); ap.add_argument("--R", type=int, default=500)
    ap.add_argument("--seed", type=int, default=20261228); ap.add_argument("--out", default=None)
    a = ap.parse_args(); rows = []
    for rule in "AB":
        res = run(G.make_plan(rule, tuple(HARM)), n=a.n, R=a.R, seed=a.seed)
        sh = res.shares()
        for s, (low, high) in HARM.items():
            p = sh[s][G.TARGET]
            rows.append({"plan": rule, "n": a.n, "R": a.R, "scenario": s, "dL": low, "dH": high, "target_count": round(p * a.R), "target_rate": p,
                         "mcse": np.sqrt(p * (1 - p) / a.R), "exact": G.exact_rate(rule, a.n, low, high),
                         **{f"ending: {e}": sh[s].get(e, "") for e in G.ENDINGS["B"]}})
            print(rule, a.n, s, f"{p:.4f}  exact {rows[-1]['exact']:.4f}")
    if a.out:
        os.makedirs(a.out, exist_ok=True)
        with open(os.path.join(a.out, f"harm_n{a.n}.csv"), "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
        with open(os.path.join(a.out, f"harm_n{a.n}_runinfo.json"), "w", encoding="utf-8", newline="\n") as fh:
            json.dump(res.run_info, fh, indent=2, default=str)
