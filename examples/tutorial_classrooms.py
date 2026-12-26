"""The running example with students in classrooms, analyzed with and without them.  SIMULATED DATA ONLY.
Added after the results of the protocol were known.

Whole classrooms receive the program or not.  Each has 16 students with low and 16 with high prior knowledge, and
classrooms account for 10% of the variance of the scores within a cell.

    python tutorial_classrooms.py                      # classrooms ignored; n = 256 per cell, 16 classrooms per condition
    python tutorial_classrooms.py --analysis means     # t tests on classroom means
"""
import argparse
from dataclasses import replace

import numpy as np
from scipy import stats

from plancheck import run
from tutorial_listing import EFFECTS, criteria, plan

SIZE, ICC = 16, .10


def generate(rng, n, scenario):
    low, high = EFFECTS[scenario]
    rooms = n // SIZE
    cells = []
    for effect_low, effect_high in ((0, 0), (low, high)):                             # control, program
        room = rng.normal(0, np.sqrt(ICC), (rooms, 1))
        for effect in (effect_low, effect_high):
            cells.append((effect + room + rng.normal(0, np.sqrt(1 - ICC), (rooms, SIZE))).ravel())
    return [cells[0], cells[2], cells[1], cells[3]]                                   # the order of the listing


def model_classrooms(cells):
    """t tests on classroom means: for each contrast, one value per classroom, program against control."""
    low_c, low_p, high_c, high_p = (c.reshape(-1, SIZE).mean(1) for c in cells)
    out = {}
    for name, p, c in (("interaction", low_p - high_p, low_c - high_c), ("low", low_p, low_c), ("high", high_p, high_c)):
        df = len(p) + len(c) - 2
        s2 = (((p - p.mean()) ** 2).sum() + ((c - c.mean()) ** 2).sum()) / df
        est, se = p.mean() - c.mean(), np.sqrt(s2 * (1 / len(p) + 1 / len(c)))
        half = stats.t.ppf(.975, df) * se
        out[name] = (est, est - half, est + half, 2 * stats.t.sf(abs(est / se), df))
    return out


plan_ignored = replace(plan, generate=generate)
plan_means = replace(plan, generate=generate, analyses=[model_classrooms])

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=256); ap.add_argument("--R", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261231)
    ap.add_argument("--analysis", choices=("ignored", "means"), default="ignored")
    a = ap.parse_args()
    print(run({"ignored": plan_ignored, "means": plan_means}[a.analysis], n=a.n, R=a.R, seed=a.seed, criteria=criteria))
