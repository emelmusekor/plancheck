"""The two-stage test of examples/pretest_ttest.py with 1,000,000 data sets per row (vectorized; SIMULATED DATA ONLY).

The first published table used 50,000 per row.  One row of it (SD ratio 1.5, conclusion true) lay about 2.5 standard errors
below two later runs with other seeds, so every row was run again with more data sets and a new seed.

    python two_stage_large.py 1.5        # one SD ratio, writes two_stage_1.5.csv
"""
import csv
import os
import sys

import numpy as np
from scipy.special import stdtr

N1, N2, DELTA, CHUNKS, SIZE, SEED = 20, 60, 0.8, 50, 20000, 20261228


def pooled_p(a, b):
    n1, n2 = a.shape[1], b.shape[1]
    s2 = ((n1 - 1) * a.var(1, ddof=1) + (n2 - 1) * b.var(1, ddof=1)) / (n1 + n2 - 2)
    return 2 * stdtr(n1 + n2 - 2, -np.abs((a.mean(1) - b.mean(1)) / np.sqrt(s2 * (1 / n1 + 1 / n2))))


def welch_p(a, b):
    v1, v2 = a.var(1, ddof=1) / a.shape[1], b.var(1, ddof=1) / b.shape[1]
    df = (v1 + v2) ** 2 / (v1 ** 2 / (a.shape[1] - 1) + v2 ** 2 / (b.shape[1] - 1))
    return 2 * stdtr(df, -np.abs((a.mean(1) - b.mean(1)) / np.sqrt(v1 + v2)))


def levene_p(a, b):
    return pooled_p(np.abs(a - np.median(a, 1, keepdims=True)), np.abs(b - np.median(b, 1, keepdims=True)))


if __name__ == "__main__":
    ratio = float(sys.argv[1]); rows = []
    for k, (truth, delta) in enumerate((("false", 0.0), ("true", DELTA))):
        rng = np.random.default_rng([SEED, round(10 * ratio), k]); count = np.zeros(4)
        for _ in range(CHUNKS):
            a, b = rng.normal(delta, ratio, (SIZE, N1)), rng.normal(0, 1, (SIZE, N2))
            pl, ps, pw = levene_p(a, b), pooled_p(a, b), welch_p(a, b)
            count += [(x < .05).sum() for x in (pl, ps, pw, np.where(pl < .05, pw, ps))]
        rate = count / (CHUNKS * SIZE)
        rows.append(dict(sd_ratio=ratio, conclusion_is=truth, R=CHUNKS * SIZE,
                         **dict(zip(("pretest_significant", "student_always", "welch_always", "plan_as_written"), rate.round(5)))))
        print(rows[-1])
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"two_stage_{ratio}.csv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
