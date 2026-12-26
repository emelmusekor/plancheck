"""Do the rates of the revised plan with three classes depend on the number of EM starts?  Added after the results for N = 300 and 600 were known.
The model fits data with any direct effect of z equally well, so its rates should not depend on the direct effect if EM always found the
maximum; they differed by up to .04.  The first 400 data sets of the scenario "three classes" are fitted with 10 and with 50 starts.
    python results/mixture_regression/more_starts.py --n 600 --direct 0.4 --out out      one file per combination, log likelihoods of all models
    python results/mixture_regression/more_starts.py --summary results/mixture_regression/more_starts"""
import argparse
import csv
import glob
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "examples"))
import mixture_direct_effects as D  # noqa: E402

SEED, POSITION, R = 20270102, 3, 400                                  # seed of the main run; "three classes" is the fourth scenario


def one(job, n, direct):
    i, seq = job
    d = D.generate(np.random.default_rng(seq), n, "three classes", direct)
    scale = n * np.log(d["ind"].std(0)).sum()                         # log likelihood of the data before standardizing
    out = []
    for starts in (10, 50):
        _, fits, _ = D.fits(d, seed=int(seq.generate_state(1)[0] % 2**31), starts=starts)
        out.append([i, n, direct, starts] + [round(fits[k][0] - scale, 6) for k in (1, 2, 3, 4)])
    return out


def chosen(ll, n):
    return 1 + np.argmin([-2 * l + (18 * k + 2 * (k - 1)) * np.log(n) for k, l in enumerate(ll, 1)])


def summary(folder):
    rows = [r for f in sorted(glob.glob(os.path.join(folder, "*.csv"))) for r in csv.reader(open(f, encoding="utf-8")) if r[0] != "data set"]
    ll = {(int(r[1]), float(r[2]), int(r[3]), int(r[0])): np.array(r[4:], float) for r in rows}
    for n in sorted({k[0] for k in ll}):
        directs = sorted({k[1] for k in ll if k[0] == n})
        best = {i: np.max([ll[n, d, s, i] for d in directs for s in (10, 50)], axis=0) for i in range(R)}
        for d in directs:
            a, b = (np.array([ll[n, d, s, i] for i in range(R)]) for s in (10, 50))
            print(f"N = {n}, direct effect {d}: two classes chosen with 10 starts {np.mean([chosen(x, n) == 2 for x in a]):.3f}, with 50 "
                  f"{np.mean([chosen(x, n) == 2 for x in b]):.3f}")
            for k in (2, 3):
                print(f"   {k} classes: 50 starts better than 10 in {np.mean(b[:, k-1] - a[:, k-1] > .01):.3f}, worse in "
                      f"{np.mean(a[:, k-1] - b[:, k-1] > .01):.3f}; best known solution missed with 10 starts in "
                      f"{np.mean([best[i][k-1] - a[i, k-1] > .01 for i in range(R)]):.3f}, with 50 in "
                      f"{np.mean([best[i][k-1] - b[i, k-1] > .01 for i in range(R)]):.3f}")
        print(f"N = {n}, best solution over both direct effects and all starts: two classes chosen {np.mean([chosen(best[i], n) == 2 for i in best]):.3f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=600)
    ap.add_argument("--direct", type=float, default=0.0)
    ap.add_argument("--out", default="out")
    ap.add_argument("--first", type=int, default=R, help="number of data sets")
    ap.add_argument("--summary")
    o = ap.parse_args()
    if o.summary:
        summary(o.summary)
    else:
        seqs = np.random.SeedSequence(SEED).spawn(4)[POSITION].spawn(1000)[:o.first]
        os.makedirs(o.out, exist_ok=True)
        with ProcessPoolExecutor(4) as ex, open(os.path.join(o.out, f"more_starts_n{o.n}_direct{o.direct}.csv"), "w", newline="", encoding="utf-8") as g:
            w = csv.writer(g, lineterminator="\n")
            w.writerow(["data set", "n", "direct", "starts"] + [f"log likelihood, {k} classes" for k in (1, 2, 3, 4)])
            for pair in ex.map(partial(one, n=o.n, direct=o.direct), enumerate(seqs), chunksize=5):
                w.writerows(pair)
