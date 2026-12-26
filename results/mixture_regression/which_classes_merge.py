"""Three classes in the population, two chosen by BIC: which classes are merged?  Added after the results were known.
500 new data sets (N = 300, direct effect 0.2), fitted with the program of the example.
    python results/mixture_regression/which_classes_merge.py"""
import os
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "examples"))
import mixture_regression as M  # noqa: E402


def merged(seed):
    rng = np.random.default_rng([20270103, seed])
    d = M.generate(rng, 300, "three classes", 0.2)
    X = (d["ind"] - d["ind"].mean(0)) / d["ind"].std(0)
    fits = {k: M.fit_mixture(X, k, rng) for k in (1, 2, 3, 4)}
    k = min(fits, key=lambda q: fits[q][0])
    if k != 2:
        return f"{k} classes chosen"
    lab = fits[2][1].argmax(1)
    share = np.array([lab[d["c"] == c].mean() for c in range(3)])     # share of each true class assigned to solution class 1
    side = share > .5
    if min(np.maximum(share, 1 - share)) < .8:
        return "2 chosen, a true class is split (less than 80% in one class)"
    pair = [f"{a + 1} and {b + 1}" for a, b in ((0, 1), (0, 2), (1, 2)) if side[a] == side[b]]
    return "2 chosen, merged: " + (pair[0] if len(pair) == 1 else "all")


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex:
        n = Counter(ex.map(merged, range(500), chunksize=5))
    for k, v in sorted(n.items()):
        print(f"{v:4d}  {k}")
