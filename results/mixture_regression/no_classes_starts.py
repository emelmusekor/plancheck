"""Why is the false rate of rule 1 without classes lower than in the earlier example (toy_mixture.py)?  Added after the results were known.
The earlier example fitted the mixtures with scikit-learn and two starts, and BIC could choose five classes.  Here the first 400 data sets
of the scenario "no classes" of the main run are fitted in that way as well.
    python results/mixture_regression/no_classes_starts.py"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np
from sklearn.mixture import GaussianMixture

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "examples"))
import mixture_regression as M  # noqa: E402

SEED, POSITION, R = 20261230, 1, 400                                  # seed of the main run; "no classes" is the second scenario


def one(seq, direct):
    d = M.generate(np.random.default_rng(seq), 300, "no classes", direct)
    seed = int(seq.generate_state(1)[0] % 2**31)
    X = (d["ind"] - d["ind"].mean(0)) / d["ind"].std(0)
    ours = M.mixture_then_regression(d, seed)
    out = {"ten starts": (min((2, 3, 4), key=ours["bic"].get), ours["slope"][3], ours["bic"])}
    fits = {k: GaussianMixture(k, n_init=2, tol=1e-8, max_iter=2000, random_state=seed).fit(X) for k in (2, 3, 4, 5)}
    bic = {k: g.bic(X) for k, g in fits.items()}
    p = M.logistic(d["z"], fits[2].predict(X).astype(float))[3]
    for name, ks in (("scikit-learn, two starts, 2 to 4 classes", (2, 3, 4)), ("scikit-learn, two starts, 2 to 5 classes", (2, 3, 4, 5))):
        out[name] = (min(ks, key=bic.get), p, bic)
    return out


if __name__ == "__main__":
    seqs = np.random.SeedSequence(SEED).spawn(4)[POSITION].spawn(1000)[:R]
    with ProcessPoolExecutor(4) as ex:
        for direct in (0.0, 0.2, 0.4):
            rows = list(ex.map(partial(one, direct=direct), seqs, chunksize=5))
            print(f"direct effect {direct}, first {R} data sets without classes")
            for name in rows[0]:
                print(f"   {name}: two classes chosen {np.mean([r[name][0] == 2 for r in rows]):.3f}, two classes related to z "
                      f"{np.mean([r[name][0] == 2 and r[name][1] < .05 for r in rows]):.3f}")
            a, b = ([r[n][2] for r in rows] for n in ("ten starts", "scikit-learn, two starts, 2 to 4 classes"))
            for k in (2, 3, 4):
                diff = np.array([y[k] - x[k] for x, y in zip(a, b)])
                print(f"   BIC with {k} classes: two starts worse by more than 0.1 in {np.mean(diff > .1):.3f}, better in {np.mean(diff < -.1):.3f}", flush=True)
