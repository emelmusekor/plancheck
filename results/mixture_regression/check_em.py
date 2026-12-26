"""Check of the EM program against scikit-learn, as specified in section 6 of the protocol.
Run from the repository root: python results/mixture_regression/check_em.py

check_em_first_version.txt and check_em_second_version.txt are the outputs for two earlier versions of the program, which
did not pass: with two starts, and with ten starts of which only the best two after 30 steps were completed, EM sometimes
stopped at a poorer local maximum.  The present version completes all ten starts.  Before the check
was passed, conclusion rates had been computed only in a trial of the program with two data sets per scenario (N = 200)."""
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "examples"))
import mixture_regression as M  # noqa: E402


def compare(job):
    from sklearn.mixture import GaussianMixture
    s, i, d = job
    X = (d["ind"] - d["ind"].mean(0)) / d["ind"].std(0)
    own = M.mixture_then_regression(d, seed=i)["bic"]
    ref = {k: GaussianMixture(k, n_init=2, tol=1e-8, max_iter=2000, random_state=i).fit(X).bic(X) for k in (1, 2, 3, 4)}
    return s, i, own, ref, [[min(range(m, 5), key=b.get) for m in (2, 1)] for b in (own, ref)]


if __name__ == "__main__":
    rng = np.random.default_rng(1)
    jobs = [(s, i, M.generate(rng, 300, s, 0.2)) for s in [M.TRUE, *M.FALSE] for i in range(5)]
    same, worst = 0, -np.inf
    with ProcessPoolExecutor(4) as ex:
        for s, i, own, ref, pick in ex.map(compare, jobs):
            same += pick[0] == pick[1]
            worst = max(worst, own[1] - ref[1], own[2] - ref[2])
            print(f"{s:24s} {i}  own minus scikit-learn, BIC of 1-4 classes: " + " ".join(f"{own[k] - ref[k]:+8.3f}" for k in own),
                  f" chosen (rule 1, rule 2): {pick[0]} {pick[1]}", flush=True)
    print(f"same choice under both rules in {same} of 20 data sets; largest excess BIC for one and two classes {worst:.4f}")
    passed = same >= 19 and worst <= .1
    print("check", "passed" if passed else "NOT passed")
    sys.exit(0 if passed else 1)
