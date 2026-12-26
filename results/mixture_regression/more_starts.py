"""Does the revised plan do better with three classes if EM gets more starts?  Added after the results for N = 300 and 600 were known.
The maximum of the likelihood of rule 3 does not depend on the direct effect of z, but the starting values do, and the rates with three
classes differed between direct effects.  The first 400 data sets of the scenario "three classes" (N = 600) are fitted with 10 and 50 starts.
    python results/mixture_regression/more_starts.py"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "examples"))
import mixture_direct_effects as D  # noqa: E402

SEED, POSITION = 20270102, 3                                          # seed of the main run; "three classes" is the fourth scenario


def one(job):
    direct, seq = job
    d = D.generate(np.random.default_rng(seq), 600, "three classes", direct)
    out = []
    for starts in (10, 50):
        _, fits, null = D.fits(d, seed=int(seq.generate_state(1)[0] % 2**31), starts=starts)
        bic = {k: -2 * f[0] + (18 * k + 2 * (k - 1)) * np.log(600) for k, f in fits.items()}
        out.append((min(bic, key=bic.get), fits[3][0]))
    return out


if __name__ == "__main__":
    seqs = np.random.SeedSequence(SEED).spawn(4)[POSITION].spawn(1000)[:400]
    with ProcessPoolExecutor(4) as ex:
        for direct in (0.0, 0.4):
            r = list(ex.map(one, [(direct, q) for q in seqs], chunksize=5))
            better = np.mean([b[1] - a[1] > .01 for a, b in r])
            print(f"direct effect {direct}: two classes chosen with 10 starts {np.mean([a[0] == 2 for a, _ in r]):.3f}, with 50 starts "
                  f"{np.mean([b[0] == 2 for _, b in r]):.3f}; better solution with three classes found by 50 starts in {better:.3f}", flush=True)
