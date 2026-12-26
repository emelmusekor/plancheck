"""Does scikit-learn alone also prefer two classes when the population has three?  Added after the results were known.
100 new data sets of the scenario "three classes" (N = 300, direct effect 0.2), generated here without the example's code.
    python results/mixture_regression/three_classes_sklearn.py"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from sklearn.mixture import GaussianMixture

MEANS = np.array([[0, 0, 0, 0], [2, 2, 2, 2], [2, 2, -2, -2]], float)


def chosen(seed):
    rng = np.random.default_rng([20270101, seed])
    z = rng.normal(size=300)
    c = (rng.random(300) < 1 / (1 + np.exp(.95 - .8 * z))) * (1 + (rng.random(300) < .5))
    X = MEANS[c] + rng.normal(size=(300, 4)) + .2 * z[:, None]
    X = (X - X.mean(0)) / X.std(0)
    bic = [GaussianMixture(k, n_init=10, tol=1e-6, max_iter=2000, random_state=seed).fit(X).bic(X) for k in (1, 2, 3, 4)]
    return int(np.argmin(bic)) + 1


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex:
        n = Counter(ex.map(chosen, range(100)))
    print("number of classes chosen by BIC (1-4) in 100 data sets with three classes:", dict(sorted(n.items())))
