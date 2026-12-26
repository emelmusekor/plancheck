"""Check of examples/mixture_direct_effects.py, as specified in section 4 of its protocol.
Run from the repository root: python results/mixture_regression/check_direct_effects.py"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy import optimize, stats

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "examples"))
import mixture_direct_effects as D  # noqa: E402
import mixture_regression as M  # noqa: E402

TRIL = np.tril_indices(4)


def pack(par, related):
    B, S, G = par
    t = [(G[0] - G[1])[:2 if related else 1]]
    for b, s in zip(B, S):
        L = np.linalg.cholesky(s)
        L[np.diag_indices(4)] = np.log(np.diag(L))
        t += [b.ravel(), L[TRIL]]
    return np.concatenate(t)


def loglik(t, X, z, related):
    """The log likelihood with two classes, written without the code of the example."""
    q = 2 if related else 1
    eta = t[0] + (t[1] * z if related else 0)
    parts = []
    for c, log_p in enumerate((-np.logaddexp(0, -eta), -np.logaddexp(0, eta))):
        u = t[q + c * 18:q + (c + 1) * 18]
        L = np.zeros((4, 4))
        L[TRIL] = u[8:]
        L[np.diag_indices(4)] = np.exp(np.diag(L))
        resid = X - np.column_stack([np.ones_like(z), z]) @ u[:8].reshape(2, 4)
        parts.append(log_p + stats.multivariate_normal(np.zeros(4), L @ L.T).logpdf(resid))
    return np.logaddexp(*parts).sum()


def compare(job):
    s, i, d = job
    X, out, null = D.fits(d, seed=i)
    res = []
    for f, related in ((out[2], True), (null, False)):
        t = pack(f[2], related)
        opt = optimize.minimize(lambda v: -loglik(v, X, d["z"], related), t, method="BFGS", options={"maxiter": 60})
        res.append((abs(loglik(t, X, d["z"], related) - f[0]), -opt.fun - f[0]))
    one = np.column_stack([np.ones(len(X)), d["z"]])
    r = X - one @ np.linalg.lstsq(one, X, rcond=None)[0]
    ref = stats.multivariate_normal(np.zeros(4), r.T @ r / len(X) + 1e-6 * np.eye(4)).logpdf(r).sum()
    return s, i, res, abs(out[1][0] - ref)


if __name__ == "__main__":
    rng = np.random.default_rng(2)
    jobs = [(s, i, M.generate(rng, 300, s, 0.2)) for s in [M.TRUE, *M.FALSE] for i in range(3)]
    worst = np.zeros(3)
    with ProcessPoolExecutor(4) as ex:
        for s, i, res, one in ex.map(compare, jobs):
            worst = np.maximum(worst, [max(r[0] for r in res), max(r[1] for r in res), one])
            print(f"{s:24s} {i}  related: difference {res[0][0]:.1e}, gain {res[0][1]:.5f}   unrelated: difference {res[1][0]:.1e}, "
                  f"gain {res[1][1]:.5f}   one class: difference {one:.1e}", flush=True)
    d = M.generate(np.random.default_rng(3), 20000, M.TRUE, 0.2)
    P = np.stack([M.start(d["ind"], 2, np.random.default_rng(q)).T for q in range(2)], axis=1)
    _, _, (B, S, G) = D.fit(d["ind"], d["z"], 2, P)
    hi = int(B[1, 0].sum() > B[0, 0].sum())
    slope = (G[hi] - G[1 - hi])[1]
    err = max(abs(B[hi, 0] - 2).max(), abs(B[1 - hi, 0]).max(), abs(B[:, 1] - .2).max(), abs(slope - .8))
    print(f"N = 20,000: largest error of class means, direct effects, and logistic slope {err:.3f}")
    ok = worst[0] < 1e-6 and worst[1] <= .01 and worst[2] < 1e-6 and err <= .1
    print(f"largest differences: {worst[0]:.1e} (two classes), {worst[2]:.1e} (one class); largest gain of BFGS {worst[1]:.5f}")
    print("check", "passed" if ok else "NOT passed")
    sys.exit(0 if ok else 1)
