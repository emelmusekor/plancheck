"""Reproduce Nylund, Asparouhov & Muthen (2007) Table 7 (categorical LCA, BIC) cells with the template's structure:
GENERATE -> PLANNED ANALYSES (LCA with 2-6 classes, NumPy EM, 70 starts / 7 to convergence) -> CHAINED CHOICE (lowest BIC)
-> COUNT ENDINGS (k chosen).  One SeedSequence per replication, spawned from one base seed per cell."""
import argparse, csv, json, time, platform
import numpy as np
from joblib import Parallel, delayed

def p8_simple():
    th = np.empty((4, 8))
    for j in range(8):
        low = .10 if j % 2 == 0 else .20
        th[:, j] = low; th[j // 2, j] = .85
    return th
def p10_complex():
    lo = np.array([.10 if j % 2 == 0 else .20 for j in range(10)])   # item 1 (index 0) .10, item 2 .20, ...
    th = np.tile(lo, (4, 1)); th[0, :] = .85; th[1, :5] = .85; th[2, 5:] = .85
    return th
MODELS = {"8simple_equal": (p8_simple(), np.array([.25, .25, .25, .25])),
          "8simple_unequal": (p8_simple(), np.array([.05, .10, .15, .75]) / 1.05),   # published sizes sum to 1.05; rescaled, see log
          "10complex_unequal": (p10_complex(), np.array([.05, .10, .15, .75]) / 1.05)}   # published sizes sum to 1.05; rescaled, see log
CELLS = [("N1", "8simple_equal", 200, 1.00), ("N2", "8simple_unequal", 500, .27), ("N3", "8simple_unequal", 1000, .88),
         ("N4", "10complex_unequal", 200, .08), ("N5", "10complex_unequal", 500, .76)]
K_TRUE, K_RANGE = 4, range(2, 7)
N_STARTS, N_FINAL, INIT_ITER, TOL, MAX_ITER, EPS = 70, 7, 20, 1e-8, 5000, 1e-6

# 2. GENERATING MODEL
def generate(rng, model, n):
    th, pi = MODELS[model]
    c = rng.choice(len(pi), size=n, p=pi)
    return (rng.random((n, th.shape[1])) < th[c]).astype(np.int8)

# 3. PLANNED ANALYSIS: latent class model for binary items, EM on unique patterns, batched over starts
def _em(U, w, pi, th, iters, tol):
    """U (P,J) patterns, w (P,) counts; pi (S,K), th (S,K,J). Returns pi, th, loglik (S,), converged (S,)."""
    prev = np.full(pi.shape[0], -np.inf); conv = np.zeros(pi.shape[0], bool)
    for it in range(iters):
        lth, l1th = np.log(th), np.log1p(-th)
        lj = np.einsum("pj,skj->spk", U, lth) + np.einsum("pj,skj->spk", 1 - U, l1th) + np.log(pi)[:, None, :]
        m = lj.max(2, keepdims=True); lse = m[..., 0] + np.log(np.exp(lj - m).sum(2))
        ll = (w * lse).sum(1)
        post = np.exp(lj - lse[..., None]) * w[None, :, None]           # (S,P,K)
        nk = post.sum(1)
        pi = nk / w.sum(); th = np.clip(np.einsum("spk,pj->skj", post, U) / nk[..., None], EPS, 1 - EPS)
        pi = np.clip(pi, 1e-12, None)
        conv = np.abs(ll - prev) <= tol * np.abs(ll)
        if tol and conv.all():
            break
        prev = ll
    return pi, th, ll, conv

def fit_lca(X, K, rng):
    U, w = np.unique(X, axis=0, return_counts=True); U = U.astype(float); w = w.astype(float)
    J = U.shape[1]
    pi0 = rng.dirichlet(np.full(K, 5.0), N_STARTS); th0 = rng.uniform(.05, .95, (N_STARTS, K, J))
    pi, th, ll, _ = _em(U, w, pi0, th0, INIT_ITER, 0)                   # initial stage: 70 starts, 20 iterations
    best = np.argsort(ll)[-N_FINAL:]                                      # 7 best continued to convergence
    pi, th, ll, conv = _em(U, w, pi[best], th[best], MAX_ITER, TOL)
    i = int(np.argmax(ll))
    n = w.sum(); npar = (K - 1) + K * J
    return dict(ll=float(ll[i]), bic=float(-2 * ll[i] + npar * np.log(n)), converged=bool(conv[i]),
                min_class=float(pi[i].min()), ll_rep=int(np.sum(np.abs(ll - ll[i]) < 1e-4)))

# 4/5. CHAINED CHOICE AND ENDINGS
def one_rep(ss, model, n):
    rng = np.random.default_rng(ss)
    X = generate(rng, model, n)
    fits = {k: fit_lca(X, k, rng) for k in K_RANGE}
    k = min(fits, key=lambda q: fits[q]["bic"])
    return dict(k_chosen=k, all_conv=all(f["converged"] for f in fits.values()),
                best_ll_replicated=fits[k]["ll_rep"], **{f"bic_k{q}": fits[q]["bic"] for q in K_RANGE})

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--R", type=int, default=1200)
    ap.add_argument("--seed", type=int, default=20261213); ap.add_argument("--cells", default="N1,N2,N3,N4,N5")
    ap.add_argument("--jobs", type=int, default=20); ap.add_argument("--out", default="nylund_results.csv")
    a = ap.parse_args(); t0 = time.time(); want = a.cells.split(",")
    cell_seeds = dict(zip([c[0] for c in CELLS], np.random.SeedSequence(a.seed).spawn(len(CELLS))))
    rows, reps_all = [], []
    for cid, model, n, pub in CELLS:
        if cid not in want: continue
        tc = time.time()
        reps = Parallel(n_jobs=a.jobs)(delayed(one_rep)(s, model, n) for s in cell_seeds[cid].spawn(a.R))
        ks = np.array([r["k_chosen"] for r in reps])
        p = float(np.mean(ks == K_TRUE)); se = np.sqrt(p * (1 - p) / a.R); lo, hi = p - 1.96 * se, p + 1.96 * se
        pp = min(max(pub, 1 / 500), 1 - 1 / 500); se_pub = np.sqrt(pp * (1 - pp) / 500)
        sec = abs(p - pub) <= 1.96 * np.sqrt(se ** 2 + se_pub ** 2) + 0.005
        r = dict(paper="Nylund2007", id=cid, source="Table 7 (LCA categorical, BIC)", condition=f"{model}, n={n}",
                 published=pub, reproduced=round(p, 4), mcse=round(float(se), 4), ci_lo=round(float(lo), 4), ci_hi=round(float(hi), 4),
                 agree_primary="yes" if lo <= pub <= hi else "no", agree_secondary="yes" if sec else "no", R=a.R,
                 k_shares=" ".join(f"{q}:{np.mean(ks == q):.3f}" for q in K_RANGE),
                 nonconverged_reps=int(sum(not r["all_conv"] for r in reps)),
                 chosen_ll_replicated_mean=round(float(np.mean([r["best_ll_replicated"] for r in reps])), 2),
                 seconds=round(time.time() - tc, 1))
        rows.append(r); print(r, flush=True)
        for i, rr in enumerate(reps): reps_all.append(dict(id=cid, rep=i, **rr))
    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
    with open(a.out.replace(".csv", "_reps.csv"), "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(reps_all[0])); wr.writeheader(); wr.writerows(reps_all)
    info = dict(seed=a.seed, R=a.R, starts=f"{N_STARTS} initial ({INIT_ITER} EM iterations), {N_FINAL} to convergence",
                tol=TOL, python=platform.python_version(), numpy=np.__version__,
                joblib=__import__("joblib").__version__, elapsed_s=round(time.time() - t0, 1))
    json.dump(info, open(a.out.replace(".csv", "_runinfo.json"), "w"), indent=2); print(info)

if __name__ == "__main__":
    main()
