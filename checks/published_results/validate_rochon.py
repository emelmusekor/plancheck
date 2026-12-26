"""Reproduce Rochon, Gondan & Kieser (2012) Tables 3-4 cells with the template's structure:
GENERATE -> PLANNED ANALYSES (pretest, t, U) -> CHAINED CHOICE (pretest picks the test) -> COUNT ENDINGS.
Seeds: one SeedSequence per cell spawned from one base seed (as in second_chain_pretest.py)."""
import argparse, csv, json, time, platform
import numpy as np
from scipy import stats

CELLS = [  # id, table, strategy, dist, n, published
    ("R1", "T3", "I", "exp0", 20, .050), ("R2", "T3", "I", "unif0", 20, .050), ("R3", "T3", "I", "norm0", 20, .051),
    ("R4", "T4", "I", "exp", 10, .254), ("R5", "T4", "I", "exp", 30, .610), ("R6", "T4", "I", "exp", 50, .835),
    ("R7", "T4", "I", "unif", 10, .292), ("R8", "T4", "I", "unif", 30, .714), ("R9", "T4", "I", "unif", 50, .894),
    ("R10", "T4", "I", "norm", 10, .245), ("R11", "T4", "I", "norm", 30, .625), ("R12", "T4", "I", "norm", 50, .842),
    ("R13", "T4", "II", "exp", 20, .454), ("R14", "T4", "II", "unif", 20, .542), ("R15", "T4", "II", "norm", 20, .459)]
ALPHA_PRE, ALPHA = 0.05, 0.05

# 2. GENERATING MODEL
def generate(rng, dist, n, R):
    if dist == "exp0":  return rng.exponential(1, (R, n)), rng.exponential(1, (R, n))
    if dist == "unif0": return rng.uniform(0, 1, (R, n)), rng.uniform(0, 1, (R, n))
    if dist == "norm0": return rng.normal(0, 1, (R, n)), rng.normal(0, 1, (R, n))
    if dist == "exp":   return rng.exponential(1, (R, n)), rng.exponential(0.5, (R, n))   # rate 1 vs rate 2
    if dist == "unif":  return rng.uniform(0, 1, (R, n)), rng.uniform(0.2, 1.2, (R, n))
    if dist == "norm":  return rng.normal(0, 1, (R, n)), rng.normal(0.6, 1, (R, n))

# 3. PLANNED ANALYSES
def pretest_pass(x, y, strategy):
    if strategy == "I":
        return np.array([stats.shapiro(a).pvalue >= ALPHA_PRE and stats.shapiro(b).pvalue >= ALPHA_PRE for a, b in zip(x, y)])
    res = np.hstack([x - x.mean(1, keepdims=True), y - y.mean(1, keepdims=True)])
    return np.array([stats.shapiro(r).pvalue >= ALPHA_PRE for r in res])

def t_p(x, y):
    return stats.ttest_ind(x, y, axis=1, equal_var=True).pvalue

def u_p(x, y):   # as R's wilcox.test: exact for n < 50 (no ties with continuous data), else normal approx. with continuity correction
    n = x.shape[1]
    if n < 50:
        return stats.mannwhitneyu(x, y, axis=1, alternative="two-sided", method="exact").pvalue
    return stats.mannwhitneyu(x, y, axis=1, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue

# 5. PLAN-LEVEL OUTCOME (chained choice and endings)
ENDINGS = ("t test, significant", "t test, not significant", "U test, significant", "U test, not significant")
def endings(passed, pt, pu):
    sig = np.where(passed, pt < ALPHA, pu < ALPHA)
    return {ENDINGS[0]: np.mean(passed & sig), ENDINGS[1]: np.mean(passed & ~sig),
            ENDINGS[2]: np.mean(~passed & sig), ENDINGS[3]: np.mean(~passed & ~sig)}, float(sig.mean())

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--R", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=20261212); ap.add_argument("--out", default="rochon_results.csv")
    a = ap.parse_args(); t0 = time.time()
    seeds = np.random.SeedSequence(a.seed).spawn(len(CELLS)); rows = []
    for (cid, tab, strat, dist, n, pub), ss in zip(CELLS, seeds):
        rng = np.random.default_rng(ss)
        x, y = generate(rng, dist, n, a.R)
        passed = pretest_pass(x, y, strat); pt, pu = t_p(x, y), u_p(x, y)
        ends, p = endings(passed, pt, pu)
        se = np.sqrt(p * (1 - p) / a.R); lo, hi = p - 1.96 * se, p + 1.96 * se
        se_pub = np.sqrt(pub * (1 - pub) / 100000)
        sec = abs(p - pub) <= 1.96 * np.sqrt(se ** 2 + se_pub ** 2) + 0.0005
        r = dict(paper="Rochon2012", id=cid, source=f"Table {tab[1]}", condition=f"Strategy {strat}, {dist}, n={n}, alpha_pre=.05",
                 published=pub, reproduced=round(p, 4), mcse=round(se, 4), ci_lo=round(lo, 4), ci_hi=round(hi, 4),
                 agree_primary="yes" if lo <= pub <= hi else "no", agree_secondary="yes" if sec else "no",
                 R=a.R, share_t_chosen=round(float(passed.mean()), 4))
        rows.append(r); print(r, flush=True)
    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    info = dict(seed=a.seed, R=a.R, python=platform.python_version(), numpy=np.__version__,
                scipy=__import__("scipy").__version__, elapsed_s=round(time.time() - t0, 1))
    json.dump(info, open(a.out.replace(".csv", "_runinfo.json"), "w"), indent=2); print(info)

if __name__ == "__main__":
    main()
