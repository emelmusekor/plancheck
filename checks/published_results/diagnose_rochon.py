"""POST HOC diagnosis (not a retuned reproduction): for the disagreeing cells, the plan reduces to the U test almost always.
Compare the unconditional U-test power with the paper's own 'U test only' row (Table 4) under three p-value methods."""
import numpy as np
from scipy import stats
R = 100000; rng = np.random.default_rng(np.random.SeedSequence(99991))
for n, pub_u in ((30, .612), (50, .835)):
    x, y = rng.exponential(1, (R, n)), rng.exponential(.5, (R, n))
    out = {}
    for lab, kw in (("exact", dict(method="exact")), ("asymptotic+cc", dict(method="asymptotic", use_continuity=True)),
                    ("asymptotic, no cc", dict(method="asymptotic", use_continuity=False))):
        p = np.mean(stats.mannwhitneyu(x, y, axis=1, alternative="two-sided", **kw).pvalue < .05)
        out[lab] = round(float(p), 4)
    print(f"exponential 1 vs 2, n={n}: U-only power, paper Table 4 {pub_u}; here (R={R}, MCSE ~{np.sqrt(.25/R):.4f}): {out}")
