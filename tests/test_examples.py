"""Smoke runs of every example at small R."""
import runpy
import sys
from pathlib import Path

import pytest

EX = Path(__file__).resolve().parents[1] / "examples"
sys.path.insert(0, str(EX))

from plancheck import run, sweep  # noqa: E402


def test_quickstart():
    import quickstart as Q
    res = run(Q.plan, n=40, R=30, seed=1)
    assert set(res.shares()) == {"shifted", "no_shift"}
    assert "plan-level criteria" in res.report()


def test_pretest_example():
    import pretest_ttest as P
    sw = sweep(P.make_plan, {"ratio": [1.0, 3.0]}, n=80, R=50, seed=1)
    rows = P.summary_rows(sw)
    assert len(rows) == 4 and all(0 <= r["plan_as_written"] <= 1 for r in rows)


def test_scale_example():
    import scale_plan as S
    t = S.truths("two_traits", 0.0)
    assert set(t) == {"corr_total_y", "slope_B"}
    sw = sweep(S.make_plan, {"w": [0.0, 0.4]}, n=300, R=10, seed=1)
    assert len(sw.table()) == 2


def test_toy_example():
    pytest.importorskip("sklearn")
    import toy_mixture as T
    res = run(T.make_plan(direct=0.0), n=300, R=3, seed=20260613)
    assert set(res.shares()["structure"]) == set(T.ENDINGS)
    assert res.tabulate(lambda r: T.choose_k(r["bic"], 1))


def test_listing_agrees_with_least_squares():
    """The analysis printed in the tutorial, with unequal cells and missing scores, against an ordinary regression."""
    import numpy as np
    import tutorial_listing as L
    rng = np.random.default_rng(4)
    size, mean = [40, 25, 11, 60], [0, .5, 0, .2]
    cells = [rng.normal(m, 1, n) for m, n in zip(mean, size)]
    cells[1][3] = np.nan
    y, high, prog = np.concatenate(cells), np.repeat([0, 0, 1, 1], size), np.repeat([0, 1, 0, 1], size)
    ok = np.isfinite(y)
    X = np.column_stack([np.ones(len(y)), high, prog, (1 - high) * prog])[ok]     # last column: low minus high effect
    b, rss = np.linalg.lstsq(X, y[ok], rcond=None)[:2]
    df = ok.sum() - 4
    half = L.stats.t.ppf(.975, df) * np.sqrt(rss[0] / df * np.diag(np.linalg.inv(X.T @ X)))
    out = L.model(cells)
    assert np.allclose([out["high"][0], out["interaction"][0], out["low"][0]], [b[2], b[3], b[2] + b[3]])
    assert np.allclose([out[k][2] - out[k][0] for k in ("high", "interaction")], half[2:])


def test_printed_plans_agree_with_the_protocol_example():
    """The two plans printed in the tutorial and those of subgroup_claim.py reach the target in the same data sets."""
    import numpy as np
    import subgroup_claim as G
    import tutorial_listing as L
    import tutorial_plan_b as B
    rng, hits = np.random.default_rng(8), [0, 0]
    for i in range(400):
        cells = rng.normal(0, 1, (4, 500)) + np.array([0, .5, 0, (0, .2, -.2, .5)[i % 4]])[:, None]
        printed, protocol = L.model(list(cells)), G.cell_means_model(cells)
        for k, (mine, theirs) in enumerate(((L.conclude, G.conclude_a), (B.conclude_b, G.conclude_b))):
            a = mine(printed) == L.plan.target
            assert a == (theirs(protocol) == G.TARGET)
            hits[k] += a
    assert min(hits) > 10


def test_rochon_u_test_agrees_with_scipy():
    import numpy as np
    from scipy import stats
    import rochon_check as K
    rng = np.random.default_rng(3)
    for n in (10, 30, 50):
        for _ in range(10):
            x, y = rng.normal(0, 1, n), rng.normal(.5, 1, n)
            assert abs(K.u_test(x, y) - stats.mannwhitneyu(x, y, method="exact" if n < 50 else "asymptotic").pvalue) < 1e-12


def test_subgroup_example():
    import subgroup_claim as G
    res = run(G.make_plan("A"), n=128, R=400, seed=1)
    v = res.verdicts()
    assert [f["scenario"] for f in v["false"]] == list(G.EFFECTS)[1:]
    # the simulated rates agree with the rates computed without simulation
    for s, sh in res.shares().items():
        p = G.exact_rate("A", 128, *G.ALL[s])
        assert abs(sh[G.TARGET] - p) < 4 * (max(p * (1 - p), 0.01) / 400) ** 0.5
    assert G.exact_rate("B", 1024, 0.5, 0.0) > 0.98 and G.exact_rate("B", 64, 0.5, 0.0) < 1e-6


def test_mixture_example():
    """One class against the closed form, two well-separated classes against scikit-learn, and the two rules on one run."""
    import numpy as np
    import mixture_regression as M
    d = M.generate(np.random.default_rng(4), 300, M.TRUE, 0.0)
    X = (d["ind"] - d["ind"].mean(0)) / d["ind"].std(0)
    S = np.cov(X.T, bias=True) + 1e-6 * np.eye(4)
    ll = -.5 * (300 * (4 * np.log(2 * np.pi) + np.linalg.slogdet(S)[1]) + np.einsum("ij,jk,ik", X, np.linalg.inv(S), X))
    assert abs(M.fit_mixture(X, 1, np.random.default_rng(0))[0] - (-2 * ll + 14 * np.log(300))) < 1e-6
    bic, P = M.fit_mixture(X, 2, np.random.default_rng(0))
    assert np.allclose(P.sum(1), 1) and max(np.mean(P.argmax(1) == d["c"]), np.mean(P.argmax(1) != d["c"])) > .9
    mixture = pytest.importorskip("sklearn.mixture")
    assert abs(bic - mixture.GaussianMixture(2, n_init=5, tol=1e-8, max_iter=2000, random_state=0).fit(X).bic(X)) < .01
    res = M.both_rules(0.0, n=150, R=3, seed=1)
    for s in res[1].rows:
        for r1, r2 in zip(res[1].rows[s], res[2].rows[s]):
            assert r1["bic"] is r2["bic"] and (r1["ending"] == r2["ending"] or r2["ending"] == "one class")


def test_tutorial_sweep_and_classrooms():
    import numpy as np
    import tutorial_classrooms as C
    import tutorial_listing as L
    import tutorial_sweep as W
    text = str(sweep(W.plan_for, {"high": [.2, .5]}, n=64, R=20, seed=1))
    assert text.count("high = ") == 2 and "Result(" not in text
    # without variance between classrooms the generator gives the cells of the listing; with it, classrooms differ
    cells = C.generate(np.random.default_rng(1), 1600, "smaller")
    assert [len(c) for c in cells] == [1600] * 4
    assert np.allclose([c.mean() for c in cells], [0, .5, 0, .2], atol=.2)
    assert np.var(cells[0].reshape(-1, C.SIZE).mean(1)) > .1 / 2
    both = (cells[0].reshape(-1, C.SIZE).mean(1), cells[2].reshape(-1, C.SIZE).mean(1))
    assert np.corrcoef(*both)[0, 1] > .3                              # the two groups of a classroom share its deviation
    means, ignored = C.model_classrooms(cells), L.model(cells)
    for k in ignored:
        assert abs(means[k][0] - ignored[k][0]) < 1e-9                # same estimates, other standard errors
    assert means["high"][2] - means["high"][1] > ignored["high"][2] - ignored["high"][1]


def test_mixture_with_direct_effects():
    """The larger model fits at least as well, probabilities sum to one, and the test sees a strong relation."""
    import numpy as np
    import mixture_direct_effects as D
    import mixture_regression as M
    d = M.generate(np.random.default_rng(6), 300, M.TRUE, 0.2)
    X, out, null = D.fits(d, seed=1, starts=3)
    assert out[2][0] >= null[0] and np.allclose(out[3][1].sum(0), 1)
    assert out[1][0] <= out[2][0] <= out[3][0] + 1e-6
    assert stats_p(2 * (out[2][0] - null[0])) < 1e-3


def stats_p(lr):
    from scipy import stats
    return stats.chi2.sf(lr, 1)


def test_mediation_example():
    """The coefficients and p values equal those of scipy: a simple regression, and regressions of residuals with partial correlations."""
    import numpy as np
    from scipy import stats
    import mediation_claim as M
    x, m, y = d = M.generate(np.random.default_rng(3), 120, "common cause of M and Y")
    row = M.paths(d)
    lr = stats.linregress(x, m)
    assert row["a"][0] == pytest.approx(lr.slope) and row["a"][3] == pytest.approx(lr.pvalue)
    for name, p, q in (("b", m, x), ("c", x, m)):
        res = [v - np.polyval(np.polyfit(q, v, 1), q) for v in (p, y)]
        r, df = np.corrcoef(*res)[0, 1], len(y) - 3
        assert row[name][0] == pytest.approx(stats.linregress(*res).slope)
        assert row[name][3] == pytest.approx(2 * stats.t.sf(abs(r) * np.sqrt(df / (1 - r * r)), df))
        assert (row[name][1] > 0 or row[name][2] < 0) == (row[name][3] < .05)
    out = run(M.plan, n=200, R=60, seed=2).shares()
    assert out["full mediation"]["full mediation"] > .8 and out["no effects"]["full mediation"] < .05
    assert out["direct effect of 0.1"]["full mediation"] > .5 and out["common cause of M and Y"]["full mediation"] > .5
