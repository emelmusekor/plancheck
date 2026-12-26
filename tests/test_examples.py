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
