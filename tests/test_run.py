"""Runner: determinism, parallel = serial, failure handling, tables, CSV, sweep."""
import csv
import json
import os
import sys
from functools import partial
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
import pretest_ttest as P  # noqa: E402

from plancheck import Criteria, Plan, run, sweep  # noqa: E402


def _flaky_analysis(d):
    a, b = d
    if a[0] > 1.5:                       # fails in some data sets
        raise RuntimeError("no convergence")
    return {"diff_welch": (a.mean() - b.mean(), -9, 9, 0.5), "flag": 1}


def _flaky_conclude(row):
    return "failed fit" if row["failed"] else "fine"


def test_same_seed_same_output():
    r1 = run(P.make_plan(1.5), n=80, R=60, seed=7)
    r2 = run(P.make_plan(1.5), n=80, R=60, seed=7)
    assert r1.rows == r2.rows
    assert r1.report() == r2.report()
    r3 = run(P.make_plan(1.5), n=80, R=60, seed=8)
    assert r1.rows != r3.rows


def test_parallel_equals_serial():
    r1 = run(P.make_plan(2.0), n=80, R=101, seed=3, workers=1)
    r2 = run(P.make_plan(2.0), n=80, R=101, seed=3, workers=3)
    assert r1.rows == r2.rows
    assert r1.estimand_table() == r2.estimand_table()


def test_shares_and_verdicts_consistent():
    res = run(P.make_plan(1.0), n=80, R=200, seed=11)
    sh = res.shares()
    for s in sh:
        assert sum(sh[s].values()) == pytest.approx(1.0)
    v = res.verdicts()
    assert v["p_true"] == sh["difference"]["groups differ"]
    assert v["mcse_true"] == pytest.approx(np.sqrt(v["p_true"] * (1 - v["p_true"]) / 200))
    pt = {d["ending"]: d for d in res.plan_table()}
    assert pt["groups differ"]["is_target"] and pt["groups differ"]["share_no_difference"] == v["p_false"]


def test_failed_analysis_recorded():
    plan = Plan(scenarios=P.SCENARIOS, generate=P.generate, analyses=[P.student, _flaky_analysis],
                truths=P.truths, conclude=_flaky_conclude, endings=["fine", "failed fit"], target="fine")
    res = run(plan, n=80, R=200, seed=5)
    rows = res.rows["difference"]
    failed = [r for r in rows if r["failed"]]
    assert failed and all(np.isnan(r["diff_welch"][0]) and "flag" not in r for r in failed)
    tab = {(t["scenario"], t["estimand"]): t for t in res.estimand_table()}
    assert tab[("difference", "diff_welch")]["n_failed"] == len(failed)
    assert res.shares()["difference"]["failed fit"] == len(failed) / 200


def test_verdict_withheld_when_the_analysis_fails():
    """A plan whose analysis gives no result never reaches the target; this must not be read as a met criterion."""
    from plancheck import Criteria

    def analysis(d):
        return {"m": (float("nan"),) * 4}
    kw = dict(scenarios={"true": "yes", "false": "no"}, generate=lambda rng, n, s: rng.normal(0, 1, n), analyses=[analysis],
              truths=lambda s: {"m": 1.0 if s == "yes" else 0.0}, conclude=lambda r: "effect" if r["m"][3] < .05 else "none",
              endings=["effect", "none"], target="effect")
    res = run(Plan(**kw), n=5, R=40, seed=1)
    v = res.verdicts()
    assert v["p_false"] == 0 and v["verdict_false"] == v["verdict_true"] == "withheld" and not v["acceptable"]
    assert "WARNING" in res.report() and res.failed_share() == {"yes": 1.0, "no": 1.0}
    assert run(Plan(**kw), n=5, R=40, seed=1, criteria=Criteria(max_failed=1)).verdicts()["verdict_false"] != "withheld"


def _stops(d, limit):
    if d[0] > limit:
        raise RuntimeError("no\n convergence")
    return {"m": (d.mean(), d.mean() - 1, d.mean() + 1, .5)}


def _careless_plan(limit):
    """conclude() does not look at row["failed"], so a data set without a result is counted as "no effect"."""
    return Plan(scenarios={"true": "yes", "false": "no"}, generate=lambda rng, n, s: rng.normal(0, 1, n), analyses=[partial(_stops, limit=limit)],
                truths=lambda s: {"m": 0.0}, conclude=lambda r: "effect" if r["m"][3] < .05 else "no effect",
                endings=["effect", "no effect"], target="no effect")


def test_failure_is_described_the_same_way_in_every_run(tmp_path):
    """The name of a partial used to contain a memory address, so that two runs with one seed gave different files."""
    texts = []
    for name in ("a.csv", "b.csv"):
        res = run(_careless_plan(1.5), n=5, R=60, seed=1)
        res.to_csv(str(tmp_path / name))
        texts.append(open(tmp_path / name, encoding="utf-8").read())
    assert texts[0] == texts[1] and "0x" not in texts[0]
    assert {f for r in res.rows["yes"] for f in r["failed"]} == {"_stops: RuntimeError: no convergence"}
    assert "first error: _stops: RuntimeError: no convergence" in res.report()


def test_warning_when_a_failed_data_set_counts_as_the_target():
    res = run(_careless_plan(1.5), n=5, R=60, seed=1)
    k = sum(bool(r["failed"]) for r in res.rows["yes"])
    assert k and f"{k} of these data sets were counted as 'no effect'" in res.report()
    assert "WARNING" not in run(_careless_plan(99), n=5, R=60, seed=1).report()


def test_bad_plans_rejected():
    kw = dict(generate=P.generate, analyses=[P.student], truths=P.truths, conclude=P.conclude, endings=P.ENDINGS)
    with pytest.raises(ValueError):
        Plan(scenarios={"yes": "a", "no": "b"}, target="groups differ", **kw)
    with pytest.raises(ValueError):
        Plan(scenarios=P.SCENARIOS, target="not an ending", **kw)
    bad = Plan(scenarios=P.SCENARIOS, target="groups differ", **{**kw, "conclude": lambda r: "???"})
    with pytest.raises(ValueError):
        run(bad, n=80, R=5, seed=1)


def test_csv_and_runinfo(tmp_path):
    res = run(P.make_plan(1.0), n=80, R=20, seed=2, criteria=Criteria(plan_true=.7))
    path = tmp_path / "reps.csv"
    res.to_csv(str(path))
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    assert len(rows) == 40 and {"diff_student_est", "levene_p", "ending"} <= set(rows[0])
    info = json.load(open(tmp_path / "reps_runinfo.json", encoding="utf-8"))
    assert info["seed"] == 2 and info["R"] == 20 and info["criteria"]["plan_true"] == .7 and "numpy" in info
    for t in ("estimands", "plan"):
        res.to_csv(str(tmp_path / f"{t}.csv"), table=t)
        assert os.path.getsize(tmp_path / f"{t}.csv") > 0


def test_sweep_same_streams():
    sw = sweep(P.make_plan, {"ratio": [1.0, 3.0]}, n=80, R=30, seed=4)
    assert [p["ratio"] for p, _ in sw.results] == [1.0, 3.0]
    # every grid point uses the same streams: a single run at one grid value reproduces that point exactly
    single = run(P.make_plan(3.0), n=80, R=30, seed=4)
    assert single.rows == sw.results[1][1].rows
    assert len(sw.table()) == 2 and "verdict_true" in sw.table()[0]


def _shift_plan(false):
    """Target 'a up, b flat': true at (1, 0); false in several ways, one scenario each."""
    means = {"only a": (1.0, 0.0), "none": (0.0, 0.0), "both": (1.0, 1.0), "only b": (0.0, 1.0)}

    def generate(rng, n, scenario):
        return tuple(rng.normal(m, 1, n) for m in means[scenario])

    def tests(d):
        out = {}
        for k, x in zip("ab", d):
            se = x.std(ddof=1) / np.sqrt(len(x)); z = x.mean() / se
            out[k] = (x.mean(), x.mean() - 2 * se, x.mean() + 2 * se, 0.01 if abs(z) > 2 else 0.5)
        return out

    def conclude(row):
        return "a up, b flat" if row["a"][3] < .05 and row["b"][3] >= .05 else "other"

    return Plan(scenarios={"true": "only a", "false": false}, generate=generate, analyses=[tests],
                truths=lambda s: dict(zip("ab", means[s])), conclude=conclude, endings=["a up, b flat", "other"], target="a up, b flat")


def test_several_false_scenarios():
    res = run(_shift_plan(["none", "both", "only b"]), n=30, R=100, seed=9)
    v = res.verdicts()
    assert list(res.rows) == ["only a", "none", "both", "only b"]
    assert [d["scenario"] for d in v["false"]] == ["none", "both", "only b"]
    assert all(d["p"] == res.shares()[d["scenario"]]["a up, b flat"] for d in v["false"])
    assert v["p_false"] == max(d["p"] for d in v["false"])
    assert v["acceptable"] == (v["verdict_true"] == "met" and all(d["verdict"] == "met" for d in v["false"]))
    text = res.report()
    assert all(f"by '{s}'" in text for s in ("none", "both", "only b"))


def test_adding_a_false_scenario_leaves_the_others_unchanged():
    one = run(_shift_plan("none"), n=30, R=50, seed=9)
    three = run(_shift_plan(["none", "both", "only b"]), n=30, R=50, seed=9)
    assert one.rows["only a"] == three.rows["only a"] and one.rows["none"] == three.rows["none"]


def test_false_scenario_names_checked():
    for bad in ([], ["none", "none"], ["only a"], "only a"):
        with pytest.raises(ValueError):
            _shift_plan(bad)


def test_sweep_csv_and_runinfo(tmp_path):
    sw = sweep(P.make_plan, {"ratio": [1.0, 3.0]}, n=80, R=30, seed=4)
    sw.to_csv(str(tmp_path / "sweep.csv"))
    assert [float(r["ratio"]) for r in csv.DictReader(open(tmp_path / "sweep.csv", encoding="utf-8"))] == [1.0, 3.0]
    info = json.load(open(tmp_path / "sweep_runinfo.json", encoding="utf-8"))
    assert [d["parameters"] for d in info] == [{"ratio": 1.0}, {"ratio": 3.0}] and {d["seed"] for d in info} == {4}
