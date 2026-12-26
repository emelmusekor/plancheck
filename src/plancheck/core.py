"""Plan, run, Result and sweep.

The runner follows plan_check_template.py: one SeedSequence per run, spawned once per scenario, then R times per
scenario; replication i of a scenario uses numpy.random.default_rng(child_i) for the data, and the analyses that take a
`seed` argument receive int(child_i.generate_state(1)[0] % 2**31).  With the same seed, a plan written for plancheck
therefore sees the same data sets as the same plan written in the template.
"""
from __future__ import annotations

import csv
import inspect
import itertools
import json
import math
import os
import platform
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from datetime import datetime
from functools import partial
from typing import Any, Callable, Mapping, Sequence

import numpy as np

from .judge import Criteria, judge, mcse_rate, verdict

NAN4 = (float("nan"),) * 4


@dataclass
class Plan:
    """A chained analysis plan, written as five things.

    scenarios  {"true": name, "false": name or list of names}: the scenario in which the target conclusion is true, and the
               one or more in which it is false.  A compound conclusion can be false in several ways; list each as a
               scenario of its own.  Every false scenario is judged against the same criterion.
    generate   generate(rng, n, scenario) -> data (any object) for one replication
    analyses   list of functions analysis(data) or analysis(data, seed) -> dict.  An entry whose key is an estimand name
               (a key of truths()) must be a tuple (estimate, lower, upper, p).  Any other key is kept as is ("extra"),
               for example the BIC of every class number, so that conclude() can apply the selection rule.  lower and
               upper are the limits of a 95% interval (their coverage is judged against Criteria.coverage).
    truths     truths(scenario) -> {estimand: true value}
    conclude   conclude(row) -> one of endings.  row holds every estimand tuple, every extra, and row["failed"], one text
               "name: error" for every analysis that raised an exception in this replication (its estimands are NaN, its
               extras missing).  Check row["failed"] first: a comparison with NaN is False and raises no error.
    endings    every possible ending of the plan
    target     the ending the study hopes to report
    settings   optional dict of assumptions, stored in the run record
    """
    scenarios: Mapping[str, Any]
    generate: Callable
    analyses: Sequence[Callable]
    truths: Callable
    conclude: Callable
    endings: Sequence[str]
    target: str
    settings: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        if set(self.scenarios) != {"true", "false"}:
            raise ValueError('scenarios must have exactly the keys "true" and "false"')
        if not self.false_scenarios:
            raise ValueError("at least one false scenario is needed")
        if len(set(self.scenario_names)) != len(self.scenario_names):
            raise ValueError("the scenarios need different names")
        if self.target not in self.endings:
            raise ValueError(f"target {self.target!r} is not one of the endings")
        if len(set(self.endings)) != len(self.endings):
            raise ValueError("endings must be unique")
        self.endings = tuple(self.endings)
        self.analyses = tuple(self.analyses)

    @property
    def false_scenarios(self):
        """The names of the false scenarios, as a tuple (one name is allowed as a plain string)."""
        f = self.scenarios["false"]
        return (f,) if isinstance(f, str) else tuple(f)

    @property
    def scenario_names(self):
        """The true scenario first, then the false ones: the order in which the random streams are spawned."""
        return (self.scenarios["true"],) + self.false_scenarios


def _takes_seed(fn):
    try:
        return "seed" in inspect.signature(fn).parameters
    except (TypeError, ValueError):
        return False


def _describe(fn, error):
    """'name: error' in one line, the same in every run (the repr of a partial would contain a memory address)."""
    while isinstance(fn, partial):
        fn = fn.func
    text = " ".join(str(error).split())[:200]
    return f"{getattr(fn, '__name__', type(fn).__name__)}: {type(error).__name__}" + (f": {text}" if text else "")


def _one_replication(plan: Plan, seed_seq, scenario, n, estimands):
    rng = np.random.default_rng(seed_seq)
    data = plan.generate(rng, n, scenario)
    aseed = int(seed_seq.generate_state(1)[0] % 2**31)
    row = {"failed": []}
    for fn in plan.analyses:
        try:
            out = fn(data, seed=aseed) if _takes_seed(fn) else fn(data)
        except Exception as error:            # a failed fit is recorded, never silently skipped
            row["failed"].append(_describe(fn, error))
            continue
        for k, v in out.items():
            if k in estimands:
                v = tuple(float(x) for x in v)
                if len(v) != 4:
                    raise ValueError(f"estimand {k!r} must be (estimate, lower, upper, p)")
            row[k] = v
    for e in estimands:
        row.setdefault(e, NAN4)
    ending = plan.conclude(row)
    if ending not in plan.endings:
        raise ValueError(f"conclude() returned {ending!r}, which is not in endings; add it to the endings of the plan")
    row["ending"] = ending
    return row


def _chunk(args):
    plan, seqs, scenario, n, estimands = args
    return [_one_replication(plan, q, scenario, n, estimands) for q in seqs]


def _versions():
    import importlib.metadata as md
    out = {"python": platform.python_version()}
    for pkg in ("plancheck", "numpy", "scipy", "scikit-learn"):
        try:
            out[pkg] = md.version(pkg)
        except Exception:
            out[pkg] = "not installed"
    return out


def run(plan: Plan, n: int, R: int, seed: int, workers: int = 1, criteria: Criteria = Criteria()) -> "Result":
    """Simulate R data sets of size n in each scenario, run every analysis on each, and count the endings.

    The result does not depend on workers: the random streams are fixed by seed and the rows are put back in order.
    Every row is kept in memory (about 1 KB per data set for a small plan), so R = 50,000 in two scenarios needs about
    100 MB, and a sweep multiplies this by the number of grid points."""
    if R < 2:
        raise ValueError("R must be at least 2")
    t0 = time.time()
    base = np.random.SeedSequence(seed)
    names = list(plan.scenario_names)
    scen_seeds = dict(zip(names, base.spawn(len(names))))
    truths = {s: dict(plan.truths(s)) for s in names}
    rows = {}
    for s in names:
        seqs = scen_seeds[s].spawn(R)
        est = tuple(truths[s])
        if workers <= 1:
            rows[s] = _chunk((plan, seqs, s, n, est))
        else:
            size = math.ceil(R / (workers * 4))
            jobs = [(plan, seqs[i:i + size], s, n, est) for i in range(0, R, size)]
            with ProcessPoolExecutor(max_workers=workers) as ex:
                rows[s] = [r for part in ex.map(_chunk, jobs) for r in part]
    info = dict(seed=seed, R=R, n=n, workers=workers, scenarios=dict(plan.scenarios), target=plan.target,
                settings={k: (v if isinstance(v, (int, float, str, bool, type(None))) else repr(v)) for k, v in plan.settings.items()},
                criteria=criteria.as_dict(), **_versions(),
                started=datetime.fromtimestamp(t0).astimezone().isoformat(timespec="seconds"),
                elapsed_seconds=round(time.time() - t0, 2))
    return Result(plan=plan, rows=rows, truths=truths, criteria=criteria, run_info=info)


@dataclass
class Result:
    plan: Plan
    rows: dict
    truths: dict
    criteria: Criteria
    run_info: dict

    @property
    def R(self):
        return self.run_info["R"]

    # ---- single estimands -------------------------------------------------------------------------------
    def estimand_table(self):
        """One dict per scenario and estimand: truth, mean estimate, bias (MCSE), coverage (MCSE), rejection (MCSE),
        n used, n failed, and the flags bias_ok, cov_ok, rate_ok (rate = power, or Type I for a null truth)."""
        out = []
        for s, rows in self.rows.items():
            for e, t in self.truths[s].items():
                arr = np.array([r[e] for r in rows], float)
                j = judge(arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3], t, self.criteria)
                out.append(dict(scenario=s, estimand=e, rate_kind="type I" if j["small"] else "power", **j))
        return out

    # ---- plan level -------------------------------------------------------------------------------------
    def endings(self, scenario):
        return [r["ending"] for r in self.rows[scenario]]

    def shares(self):
        """{scenario: {ending: share}}, the denominator being R (failed replications included)."""
        return {s: {e: self.endings(s).count(e) / len(rows) for e in self.plan.endings} for s, rows in self.rows.items()}

    def plan_table(self):
        """One dict per ending: share and MCSE in each scenario; is_target marks the target ending."""
        sh = self.shares()
        out = []
        for e in self.plan.endings:
            d = dict(ending=e, is_target=(e == self.plan.target))
            for s in self.rows:
                p = sh[s][e]
                d[f"share_{s}"] = p
                d[f"mcse_{s}"] = float(np.sqrt(p * (1 - p) / self.R))
            out.append(d)
        return out

    def _failed_rows(self, s):
        return [r for r in self.rows[s] if r["failed"] or not all(np.isfinite(r[e]).all() for e in self.truths[s])]

    def failed_share(self):
        """{scenario: share of data sets in which an analysis raised an exception or an estimand is not finite}."""
        return {s: len(self._failed_rows(s)) / len(rows) for s, rows in self.rows.items()}

    def verdicts(self):
        """The plan-level criteria: the target ending must be frequent where it is true (>= plan_true) and rare where
        it is false (<= plan_false); each side 'met', 'undetermined' or 'not met'.  "false" lists every false scenario;
        p_false, mcse_false and verdict_false repeat the one with the highest rate, named in false_scenario.
        A scenario with failed analyses in more than max_failed of its data sets is 'withheld': a plan whose analysis
        does not run never reaches the target, and its rate of 0 says nothing about the plan."""
        sh, c, bad = self.shares(), self.criteria, self.failed_share()
        pt = sh[self.plan.scenarios["true"]][self.plan.target]
        vt = "withheld" if bad[self.plan.scenarios["true"]] > c.max_failed else verdict(pt, c.plan_true, self.R, "min", c.band)
        false = []
        for s in self.plan.false_scenarios:
            p = sh[s][self.plan.target]
            false.append(dict(scenario=s, p=p, mcse=float(np.sqrt(p * (1 - p) / self.R)),
                              verdict="withheld" if bad[s] > c.max_failed else verdict(p, c.plan_false, self.R, "max", c.band)))
        worst = max(false, key=lambda d: d["p"])
        return dict(target=self.plan.target, p_true=pt, mcse_true=float(np.sqrt(pt * (1 - pt) / self.R)), verdict_true=vt,
                    p_false=worst["p"], mcse_false=worst["mcse"], verdict_false=worst["verdict"],
                    false_scenario=worst["scenario"], false=false,
                    acceptable=(vt == "met" and all(d["verdict"] == "met" for d in false)))

    def tabulate(self, fn):
        """Share (and MCSE) of the values of fn(row) in each scenario, e.g. the class number a selection rule picks
        (the check of one step alone).  Returns {scenario: {value: (share, mcse)}}."""
        out = {}
        for s, rows in self.rows.items():
            vals = [fn(r) for r in rows]
            out[s] = {v: mcse_rate([x == v for x in vals]) for v in sorted(set(vals), key=repr)}
        return out

    # ---- output -----------------------------------------------------------------------------------------
    def report(self):
        c, L = self.criteria, []
        L.append(f"R = {self.R}, n = {self.run_info['n']}, seed = {self.run_info['seed']}.  "
                 f"MCSE of a rate at R replications is at most {0.5 / np.sqrt(self.R):.3f}.")
        tab = self.estimand_table()
        for s in self.rows:
            L.append(f"\n=== scenario: {s} ===")
            L.append(f"{'estimand':14s} {'truth':>7s} {'mean':>7s} {'bias (MCSE)':>15s} {'cover (MCSE)':>14s} "
                     f"{'reject (MCSE)':>15s} {'n':>5s}  flags")
            for j in (t for t in tab if t["scenario"] == s):
                ok = lambda b: "ok" if b else "FAIL"
                L.append(f"{j['estimand']:14s} {j['truth']:7.3f} {j['mean_est']:7.3f} {j['bias']:+8.3f} ({j['bias_mcse']:.3f}) "
                         f"{j['coverage']:6.3f} ({j['cov_mcse']:.3f}) {j['rej']:7.3f} ({j['rej_mcse']:.3f}) {j['n']:5d}  "
                         f"bias:{ok(j['bias_ok'])} cover:{ok(j['cov_ok'])} {j['rate_kind']}:{ok(j['rate_ok'])}"
                         + (f"  failed:{j['n_failed']}" if j["n_failed"] else ""))
        names = self.plan.scenario_names
        w = max(12, max(len(e) for e in self.plan.endings))
        cw = {s: max(17, len(s)) for s in names}
        L.append("\n=== how the plan ends (share of data sets, MCSE) ===")
        L.append(f"{'ending':{w}s} " + " ".join(f"{s:>{cw[s]}s}" for s in names))
        for d in self.plan_table():
            cells = (f"{d['share_' + s]:.3f} ({d['mcse_' + s]:.3f})".rjust(cw[s]) for s in names)
            L.append(f"{d['ending']:{w}s} " + " ".join(cells) + ("   <- target" if d["is_target"] else ""))
        v = self.verdicts()
        L.append(f"plan-level criteria: '{v['target']}' reached in {v['p_true']:.3f} of data sets where it is true "
                 f"(>= {c.plan_true}: {v['verdict_true']}) and in "
                 + ", ".join(f"{d['p']:.3f} where it is false" + (f" by '{d['scenario']}'" if len(v["false"]) > 1 else "")
                             + f" (<= {c.plan_false}: {d['verdict']})" for d in v["false"]) + ".")
        for s, p in self.failed_share().items():
            if p > 0:
                L.append(f"WARNING: an analysis failed or gave no finite result in {p:.3f} of the data sets of '{s}'"
                         + (" (verdict withheld)." if p > c.max_failed else "."))
                bad = self._failed_rows(s)
                first = next((r["failed"][0] for r in bad if r["failed"]), None)
                if first:
                    L.append(f"   first error: {first}")
                k = sum(r["ending"] == self.plan.target for r in bad)
                if k:
                    L.append(f"   {k} of these data sets were counted as '{self.plan.target}'; if this is not intended, let conclude() "
                             "check row['failed'] and non-finite values first.")
        L.append(f"A rate within {c.band:g} MCSE of a threshold is 'undetermined', not a pass or a fail.")
        return "\n".join(L)

    def __str__(self):
        return self.report()

    def _rep_rows(self):
        est = list(dict.fromkeys(e for s in self.truths for e in self.truths[s]))
        extra_cols = []
        flat_rows = []
        for s, rows in self.rows.items():
            for i, r in enumerate(rows):
                d = {"scenario": s, "rep": i}
                for e in est:
                    for q, v in zip(("est", "lo", "hi", "p"), r.get(e, NAN4)):
                        d[f"{e}_{q}"] = v
                for k, v in r.items():
                    if k in est or k in ("ending", "failed"):
                        continue
                    items = v.items() if isinstance(v, dict) else [(None, v)]
                    for kk, vv in items:
                        col = k if kk is None else f"{k}_{kk}"
                        if isinstance(vv, (int, float, str, bool, np.integer, np.floating)):
                            d[col] = vv
                            if col not in extra_cols:
                                extra_cols.append(col)
                d["failed"] = ";".join(r["failed"])
                d["ending"] = r["ending"]
                flat_rows.append(d)
        cols = ["scenario", "rep"] + [f"{e}_{q}" for e in est for q in ("est", "lo", "hi", "p")] + extra_cols + ["failed", "ending"]
        return cols, flat_rows

    def to_csv(self, path, table="replications"):
        """Write a table to CSV.  table = "replications" (one row per data set: every estimate, every scalar extra,
        the ending), "estimands" or "plan".  The run record (seed, settings, criteria, versions, time) goes to
        <path without extension>_runinfo.json."""
        if table == "replications":
            cols, data = self._rep_rows()
        elif table == "estimands":
            data = self.estimand_table(); cols = list(data[0])
        elif table == "plan":
            data = self.plan_table(); cols = list(data[0])
        else:
            raise ValueError("table must be 'replications', 'estimands' or 'plan'")
        with open(path, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, restval="")
            w.writeheader(); w.writerows(data)
        with open(os.path.splitext(path)[0] + "_runinfo.json", "w", encoding="utf-8") as fh:
            json.dump(self.run_info, fh, indent=2, default=str)
        return path


# ---- sweep ----------------------------------------------------------------------------------------------
@dataclass
class Sweep:
    results: list        # [(params dict, Result)]

    def table(self):
        """One dict per grid point: the parameters, the target rate in each scenario with MCSE and verdict, whether
        both criteria are met, and the share of every ending in each scenario."""
        out = []
        for params, res in self.results:
            d = dict(params)
            d.update({k: v for k, v in res.verdicts().items() if k != "false"})   # the full list is in res.verdicts()
            for s, sh in res.shares().items():
                for e, p in sh.items():
                    d[f"{s}:{e}"] = p
            out.append(d)
        return out

    def report(self):
        L = []
        for d in self.table():
            ps = ", ".join(f"{k} = {d[k]}" for k in self.results[0][0])
            L.append(f"{ps}:  true {d['p_true']:.3f} ({d['mcse_true']:.3f}) {d['verdict_true']}  |  "
                     f"false {d['p_false']:.3f} ({d['mcse_false']:.3f}) {d['verdict_false']}"
                     + (f"  (highest: {d['false_scenario']})" if len(self.results[0][1].plan.false_scenarios) > 1 else ""))
        return "\n".join(L)

    def __str__(self):
        return self.report()

    def to_csv(self, path):
        """Write table() to CSV, and the parameters and run record of every grid point to <path without extension>_runinfo.json."""
        data = self.table()
        with open(path, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
        with open(os.path.splitext(path)[0] + "_runinfo.json", "w", encoding="utf-8") as fh:
            json.dump([dict(parameters=params, **res.run_info) for params, res in self.results], fh, indent=2, default=str)
        return path


def sweep(plan_factory: Callable[..., Plan], param_grid: Mapping[str, Sequence], n: int, R: int, seed: int,
          workers: int = 1, criteria: Criteria = Criteria(), progress: bool = False) -> Sweep:
    """Run plan_factory(**params) for every combination in param_grid (usually one assumption and its values).
    Every grid point uses the same seed, hence the same random streams: data sets with the same index differ
    between grid points only through the parameters (as in scale_plan_sensitivity.py)."""
    keys = list(param_grid)
    results = []
    for combo in itertools.product(*(param_grid[k] for k in keys)):
        params = dict(zip(keys, combo))
        res = run(plan_factory(**params), n=n, R=R, seed=seed, workers=workers, criteria=criteria)
        results.append((params, res))
        if progress:
            v = res.verdicts()
            print(f"{params}: true {v['p_true']:.3f} {v['verdict_true']}, false {v['p_false']:.3f} {v['verdict_false']}", flush=True)
    return Sweep(results)
