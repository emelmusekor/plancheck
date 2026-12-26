# plancheck API reference (version 0.3.0)

Everything is imported from the top level: `from plancheck import Plan, Criteria, run, sweep, Result, Sweep, judge, verdict, mcse_rate`.

## `Plan(scenarios, generate, analyses, truths, conclude, endings, target, settings={})`

| Argument | Type | Meaning |
|---|---|---|
| `scenarios` | `{"true": str, "false": str or list of str}` | names of the scenario in which the target conclusion is true and of the one or more in which it is false |
| `generate` | `generate(rng, n, scenario) -> data` | simulates one data set; `rng` is a `numpy.random.Generator`; `data` can be any object |
| `analyses` | list of `f(data) -> dict` or `f(data, seed) -> dict` | run in order on every data set. A key that is an estimand name (a key of `truths`) maps to `(estimate, lower, upper, p)`, where `lower` and `upper` are the limits of a 95% interval (its coverage is judged against `Criteria.coverage`; keep other intervals as extras); any other key is an *extra* kept unchanged (a number, a dict such as `{k: BIC}`, ...). An analysis with a `seed` parameter receives an integer seed derived from the replication's stream. |
| `truths` | `truths(scenario) -> {estimand: float}` | true values; the keys are the estimand names |
| `conclude` | `conclude(row) -> str` | the plan's rule for its ending in one data set; must return a member of `endings` (otherwise `ValueError`) |
| `endings` | sequence of str | every possible ending, unique |
| `target` | str | the ending the study hopes to report; must be in `endings` |
| `settings` | dict | assumptions to store in the run record |

`row`, as passed to `conclude`, is a dict: every estimand tuple, every extra, and `row["failed"]`, a list with one text
`"name: error"` for every analysis that raised an exception in this data set. A failed analysis leaves its estimands at
`(nan, nan, nan, nan)` and its extras absent (use `row.get(...)`). Check `row["failed"]` first: a comparison with NaN is
False and raises no error, so the data set would otherwise get an ordinary ending. After `conclude`, `row["ending"]` holds the ending.

Parametrized plans are written as a factory, `make_plan(**params) -> Plan`, fixing parameters with `functools.partial`.

## `Criteria(...)`

Frozen dataclass; defaults are those of the template.

| Field | Default | Rule |
|---|---|---|
| `rel_bias` | .10 | non-null truth: \|mean bias / truth\| < rel_bias |
| `small_truth` | .05 | \|truth\| < small_truth counts as a null truth |
| `small_bias_sd` | .10 | null truth: \|mean bias\| / SD(estimates) < small_bias_sd |
| `coverage` | (.91, .98) | lo <= coverage <= hi |
| `power` | .80 | non-null truth: rejection rate >= power |
| `alpha` | .05 | p < alpha counts as a rejection; nominal Type I rate |
| `typeI_k` | 2.0 | null truth: \|rejection - alpha\| <= typeI_k * sqrt(alpha(1-alpha)/n) |
| `plan_true` | .80 | target share where it is true must be >= plan_true |
| `plan_false` | .05 | target share where it is false must be <= plan_false |
| `band` | 2.0 | width, in MCSE, of the 'undetermined' band of the plan-level verdicts |
| `max_failed` | .05 | a scenario with failed analyses in a larger share of its data sets gets the verdict 'withheld' |

## `run(plan, n, R, seed, workers=1, criteria=Criteria()) -> Result`

Simulates `R` data sets of size `n` in each scenario. Streams: `SeedSequence(seed).spawn(number of scenarios)` (true scenario first),
each spawned `R` times; data from `default_rng(child)`; analysis seed `int(child.generate_state(1)[0] % 2**31)`.
`workers > 1` uses a process pool; the result is identical to `workers = 1`.

## `Result`

| Member | Returns |
|---|---|
| `rows` | `{scenario: [row, ...]}`, R rows each |
| `truths` | `{scenario: {estimand: value}}` |
| `run_info` | dict: seed, R, n, workers, scenarios, target, settings, criteria, versions of Python/plancheck/numpy/scipy/scikit-learn, start time, elapsed seconds |
| `estimand_table()` | list of dicts, one per scenario x estimand: `truth, mean_est, bias, bias_mcse, coverage, cov_mcse, rej, rej_mcse, n, n_failed, bias_ok, cov_ok, rate_ok, small, rate_kind` |
| `shares()` | `{scenario: {ending: share}}` (denominator R) |
| `plan_table()` | list of dicts, one per ending: `ending, is_target, share_<scenario>, mcse_<scenario>` |
| `verdicts()` | dict: `target, p_true, mcse_true, verdict_true, p_false, mcse_false, verdict_false, false_scenario, false, acceptable`; `false` lists `scenario, p, mcse, verdict` for every false scenario, the four fields before it repeat the one with the highest rate, and `acceptable` needs all 'met' |
| `failed_share()` | `{scenario: share of data sets in which an analysis raised an exception or an estimand is not finite}` |
| `tabulate(fn)` | `{scenario: {value: (share, mcse)}}` of `fn(row)` |
| `report()` / `str(result)` | the printed tables |
| `to_csv(path, table="replications")` | writes `"replications"` (one row per data set: estimates, scalar extras, dict extras flattened as `name_key`, failed analyses, ending), `"estimands"` or `"plan"`; and `<path>_runinfo.json` |

## `sweep(plan_factory, param_grid, n, R, seed, workers=1, criteria=Criteria(), progress=False) -> Sweep`

Runs `plan_factory(**params)` for every combination of `param_grid` (`{name: [values]}`), each with the same seed and so
the same random streams. `Sweep.results` is `[(params, Result)]`; `Sweep.table()` gives one dict per grid point (the
parameters, the `verdicts()` fields except the list `false`, and `"<scenario>:<ending>"` shares); `Sweep.report()` / `str(sweep)` prints one line per grid point with the rate in the true
scenario and the highest rate among the false ones; `Sweep.to_csv(path)` writes `table()`, and the parameters and run record of
every grid point to `<path>_runinfo.json`. A complete example is `examples/tutorial_sweep.py`.

## Judging functions

- `mcse_rate(x) -> (p, sqrt(p(1-p)/len(x)))` for a boolean array.
- `judge(est, lo, hi, p, truth, criteria=Criteria()) -> dict`: the per-estimand rules above; non-finite rows are dropped and counted (`n_failed`).
- `verdict(p, thr, n, kind, band=2.0) -> "met" | "undetermined" | "not met"`: `kind="min"` (p must reach thr) or `"max"` (p must not exceed thr); MCSE `sqrt(max(p(1-p), thr(1-thr))/n)`; `|p - thr| <= band * MCSE` is undetermined.

## Differences from `plan_check_template.py`

The judging rules are copied; the tests compare `judge` and `verdict` with a verbatim copy of the template's functions
on random inputs. The differences are:

1. The significance level of the rejection rate and of the Type I band is `Criteria.alpha` (template: fixed .05), and
   the width of the undetermined band is `Criteria.band` (template: fixed 2). The defaults give identical results.
2. Every analysis is guarded against exceptions (the template guards only the chained analysis); a failure is recorded
   in `row["failed"]`.
3. `judge` also returns `n_failed`, and returns NaN statistics with all flags False when no replication is usable
   (the template would fail).
4. The template's class-number criteria (`k_correct`, `false_class`) and its study-specific decision rules are not built
   in; compute them with `Result.tabulate` (see `examples/toy_mixture.py`).
5. The template judges the estimands named in the true scenario's `truths`; plancheck judges each scenario's own keys.
6. The template has one false scenario; plancheck takes one or more. With one, the random streams and results are the same.
7. plancheck withholds the verdict of a scenario in which too many analyses failed (since 0.3.0).
