"""Judging rules, copied from plan_check_template.py (functions mcse_rate, judge, verdict, judge_plan).

The only changes: the thresholds come from a Criteria object instead of a module-level CRIT dict, and the
significance level used for "rejected" and for the Type I band is Criteria.alpha (the template writes 0.05;
the default alpha is 0.05, so the default results are identical).
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np


@dataclass(frozen=True)
class Criteria:
    """Thresholds, written down before the full run.

    Single estimands (as in the template, after Muthen & Muthen, 2002):
      rel_bias      |mean bias / truth| must be below this when |truth| >= small_truth
      small_truth   a truth smaller than this in absolute value counts as "null"
      small_bias_sd for a null truth: |mean bias| / SD of the estimates must be below this
      coverage      (lo, hi): the CI coverage must lie in [lo, hi]
      power         rejection rate needed for a non-null estimand
      alpha         significance level of every test, and the nominal Type I rate
      typeI_k       for a null estimand: |rejection - alpha| <= typeI_k * sqrt(alpha(1-alpha)/n)
    Plan level (conventions, judged three ways):
      plan_true     the target ending must be reached in at least this share where it is true
      plan_false    ... and in at most this share where it is false
      band          a rate within band * MCSE of its threshold is 'undetermined' (template: 2)
      max_failed    a scenario in which a larger share of the data sets has a failed analysis (an exception, or an estimand
                    that is not finite) gets no verdict: 'withheld'
    """
    rel_bias: float = 0.10
    small_truth: float = 0.05
    small_bias_sd: float = 0.10
    coverage: tuple = (0.91, 0.98)
    power: float = 0.80
    alpha: float = 0.05
    typeI_k: float = 2.0
    plan_true: float = 0.80
    plan_false: float = 0.05
    band: float = 2.0
    max_failed: float = 0.05

    def as_dict(self):
        return asdict(self)


def mcse_rate(x):
    """Share of True in x and its Monte Carlo standard error sqrt(p(1-p)/n)."""
    x = np.asarray(x, float)
    p = x.mean()
    return p, np.sqrt(p * (1 - p) / len(x))


def judge(est, lo, hi, pval, truth, crit: Criteria = Criteria()):
    """Bias, coverage and rejection of one estimand over the replications, with MCSEs and pass/fail flags.
    Replications with a non-finite estimate, bound or p value are dropped; their number is returned as n_failed."""
    est, lo, hi, pval = (np.asarray(v, float) for v in (est, lo, hi, pval))
    ok = np.isfinite(est) & np.isfinite(lo) & np.isfinite(hi) & np.isfinite(pval)
    n_failed = int((~ok).sum())
    est, lo, hi, pval = est[ok], lo[ok], hi[ok], pval[ok]
    n = len(est)
    b = est - truth
    sd = est.std(ddof=1) if n > 1 else np.nan
    if n == 0:
        nan = float("nan")
        return dict(n=0, n_failed=n_failed, truth=truth, mean_est=nan, bias=nan, bias_mcse=nan, coverage=nan,
                    cov_mcse=nan, rej=nan, rej_mcse=nan, bias_ok=False, cov_ok=False, rate_ok=False,
                    small=abs(truth) < crit.small_truth)
    cov, cov_se = mcse_rate((lo <= truth) & (truth <= hi))
    rej, rej_se = mcse_rate(pval < crit.alpha)
    small = abs(truth) < crit.small_truth
    stat = abs(b.mean()) / sd if small else b.mean() / truth
    bias_ok = bool(abs(stat) < (crit.small_bias_sd if small else crit.rel_bias))
    cov_ok = bool(crit.coverage[0] <= cov <= crit.coverage[1])
    if small:   # null effect: Type I error should be alpha +- typeI_k MCSE
        rate_ok = bool(abs(rej - crit.alpha) <= crit.typeI_k * np.sqrt(crit.alpha * (1 - crit.alpha) / n))
    else:       # non-null effect: power
        rate_ok = bool(rej >= crit.power)
    return dict(n=n, n_failed=n_failed, truth=truth, mean_est=float(est.mean()), bias=float(b.mean()),
                bias_mcse=float(b.std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan"),
                coverage=float(cov), cov_mcse=float(cov_se), rej=float(rej), rej_mcse=float(rej_se),
                bias_ok=bias_ok, cov_ok=cov_ok, rate_ok=rate_ok, small=bool(small))


def verdict(p, thr, n, kind, band=2.0):
    """Three-way verdict on a rate p against a threshold thr: 'met', 'undetermined' or 'not met'.

    kind = "min": the rate must reach thr; kind = "max": it must not exceed thr.  The MCSE is sqrt(p(1-p)/n),
    with p(1-p) not allowed to fall below thr(1-thr), so a rate of 0 or 1 does not get a zero MCSE.
    A rate within band (default 2) MCSE of the threshold is 'undetermined'."""
    if kind not in ("min", "max"):
        raise ValueError("kind must be 'min' or 'max'")
    se = np.sqrt(max(p * (1 - p), thr * (1 - thr)) / n)
    if abs(p - thr) <= band * se:
        return "undetermined"
    return "met" if (p >= thr if kind == "min" else p <= thr) else "not met"
