"""Judging rules on hand-made inputs with known answers, and equality with the template's own code."""
import math

import numpy as np
import pytest

from plancheck import Criteria, judge, mcse_rate, verdict


# --- verbatim copy of plan_check_template.py (CRIT, mcse_rate, judge, verdict) as the reference -----------------
CRIT = dict(rel_bias=0.10, small_truth=0.05, small_bias_sd=0.10, cov_lo=0.91, cov_hi=0.98,
            power=0.80, typeI=0.05, typeI_k=2.0, k_correct=0.80, false_class=0.05, plan_true=0.80, plan_false=0.05)

def t_mcse_rate(x):
    x = np.asarray(x, float); p = x.mean()
    return p, np.sqrt(p * (1 - p) / len(x))

def t_judge(est, lo, hi, pval, truth):
    ok = np.isfinite(est) & np.isfinite(lo) & np.isfinite(hi) & np.isfinite(pval)
    est, lo, hi, pval = est[ok], lo[ok], hi[ok], pval[ok]
    n = len(est); b = est - truth; sd = est.std(ddof=1)
    cov, cov_se = t_mcse_rate((lo <= truth) & (truth <= hi))
    rej, rej_se = t_mcse_rate(pval < 0.05)
    small = abs(truth) < CRIT["small_truth"]
    stat = abs(b.mean()) / sd if small else b.mean() / truth
    bias_ok = abs(stat) < (CRIT["small_bias_sd"] if small else CRIT["rel_bias"])
    cov_ok = CRIT["cov_lo"] <= cov <= CRIT["cov_hi"]
    if small:
        rate_ok = abs(rej - CRIT["typeI"]) <= CRIT["typeI_k"] * np.sqrt(0.05 * 0.95 / n)
    else:
        rate_ok = rej >= CRIT["power"]
    return dict(n=n, truth=truth, mean_est=est.mean(), bias=b.mean(), bias_mcse=b.std(ddof=1) / np.sqrt(n),
                coverage=cov, cov_mcse=cov_se, rej=rej, rej_mcse=rej_se,
                bias_ok=bias_ok, cov_ok=cov_ok, rate_ok=rate_ok, small=small)

def t_verdict(p, thr, n, kind):
    se = np.sqrt(max(p * (1 - p), thr * (1 - thr)) / n)
    if abs(p - thr) <= 2 * se:
        return "undetermined"
    return "met" if (p >= thr if kind == "min" else p <= thr) else "not met"
# -------------------------------------------------------------------------------------------------------------


def test_mcse_formula():
    p, se = mcse_rate([1, 1, 0, 0])
    assert p == 0.5 and se == pytest.approx(0.25)
    p, se = mcse_rate([True] * 80 + [False] * 20)
    assert p == pytest.approx(0.8) and se == pytest.approx(math.sqrt(0.8 * 0.2 / 100))
    assert mcse_rate([1, 1, 1])[1] == 0.0


@pytest.mark.parametrize("p,thr,n,kind,expected", [
    (0.80, 0.80, 200, "min", "undetermined"),       # on the threshold
    (0.90, 0.80, 1000, "min", "met"),               # floor thr(1-thr)=.16 > .09: 2 MCSE = .0253 < .10
    (0.78, 0.80, 10000, "min", "not met"),          # 2 MCSE = .0083 < .02
    (0.0, 0.05, 100, "max", "met"),                 # floor keeps MCSE > 0: 2 MCSE = .0436 < .05
    (0.0, 0.05, 50, "max", "undetermined"),         # 2 MCSE = .0616 > .05
    (0.61, 0.5, 100, "min", "met"),                 # 2 MCSE = .0975 (p(1-p) = .2379 < .25 -> floor .25 -> .10); .11 > .10
    (0.61, 0.5, 100, "max", "not met"),
    (0.45, 0.5, 100, "max", "undetermined"),
])
def test_verdict_known(p, thr, n, kind, expected):
    assert verdict(p, thr, n, kind) == expected


def test_verdict_boundary_is_undetermined():
    # thr = .5, n = 100: MCSE floor = .05, band = .10; a distance of exactly 2 MCSE is 'undetermined' (<=)
    se = math.sqrt(0.25 / 100)
    assert verdict(0.5 + 2 * se, 0.5, 100, "min") == "undetermined"
    assert verdict(0.5 + 2 * se + 1e-9, 0.5, 100, "min") == "met"
    assert verdict(0.5 - 2 * se - 1e-9, 0.5, 100, "max") == "met"
    assert verdict(0.5, 0.5, 100, "max", band=0) == "undetermined"
    with pytest.raises(ValueError):
        verdict(0.5, 0.5, 100, "both")


def test_verdict_equals_template():
    rng = np.random.default_rng(0)
    for _ in range(5000):
        p, thr, n = rng.integers(0, 101) / 100, rng.choice([.05, .5, .8, .9]), int(rng.integers(10, 2000))
        kind = rng.choice(["min", "max"])
        assert verdict(p, thr, n, kind) == t_verdict(p, thr, n, kind)


def _ci_rows(truth, n, n_cover, bias=0.0, n_reject=0):
    est = truth + bias + np.linspace(-0.01, 0.01, n)
    lo, hi = est - 1.0, est + 1.0
    lo[n_cover:] = truth + 5; hi[n_cover:] = truth + 6           # these intervals miss the truth
    p = np.full(n, 0.5); p[:n_reject] = 0.001
    return est, lo, hi, p


def test_judge_known_nonnull():
    j = judge(*_ci_rows(1.0, 100, 95, bias=0.05, n_reject=85), 1.0)
    assert j["bias"] == pytest.approx(0.05) and j["bias_ok"]           # relative bias .05 < .10
    assert j["coverage"] == pytest.approx(0.95) and j["cov_ok"]
    assert j["rej"] == pytest.approx(0.85) and j["rate_ok"] and not j["small"]
    j = judge(*_ci_rows(1.0, 100, 90, bias=0.2, n_reject=70), 1.0)
    assert not j["bias_ok"] and not j["cov_ok"] and not j["rate_ok"]    # .20 bias, .90 coverage, .70 power
    j = judge(*_ci_rows(1.0, 100, 99, n_reject=80), 1.0)
    assert not j["cov_ok"] and j["rate_ok"]                              # .99 > .98; power exactly .80 passes


def test_judge_known_null():
    j = judge(*_ci_rows(0.0, 100, 95, n_reject=5), 0.0)
    assert j["small"] and j["bias_ok"] and j["rate_ok"]                  # Type I .05
    j = judge(*_ci_rows(0.0, 100, 95, n_reject=12), 0.0)
    assert not j["rate_ok"]                                              # |.12-.05| = .07 > 2*sqrt(.0475/100) = .0436
    j = judge(*_ci_rows(0.0, 100, 95, n_reject=9), 0.0)
    assert j["rate_ok"]                                                  # .04 < .0436
    j = judge(*_ci_rows(0.0, 100, 95, bias=0.01), 0.0)                   # |bias|/SD large: SD of estimates is ~.006
    assert not j["bias_ok"]


def test_judge_drops_and_counts_failed():
    est, lo, hi, p = _ci_rows(1.0, 100, 95, n_reject=90)
    est[:3] = np.nan; p[5] = np.inf
    j = judge(est, lo, hi, p, 1.0)
    assert j["n"] == 96 and j["n_failed"] == 4


def test_judge_equals_template():
    rng = np.random.default_rng(1)
    for truth in (0.0, 0.03, 0.3, -0.5, 1.0):
        for _ in range(50):
            n = int(rng.integers(20, 300))
            est = truth + rng.normal(rng.normal(0, .1), rng.uniform(.05, .5), n)
            w = rng.uniform(.1, 1, n); lo, hi = est - w, est + w
            p = rng.uniform(0, 1, n) ** rng.uniform(.3, 3)
            est[rng.random(n) < .05] = np.nan
            a, b = judge(est, lo, hi, p, truth), t_judge(est, lo, hi, p, truth)
            for k, v in b.items():
                assert a[k] == pytest.approx(v, nan_ok=True), k


def test_criteria_change_thresholds():
    rows = _ci_rows(1.0, 100, 95, bias=0.05, n_reject=85)
    assert not judge(*rows, 1.0, Criteria(rel_bias=0.04))["bias_ok"]
    assert not judge(*rows, 1.0, Criteria(power=0.9))["rate_ok"]
    assert not judge(*rows, 1.0, Criteria(coverage=(0.96, 0.99)))["cov_ok"]
