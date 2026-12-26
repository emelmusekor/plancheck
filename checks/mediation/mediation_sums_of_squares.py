"""An independent program for the example on full mediation (examples/mediation_claim.py), written without plancheck.  SIMULATED DATA ONLY.
Coefficients and tests come from sums of squares and products, the data from another random number generator.  For the scenarios with a
direct effect of 0.1, the share of data sets in which it is not significant is also computed from the noncentral t distribution.
    python checks/mediation/mediation_sums_of_squares.py"""
import numpy as np
from scipy import stats

rng = np.random.Generator(np.random.Philox(77))


def not_significant(c, n):
    """Averaged over the distribution of the sum of squares of X given M (chi square with n - 2 degrees of freedom)."""
    df, q = n - 3, (np.arange(2000) + .5) / 2000
    crit, delta = stats.t.ppf(.975, df), c * np.sqrt(stats.chi2.ppf(q, n - 2) * (1 - .16 / 1.16))
    return np.mean(stats.nct.cdf(crit, df, delta) - stats.nct.cdf(-crit, df, delta))


def simulate(n, a, b, c, u, R, block=2000):
    full = partial = 0
    for _ in range(R // block):
        x, cause, e1, e2 = (rng.standard_normal((block, n)) for _ in range(4))
        m = a * x + u * cause + e1
        y = c * x + b * m + u * cause + e2
        x, m, y = (v - v.mean(1, keepdims=True) for v in (x, m, y))
        xx, mm, yy, xm, xy, my = ((p * q).sum(1) for p, q in ((x, x), (m, m), (y, y), (x, m), (x, y), (m, y)))
        t_a = (xm / xx) / np.sqrt((mm - xm ** 2 / xx) / (n - 2) / xx)
        det = xx * mm - xm ** 2
        est_c, est_b = (mm * xy - xm * my) / det, (xx * my - xm * xy) / det
        s2 = (yy - est_c * xy - est_b * my) / (n - 3)
        t_c, t_b = est_c / np.sqrt(s2 * mm / det), est_b / np.sqrt(s2 * xx / det)
        shown = (abs(t_a) > stats.t.ppf(.975, n - 2)) & (abs(t_b) > stats.t.ppf(.975, n - 3))
        direct = abs(t_c) > stats.t.ppf(.975, n - 3)
        full += (shown & ~direct).sum()
        partial += (shown & direct).sum()
    return full / R, partial / R


if __name__ == "__main__":
    for n in (200, 1600):
        print(f"N = {n}, direct effect of 0.1 not significant, noncentral t: {not_significant(.1, n):.4f}")
    for name, p in {"full mediation": (.4, .4, 0, 0), "direct effect of 0.1": (.4, .4, .1, 0), "direct effect of -0.1": (.4, .4, -.1, 0),
                    "common cause of M and Y": (.4, 0, 0, .6)}.items():
        print("N = 200, R = 60,000, {}: full mediation {:.4f}, partial mediation {:.4f}".format(name, *simulate(200, *p, 60000)), flush=True)
