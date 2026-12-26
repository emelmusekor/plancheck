"""The code printed in the tutorial, complete and runnable.  SIMULATED DATA ONLY."""
import numpy as np
from scipy import stats
from plancheck import Plan, run

# 1. The scenarios: program effect in the low and in the high group (SD units)
EFFECTS = {"only low": (0.5, 0.0),                                    # the claim is true
           "none": (0.0, 0.0), "same": (0.5, 0.5),                    # the claim is false ...
           "smaller": (0.5, 0.2), "only high": (0.0, 0.5)}            # ... in four ways

def truths(scenario):
    low, high = EFFECTS[scenario]
    return {"interaction": low - high, "low": low, "high": high}

# 2. The data: four cells of n (low control, low program, high control, high program)
def generate(rng, n, scenario):
    low, high = EFFECTS[scenario]
    return [rng.normal(mean, 1, n) for mean in (0, low, 0, high)]

# 3. The analysis: one linear model, three contrasts of the cell means
def model(cells):
    n, m = len(cells[0]), [c.mean() for c in cells]
    df, s2 = 4 * n - 4, np.mean([c.var(ddof=1) for c in cells])
    low, high = m[1] - m[0], m[3] - m[2]
    out = {}
    for name, est, k in (("interaction", low - high, 4), ("low", low, 2), ("high", high, 2)):
        se = np.sqrt(s2 * k / n)
        half = stats.t.ppf(.975, df) * se
        out[name] = (est, est - half, est + half, 2 * stats.t.sf(abs(est / se), df))
    return out

# 4. The conclusion: what the article would say, given one data set
def conclude(row):
    diff, low, high = row["interaction"], row["low"], row["high"]     # (estimate, lower, upper, p)
    if diff[3] >= .05:
        return "no difference shown"
    if diff[0] > 0 and low[0] > 0 and low[3] < .05:
        if high[3] >= .05:
            return "only the low group"
        if high[0] > 0:
            return "both groups"
    return "another pattern"

plan = Plan(scenarios={"true": "only low", "false": ["none", "same", "smaller", "only high"]},
            truths=truths, generate=generate, analyses=[model], conclude=conclude,
            endings=["only the low group", "both groups", "no difference shown", "another pattern"],
            target="only the low group")

if __name__ == "__main__":
    print(run(plan, n=256, R=1000, seed=1))
