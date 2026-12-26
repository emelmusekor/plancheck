"""The code printed in the tutorial, complete and runnable.  SIMULATED DATA ONLY."""
import numpy as np
from scipy import stats
from plancheck import Criteria, Plan, run

# 1. The scenarios: program effect in the low and in the high group (SD units)
EFFECTS = {"only low": (0.5, 0.0),                                    # the claim is true
           "none": (0.0, 0.0), "same": (0.5, 0.5),                    # the claim is false ...
           "smaller": (0.5, 0.2), "harm": (0.5, -0.2),
           "only high": (0.0, 0.5)}                                   # ... in five ways

def truths(scenario):
    low, high = EFFECTS[scenario]
    return {"interaction": low - high, "low": low, "high": high}

# 2. The data: four cells of n (low control, low program, high control, high program)
def generate(rng, n, scenario):
    low, high = EFFECTS[scenario]
    return [rng.normal(mean, 1, n) for mean in (0, low, 0, high)]

# 3. The analysis: one linear model with four cell means, three contrasts
CONTRASTS = {"interaction": (-1, 1, 1, -1), "low": (-1, 1, 0, 0), "high": (0, 0, -1, 1)}

def model(cells):
    cells = [c[np.isfinite(c)] for c in cells]                        # drop missing scores
    n, m = np.array([len(c) for c in cells]), np.array([c.mean() for c in cells])
    df = n.sum() - 4
    s2 = sum(((c - c.mean()) ** 2).sum() for c in cells) / df         # pooled error variance
    out = {}
    for name, w in CONTRASTS.items():
        est, se = np.dot(w, m), np.sqrt(s2 * np.sum(np.square(w) / n))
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

plan = Plan(scenarios={"true": "only low", "false": ["none", "same", "smaller", "harm", "only high"]},
            truths=truths, generate=generate, analyses=[model], conclude=conclude,
            endings=["only the low group", "both groups", "no difference shown", "another pattern"],
            target="only the low group")

criteria = Criteria(plan_true=.80, plan_false=.05)                    # the conclusion rates that are acceptable

if __name__ == "__main__":
    print(run(plan, n=256, R=1000, seed=1, criteria=criteria))
