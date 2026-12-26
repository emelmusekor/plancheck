"""Plan B of the tutorial: "no effect in the high group" needs a 95% interval inside +-0.20.  SIMULATED DATA ONLY."""
from dataclasses import replace
from plancheck import run
from tutorial_listing import criteria, plan

def conclude_b(row):
    diff, low, high = row["interaction"], row["low"], row["high"]     # (estimate, lower, upper, p)
    if diff[3] >= .05:
        return "no difference shown"
    if diff[0] > 0 and low[0] > 0 and low[3] < .05:
        if -.20 < high[1] and high[2] < .20:
            return "only the low group"
        if high[0] > 0 and high[3] < .05:
            return "both groups"
        return "high group unresolved"
    return "another pattern"

plan_b = replace(plan, conclude=conclude_b, endings=[*plan.endings, "high group unresolved"])

if __name__ == "__main__":
    print(run(plan_b, n=256, R=1000, seed=1, criteria=criteria))
