"""Varying one assumption: the effect in the high group, for plan A of the tutorial.  SIMULATED DATA ONLY."""
from dataclasses import replace
from functools import partial
from plancheck import sweep
from tutorial_listing import criteria, plan

def truths(scenario, effects):
    low, high = effects[scenario]
    return {"interaction": low - high, "low": low, "high": high}

def generate(rng, n, scenario, effects):
    low, high = effects[scenario]
    return [rng.normal(mean, 1, n) for mean in (0, low, 0, high)]

def plan_for(high):                                                   # a plan for each value of the assumption
    effects = {"only low": (0.5, 0.0), "varied": (0.5, high)}
    return replace(plan, scenarios={"true": "only low", "false": "varied"},
                   truths=partial(truths, effects=effects), generate=partial(generate, effects=effects))

if __name__ == "__main__":
    print(sweep(plan_for, {"high": [.05, .10, .20, .30, .40]}, n=256, R=1000, seed=1, criteria=criteria))
