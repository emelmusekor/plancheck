"""plancheck: check a chained analysis plan by Monte Carlo simulation.

A simulation aid, not a new statistical method: it runs the plan you write on data you simulate, in a scenario where
the conclusion you hope for is true and one where it is false, and counts how often the plan ends in each conclusion.
"""
from .judge import Criteria, judge, mcse_rate, verdict
from .core import Plan, Result, Sweep, run, sweep

__version__ = "0.2.0"
__all__ = ["Plan", "Criteria", "run", "sweep", "Result", "Sweep", "judge", "verdict", "mcse_rate", "__version__"]
