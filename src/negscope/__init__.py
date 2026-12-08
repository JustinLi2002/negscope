"""negscope: which model comparisons does a negative-eligibility rule leave open?

For two models scored on the same candidates, negscope computes the excluded share
W, the eligible-region difference Delta_O, the identification interval for the
target difference, the break-even regional difference c*, the within-O scale h
and, when excluded negatives are scored, Delta_U, Delta_target, c and the
outcome labels of the accompanying paper. AUROC is pooled over a fixed positive
set; per-query metrics are outside its scope.
"""
from .analysis import Result, compare
from .core import Comparison, InputError

__version__ = "0.1.0"
__all__ = ["compare", "Comparison", "Result", "InputError", "__version__"]
