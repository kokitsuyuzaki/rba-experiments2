"""Reproduction judgements shared across studies (experiment_plan section 3)."""
from __future__ import annotations
import math

TOL_RERUN = 0.02  # absolute difference per contrast for official-code reruns


def abs_diff(author, rerun):
    """Absolute difference, or None when either value is missing (missing values are never treated as zero)."""
    if author is None or rerun is None:
        return None
    a, r = float(author), float(rerun)
    if math.isnan(a) or math.isnan(r):
        return None
    return abs(r - a)


def tolerance_class(author, rerun, tol: float = TOL_RERUN) -> str:
    """'within' if |rerun - author| <= tol (boundary included, rounded to 12 decimals), 'outside' otherwise,
    'not comparable' when either value is missing."""
    d = abs_diff(author, rerun)
    if d is None:
        return "not comparable"
    return "within" if round(d, 12) <= tol else "outside"
