"""Exposure (information-route) bounds. Unknown is never counted as zero."""
from __future__ import annotations
import math
from collections import Counter

STATES = ("confirmed", "refuted", "unknown", "not_applicable", "structural_zero")


def bounds(c: int, u: int, n: int) -> dict:
    """Identification interval for a proportion with c confirmed, u unknown out of n.

    lower = c/n, upper = (c+u)/n, tracked = (n-u)/n. n == 0 -> all NA.
    point estimate only when u == 0.
    """
    if n < 0 or c < 0 or u < 0 or c + u > n:
        raise ValueError("require 0 <= c, u and c+u <= n")
    if n == 0:
        nan = float("nan")
        return dict(n=0, confirmed=c, unknown=u, lower=nan, upper=nan, tracked=nan, point=nan)
    point = c / n if u == 0 else float("nan")
    return dict(n=n, confirmed=c, unknown=u, lower=c / n, upper=(c + u) / n,
                tracked=(n - u) / n, point=point)


def bounds_from_states(states) -> dict:
    """states: iterable of STATES for the N evaluation units of a fixed set.

    not_applicable units are excluded from N (they are outside the route);
    structural_zero and refuted count as non-exposed, unknown as unknown.
    """
    cnt = Counter(states)
    bad = set(cnt) - set(STATES)
    if bad:
        raise ValueError(f"unknown states: {bad}")
    n = sum(v for k, v in cnt.items() if k != "not_applicable")
    out = bounds(cnt["confirmed"], cnt["unknown"], n)
    out.update(refuted=cnt["refuted"], structural_zero=cnt["structural_zero"],
               not_applicable=cnt["not_applicable"])
    return out


def is_na(x) -> bool:
    return x is None or (isinstance(x, float) and math.isnan(x))
