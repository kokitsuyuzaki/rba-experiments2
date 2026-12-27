"""Common evaluation sets across methods, with confirmed/unknown exposure removal."""
from __future__ import annotations
from itertools import combinations


def common(sets: dict) -> set:
    """Intersection of the evaluation sets of all methods (dict method -> set)."""
    vals = list(sets.values())
    if not vals:
        return set()
    out = set(vals[0])
    for v in vals[1:]:
        out &= set(v)
    return out


def intersection_path(sets: dict, confirmed: set, unknown: set) -> dict:
    """Path 1 counts: eligible-scorable-by-all -> drop A-confirmed -> drop A-unknown too.

    Returns counts plus lower/upper of the independent common set:
    lower = all minus (confirmed ∪ unknown) [independence verified];
    upper = all minus confirmed [unknowns might be independent].
    """
    allc = common(sets)
    no_conf = allc - set(confirmed)
    no_unk = no_conf - set(unknown)
    return dict(all_methods=len(allc), minus_confirmed=len(no_conf),
                minus_confirmed_and_unknown=len(no_unk),
                independent_lower=len(no_unk), independent_upper=len(no_conf))


def pairwise(sets: dict) -> dict:
    return {(a, b): len(set(sets[a]) & set(sets[b])) for a, b in combinations(sorted(sets), 2)}


def leave_one_out(sets: dict) -> dict:
    return {m: len(common({k: v for k, v in sets.items() if k != m})) for m in sets}


def k_subset_sizes(sets: dict, k: int) -> list:
    return [len(common({m: sets[m] for m in combo})) for combo in combinations(sorted(sets), k)]


def common_metric(per_contrast: dict, sets: dict, agg=None):
    """Mean metric per method on the common set; NA (nan) when the common set is empty."""
    import math
    I = common(sets)
    out = {}
    for m in sets:
        if not I:
            out[m] = float("nan")
            continue
        vals = [per_contrast[m][c] for c in I]
        out[m] = (agg or (lambda v: sum(v) / len(v)))(vals)
    return out, I
