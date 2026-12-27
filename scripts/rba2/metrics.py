"""Metric helpers with explicit conventions (higher = better unless stated)."""
from __future__ import annotations
import numpy as np
from scipy.stats import rankdata


def auroc(y_true, score) -> float:
    """Mann-Whitney AUROC with average ties (0.5 for full ties). NaN if one class missing."""
    y = np.asarray(y_true).astype(bool)
    s = np.asarray(score, dtype=float)
    npos, nneg = int(y.sum()), int((~y).sum())
    if npos == 0 or nneg == 0:
        return float("nan")
    r = rankdata(s, method="average")
    return float((r[y].sum() - npos * (npos + 1) / 2) / (npos * nneg))


def average_precision(y_true, score) -> float:
    """Step-wise average precision (sklearn definition; ties grouped). Not trapezoidal AUPRC."""
    from sklearn.metrics import average_precision_score
    y = np.asarray(y_true).astype(int)
    if y.sum() == 0 or y.sum() == len(y):
        return float("nan")
    return float(average_precision_score(y, np.asarray(score, dtype=float)))


def signed(score, direction: int):
    """Orient scores so that larger = predicted perturbed. direction=+1 activation, -1 inhibition."""
    if direction not in (1, -1):
        raise ValueError("direction must be +1 or -1")
    return direction * np.asarray(score, dtype=float)


def scaled_rank(scores: dict, true_tf: str, direction: int = 1) -> float:
    """RBA2 TF-identification index S=(K-r)/(K-1): best 1, worst 0, random expectation 0.5.

    scores: candidate TF -> score (NaN candidates dropped). r = average-tie rank, best = 1.
    NaN when true_tf absent or K <= 1.
    """
    items = {k: float(v) for k, v in scores.items() if v is not None and not np.isnan(v)}
    if true_tf not in items or len(items) <= 1:
        return float("nan")
    keys = list(items)
    vals = np.array([items[k] for k in keys]) * direction
    r = rankdata(-vals, method="average")[keys.index(true_tf)]
    k = len(keys)
    return float((k - r) / (k - 1))


def delta(p_orig: float, p_int: float) -> float:
    """Δ = P(O,I) − P(intervention,I); positive = performance drop (P higher-better)."""
    return float(p_orig - p_int)
