"""Own-mRNA baseline: common helpers for round 4 (and checks for earlier rounds).

Conventions
- A score matrix is built for ALL candidate TFs (rows) x evaluation units (columns: samples,
  experiments or cells) from the expression input alone. Labels are never used to build it.
- Unmeasured candidates stay NaN (never zero-filled); callers report how many were dropped.
- `direction`: +1 when a larger own value means "more perturbed" (activation / overexpression),
  -1 when a smaller own value means "more perturbed" (knockdown / knockout / CRISPRi),
  0 when the original evaluation ignores direction (absolute value is used).
- Ranks: 1 = best (most perturbed-looking); ties get the average rank.
- Differences are reported so that positive = the original method did better:
  higher-better metrics: method - own; ranks: own_rank - method_rank.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from rba2.metrics import auroc


def own_score_matrix(expr: pd.DataFrame, candidates, gene_of=None) -> pd.DataFrame:
    """expr: genes x units (input statistic the methods receive). Returns candidates x units.

    gene_of: optional mapping candidate -> gene symbol (default: identity).
    Candidates whose gene is absent are kept as all-NaN rows (not zero).
    """
    rows = {}
    for c in candidates:
        g = gene_of.get(c, c) if gene_of else c
        rows[c] = expr.loc[g].astype(float) if g in expr.index else pd.Series(np.nan, index=expr.columns)
    return pd.DataFrame(rows).T.reindex(columns=expr.columns)


def oriented(scores, direction: int):
    s = np.asarray(scores, dtype=float)
    if direction == 0:
        return np.abs(s)
    if direction not in (1, -1):
        raise ValueError("direction must be +1, -1 or 0")
    return direction * s


def rank_of_true(score: pd.Series, true_tf: str, direction: int) -> dict:
    """Rank of the perturbed TF among measured candidates in one unit.

    Returns dict(rank, k, rel_rank=(rank-1)/(k-1) [0 best], scaled=(k-rank)/(k-1) [1 best]).
    NaN fields when the true TF is unmeasured or k <= 1.
    """
    s = score.dropna()
    out = dict(rank=np.nan, k=len(s), rel_rank=np.nan, scaled=np.nan)
    if true_tf not in s.index or len(s) <= 1:
        return out
    v = oriented(s.values, direction)
    r = rankdata(-v, method="average")[list(s.index).index(true_tf)]
    k = len(s)
    out.update(rank=float(r), rel_rank=float((r - 1) / (k - 1)), scaled=float((k - r) / (k - 1)))
    return out


def ranks_table(scores: pd.DataFrame, truth: dict, directions: dict) -> pd.DataFrame:
    """scores: candidates x units; truth: unit -> true TF; directions: unit -> +1/-1/0."""
    recs = []
    for u, tf in truth.items():
        r = rank_of_true(scores[u], tf, directions[u])
        recs.append(dict(unit=u, true_tf=tf, direction=directions[u], **r))
    return pd.DataFrame(recs)


def cell_auroc(values: pd.Series, is_perturbed: pd.Series, direction: int) -> float:
    """Cell discrimination for one TF: perturbed vs control cells, oriented own expression."""
    m = values.notna() & is_perturbed.notna()
    return auroc(is_perturbed[m].astype(bool).values, oriented(values[m].values, direction))


def label_permutation_invariant(build, expr, candidates, truth: dict, n_perm: int = 5, seed: int = 0) -> bool:
    """Check that the score matrix does not change when the true-TF labels are permuted.

    build(expr, candidates) must return the score matrix; truth is shuffled and passed nowhere,
    so the test guards against implementations that read labels (call build with labels if the
    caller's builder accepts them via closure)."""
    base = build(expr, candidates)
    rng = np.random.default_rng(seed)
    keys = list(truth)
    for _ in range(n_perm):
        perm = dict(zip(keys, rng.permutation([truth[k] for k in keys])))
        alt = build(expr, candidates) if build.__code__.co_argcount == 2 else build(expr, candidates, perm)
        if not base.equals(alt):
            return False
    return True


def paired_bootstrap(diff_by_unit: pd.Series, groups: pd.Series, B: int = 2000, seed: int = 20261228):
    """Percentile CI of the mean difference, resampling groups (e.g. source studies) with replacement.

    Returns (mean, lo, hi, n_groups). With fewer than 5 groups returns NaN bounds (report units instead).
    """
    d = pd.DataFrame(dict(d=diff_by_unit, g=groups)).dropna()
    gs = d.g.unique()
    mean = float(d.d.mean())
    if len(gs) < 5:
        return mean, np.nan, np.nan, len(gs)
    rng = np.random.default_rng(seed)
    idx = {g: d.index[d.g == g] for g in gs}
    bs = []
    for _ in range(B):
        pick = rng.choice(gs, len(gs))
        bs.append(d.loc[np.concatenate([idx[g] for g in pick]), "d"].mean())
    return mean, float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)), len(gs)
