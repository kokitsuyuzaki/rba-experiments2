"""Minimal hand-computed tests for the own-mRNA baseline (round 4 common rules).

Toy universe: 3 candidate TFs (A, B, C), 2 perturbations (kdA, oeB), 1 control column,
one unmeasured candidate (D) and one tie. Expected values computed by hand."""
import math
import numpy as np
import pandas as pd
from rba2 import selfmrna as sm

# genes x units: input statistic (e.g. logFC vs control)
EXPR = pd.DataFrame({"kdA": [-2.0, 0.1, 0.1], "oeB": [0.3, 1.5, 0.3], "ctrl": [0.0, 0.0, 0.0]},
                    index=["A", "B", "C"])
CANDS = ["A", "B", "C", "D"]


def test_matrix_keeps_unmeasured_as_nan():
    S = sm.own_score_matrix(EXPR, CANDS)
    assert list(S.index) == CANDS
    assert S.loc["D"].isna().all()          # not zero-filled
    assert S.loc["A", "kdA"] == -2.0


def test_rank_knockdown_lowest_is_first():
    S = sm.own_score_matrix(EXPR, CANDS)
    r = sm.rank_of_true(S["kdA"], "A", direction=-1)
    # measured K=3 (D dropped); A has the lowest value -> rank 1
    assert (r["rank"], r["k"], r["rel_rank"], r["scaled"]) == (1.0, 3, 0.0, 1.0)


def test_rank_tie_average_and_overexpression():
    S = sm.own_score_matrix(EXPR, CANDS)
    # oeB: B=1.5 highest -> rank 1 with direction +1
    assert sm.rank_of_true(S["oeB"], "B", direction=1)["rank"] == 1.0
    # in oeB, A and C tie at 0.3 -> ranks 2 and 3 averaged = 2.5 for either
    assert sm.rank_of_true(S["oeB"], "C", direction=1)["rank"] == 2.5
    # wrong direction puts B last
    assert sm.rank_of_true(S["oeB"], "B", direction=-1)["rank"] == 3.0


def test_absolute_direction_rule():
    S = sm.own_score_matrix(EXPR, CANDS)
    # |kdA|: A=2 largest -> rank 1 when the original ignores direction
    assert sm.rank_of_true(S["kdA"], "A", direction=0)["rank"] == 1.0


def test_unmeasured_true_tf_is_nan():
    S = sm.own_score_matrix(EXPR, CANDS)
    r = sm.rank_of_true(S["kdA"], "D", direction=-1)
    assert math.isnan(r["rank"]) and r["k"] == 3


def test_label_permutation_does_not_change_scores():
    truth = {"kdA": "A", "oeB": "B"}
    assert sm.label_permutation_invariant(lambda e, c: sm.own_score_matrix(e, c), EXPR, CANDS, truth)


def test_cell_auroc_handcomputed():
    # TF A knockdown: perturbed cells A expression [0, 1], control cells [2, 3, 1]
    vals = pd.Series([0, 1, 2, 3, 1], dtype=float)
    lab = pd.Series([1, 1, 0, 0, 0])
    # oriented = -expr; pairs (pert, ctrl): 0 vs 2,3,1 -> 3 wins; 1 vs 2,3 wins, vs 1 tie -> 2.5 ; total 5.5/6
    assert abs(sm.cell_auroc(vals, lab, direction=-1) - 5.5 / 6) < 1e-12


def test_random_scores_auroc_near_half():
    rng = np.random.default_rng(1)
    v = pd.Series(rng.normal(size=4000)); lab = pd.Series(rng.integers(0, 2, 4000))
    assert abs(sm.cell_auroc(v, lab, -1) - 0.5) < 0.03


def test_bootstrap_few_groups_no_interval():
    d = pd.Series([0.1, 0.2, 0.3]); g = pd.Series(["s1", "s1", "s2"])
    m, lo, hi, n = sm.paired_bootstrap(d, g)
    assert n == 2 and math.isnan(lo) and abs(m - 0.2) < 1e-12
