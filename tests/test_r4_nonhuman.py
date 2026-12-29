"""Tests for scripts/r4/nonhuman (Ma & Brent re-evaluation helpers)."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

P = Path(__file__).resolve().parents[1] / "scripts/r4/nonhuman/mabrent.py"
spec = importlib.util.spec_from_file_location("mabrent", P)
mb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mb)


def test_rank_pct_matches_hand_computation():
    # 3 TFs x 2 samples; TF "a" perturbed (KO, expect low) in sample "a"
    std = np.array([[-2.0, 0.0], [0.5, 0.1], [1.0, -0.1]])
    expv = mb.expectation(["a", "b", "c"], ["a", "WT"], 0)
    r = mb.rank_pcts(std, expv, ["a", "b", "c"], ["a", "WT"])
    # sample a, KO: values *-1 = [2,-0.5,-1]; "a" is the top -> percentileofscore(kind='rank') = 100
    assert r.rank_pct.tolist() == [100.0]


def test_directed_uses_wt_column():
    vals = np.array([[0.2, 1.0], [5.0, 1.0]])
    expv = np.array([[0, 1], [2, 1]], dtype=float)
    d = mb.directed(vals, expv, ["a", "b"])
    assert d.correct.tolist() == [True, True]


def test_own_matrix_keeps_nan_for_unmeasured():
    expr = pd.DataFrame({"s1": [1.0, 2.0]}, index=["a", "b"])
    m = mb.own_matrix(expr, ["a", "z"])
    assert m.loc["a", "s1"] == 1.0 and np.isnan(m.loc["z", "s1"])


@pytest.mark.skipif(not (mb.SRC / "Paper_Inputs").exists(), reason="author files not downloaded")
def test_readme_example_reproduced():
    samples = mb.read_list(mb.SRC / "Paper_Inputs/sample_labels.csv")
    tfs = mb.read_list(mb.SRC / "Paper_Inputs/S5_TF_labels.csv")
    tfa = np.genfromtxt(mb.tfa_file("S5"), delimiter=",")
    expv = mb.expectation(tfs, samples, 2)
    r = mb.rank_pcts(mb.zscore_rows(tfa, log=True), expv, tfs, samples)
    assert np.median(r.rank_pct) == pytest.approx(86.0)
    assert mb.directed(tfa, expv, tfs).correct.mean() == pytest.approx(0.66)
