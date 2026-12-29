"""Round-4 checks for c017 / bartweb / trapt result tables (sign convention, classes, required columns)."""
import os

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
COLS = ["candidate_id", "paper", "figure_panel", "panel_role", "task", "metric", "eval_unit", "n_units", "method", "method_value",
        "own_value", "diff", "ci_lo", "ci_hi", "resample_unit", "n_resample_units", "comparison_class", "run_type", "repro_status",
        "n_original", "n_pair_common", "n_all_common", "notes"]


@pytest.mark.parametrize("cid", ["c017", "bartweb", "trapt"])
def test_selfmrna_table(cid):
    p = os.path.join(ROOT, "results", "tables", f"r4_{cid}_selfmrna.tsv")
    if not os.path.exists(p):
        pytest.skip("table not built")
    t = pd.read_csv(p, sep="\t")
    assert list(t.columns) == COLS
    assert set(t.comparison_class) == {"different_input"}
    assert (t.notes.str.contains("PRIMARY")).sum() >= 1
    d = t.dropna(subset=["diff"])
    if cid == "c017":  # higher-better metrics: diff is the mean paired difference = method - own
        assert np.allclose(d["diff"], d.method_value - d.own_value, atol=1e-9)
    if cid == "bartweb":  # aggregate only: no paired differences or intervals
        assert t["diff"].isna().all() and t.ci_lo.isna().all()
    ok = d.dropna(subset=["ci_lo", "ci_hi"])
    assert (ok.ci_lo <= ok["diff"] + 1e-12).all() and (ok["diff"] <= ok.ci_hi + 1e-12).all()


def test_membership_rank_ties():
    from scipy.stats import rankdata
    # membership baseline: candidates in the set tie at the top (average rank)
    mem = np.array([1.0, 0.0, 1.0, 1.0, 0.0])
    r = rankdata(-mem, method="average")
    assert r[0] == 2.0 and r[1] == 4.5
