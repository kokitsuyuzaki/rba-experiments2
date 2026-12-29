"""Round 4 (c015, regenrich): sign convention and denominators of the result tables."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

TAB = Path(__file__).resolve().parents[1] / "results" / "tables"


@pytest.mark.parametrize("cid", ["c015", "regenrich"])
def test_diff_sign_rank(cid):
    f = TAB / f"r4_{cid}_selfmrna.tsv"
    if not f.exists():
        pytest.skip("table not built")
    d = pd.read_csv(f, sep="\t")
    m = d["diff"].notna()
    # ranks: diff = own_rank - method_rank (positive = method better)
    assert np.allclose(d.loc[m, "diff"], d.loc[m, "own_value"] - d.loc[m, "method_value"])


def test_c015_mef2b_not_zero_filled():
    f = TAB / "r4_c015_selfmrna.tsv"
    if not f.exists():
        pytest.skip("table not built")
    d = pd.read_csv(f, sep="\t")
    assert d.loc[d.eval_unit == "MEF2B", "own_value"].isna().all()
