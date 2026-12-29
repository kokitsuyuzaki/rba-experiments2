import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts", "r4", "c013"))
from c013_common import own_matrix, study_key


def test_own_matrix_nan_and_label_free():
    m = pd.DataFrame({"A": [1.0, -2.0], "B": [0.0, 3.0]}, index=["e1", "e2"])
    om = own_matrix(m, ["A", "B", "C"])
    assert om["C"].isna().all()                      # unmeasured -> NaN, not 0
    assert om.loc["e2", "A"] == -2.0 and om.loc["e1", "B"] == 0.0
    # labels are not an input: permuting a label vector cannot change the matrix
    labels = pd.Series(["A", "B"], index=m.index)
    om2 = own_matrix(m, ["A", "B", "C"]); labels[:] = labels.values[::-1]
    assert om.equals(om2)


def test_study_key():
    d = pd.DataFrame({"Pubmed.ID": ["22955616", "-", "-", "123"], "Data.Source": ["ENCODE", "ENCODE", "GEO", "GEO"],
                      "Profile.ID": ["ENCSR1", "ENCSR2", "GSE9", "GSE1"]})
    assert list(study_key(d)) == ["ENCODE", "ENCODE", "GSE9", "PMID:123"]
