"""C013 helpers without decoupler dependency (tested in tests/test_r4_c013.py)."""
import numpy as np
import pandas as pd


def own_matrix(signed_mat: pd.DataFrame, srcs) -> pd.DataFrame:
    """experiments x candidates; value of the candidate's own gene in the sign-adjusted input matrix; NaN (never 0) if not a column.
    Uses only the expression matrix: labels are not an argument."""
    return pd.DataFrame({s: (signed_mat[s] if s in signed_mat.columns else np.nan) for s in srcs}, index=signed_mat.index)


def study_key(df: pd.DataFrame) -> pd.Series:
    """Source study: ENCODE rows -> 'ENCODE'; else 'PMID:<id>'; PMID '-' -> Profile.ID (GSE)."""
    pm = df["Pubmed.ID"].astype(str)
    k = np.where(df["Data.Source"] == "ENCODE", "ENCODE", np.where(pm == "-", df["Profile.ID"].astype(str), "PMID:" + pm))
    return pd.Series(k, index=df.index)
