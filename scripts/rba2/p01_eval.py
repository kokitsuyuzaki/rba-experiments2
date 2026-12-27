"""Independent re-implementation of 01's result/auc/auc.py (commit b904196), long-format output.

Replicated as coded (names prefixed `p01_`):
  - act.dropna() drops TF rows with ANY NaN cell (auc.py:38)
  - pert = perturbed genes present in act rows (auc.py:63); cells = act cols ∩ obs (pert + CTRL)
  - cell AUROC / AP: perturbed vs CTRL cells for the TF's own activity row, sign -1 for Inhibition (auc.py:76-94)
  - NRank: per perturbed cell, z-score each TF vs CTRL mean/std (std 0 -> NaN), rank TFs
    (ascending for Inhibition, descending for Activation, average ties), divide by Ntf = number of
    rows of act (BEFORE per-cell NaN removal), mean over cells of that TF (auc.py:98-129). Lower = better.
  - EP: k = #cells of TF; top-k cells by RAW activity of the TF row (nlargest, all cells incl. other
    perturbations) irrespective of direction; fraction perturbed (auc.py:132-139).
Additional RBA2 columns (not 01's): rba2_scaled_rank (per cell (K-r)/(K-1) on the same z-scores, K = non-NaN
candidates; mean per TF) and rba2_ep_directional (top-k by direction-oriented activity).
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score, average_precision_score


def evaluate(act: pd.DataFrame, obs: pd.Series, impact: str) -> pd.DataFrame:
    """act: TF x cell activity; obs: cell -> perturbed gene ('CTRL' for controls); impact Activation|Inhibition."""
    if impact not in ("Activation", "Inhibition"):
        raise ValueError(impact)
    d = 1 if impact == "Activation" else -1
    act = act.dropna()
    pert = sorted(set(obs.unique()) & set(act.index))
    obs = obs[obs.isin(pert + ["CTRL"])]
    cells = [c for c in obs.index if c in set(act.columns)]
    obs = obs.loc[cells]
    act = act.loc[:, obs.index]
    ctrl = obs.index[obs == "CTRL"]
    nctrl = obs.index[obs != "CTRL"]
    mu = act[ctrl].mean(axis=1)
    sd = act[ctrl].std(axis=1).replace(0, np.nan)
    z = act.sub(mu, axis=0).div(sd, axis=0)
    ntf = act.shape[0]
    rows = []
    for tf in pert:
        pc = obs.index[obs == tf]
        b = list(pc) + list(ctrl)
        y = np.r_[np.ones(len(pc)), np.zeros(len(ctrl))]
        s = d * act.loc[tf, b].to_numpy(float)
        auroc = roc_auc_score(y, s) if len(ctrl) and len(pc) else np.nan
        ap = average_precision_score(y, s) if len(ctrl) and len(pc) else np.nan
        nr, sr = [], []
        for c in pc:
            p = z[c].dropna()
            if tf not in p.index:
                continue
            r = rankdata(-d * p.to_numpy(), method="average")[p.index.get_loc(tf)]
            nr.append(r / ntf)
            k = len(p)
            sr.append((k - r) / (k - 1) if k > 1 else np.nan)
        k = len(pc)
        top = act.loc[tf].nlargest(k).index
        top_dir = (d * act.loc[tf]).nlargest(k).index
        rows.append(dict(tf=tf, n_pert_cells=len(pc), n_ctrl_cells=len(ctrl), n_tf_rows=ntf,
                         p01_auroc=auroc, p01_ap=ap,
                         p01_nrank=np.mean(nr) if nr else np.nan,
                         p01_ep=len(set(top) & set(pc)) / k,
                         rba2_scaled_rank=np.nanmean(sr) if sr and not np.all(np.isnan(sr)) else np.nan,
                         rba2_ep_directional=len(set(top_dir) & set(pc)) / k,
                         n_cells_ranked=len(nr)))
    out = pd.DataFrame(rows)
    out.attrs["coverage"] = len(pert)
    return out
