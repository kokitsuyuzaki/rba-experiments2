"""Zhu benchmark: degree of leakage by fitting on evaluation data vs per-perturbation performance.

    /data/conda/envs/rba2-dcp/bin/python scripts/analysis/p01_leakage_dose.py

Dose (per perturbation p of TF X in dataset D) = perturbed cells of X / all cells of D, i.e. the share of
the network-fitting data that consists of the evaluated positive cells (authors' tf_exp.csv, Cell_fraction).
Outcome = authors' per-perturbation cell AUROC (auroc_cell.csv, commit b904196).
Contrast = method fitted on all cells (route C confirmed) minus a method on the same perturbation without
fitting (metaTF_Prior for metaTF_Merge; ULM_CollecTRI otherwise), so that perturbation difficulty cancels.
Spearman rho; 95% interval by resampling datasets (clusters) with replacement, B=10000, seed 20261228.
Also a within-dataset version: ranks taken within each dataset with >=3 scored perturbations, pooled.
Exploratory (added after other results were seen; recorded in docs/amendments.md).
"""
import numpy as np, pandas as pd, pathlib
from scipy.stats import spearmanr, rankdata
ROOT = pathlib.Path(__file__).resolve().parents[2]
e = pd.read_csv("/data/rba2/src/p01_zhu/tfclass/tf_exp.csv", index_col=0)
a = pd.read_csv("/data/rba2/src/p01_zhu/tfclass/auroc_cell.csv", index_col=0)
x = e[e.TFs != "CTRL"][["Data Index", "TFs", "Cells", "Cell_fraction"]].rename(columns={"Data Index": "dataset", "Cell_fraction": "dose"})
d = x.join(a)
PAIRS = [("metaTF_Merge", "metaTF_Prior"), ("metaTF_Merge", "ULM_CollecTRI"), ("pySCENIC", "ULM_CollecTRI"), ("PISCES", "ULM_CollecTRI"),
         ("hdWGCNA", "ULM_CollecTRI"), ("scMINER", "ULM_CollecTRI"), ("TIGER_CollecTRI", "ULM_CollecTRI"), ("scRegulate_CollecTRI", "ULM_CollecTRI")]
SINGLE = ["ULM_CollecTRI", "metaTF_Prior", "metaTF_Merge", "pySCENIC", "PISCES", "hdWGCNA", "scMINER", "TIGER_CollecTRI", "scRegulate_CollecTRI"]
rng = np.random.default_rng(20261228); B = 10000

def within_rho(df, y):
    rx, ry = [], []
    for _, g in df.groupby("dataset"):
        if len(g) >= 3:
            rx += list(rankdata(g.dose) / len(g) - 0.5); ry += list(rankdata(g[y]) / len(g) - 0.5)
    return (spearmanr(rx, ry)[0], len(rx)) if len(rx) >= 5 else (np.nan, len(rx))

def analyse(df, y, label, control):
    df = df[["dataset", "dose", y]].dropna()
    rho = spearmanr(df.dose, df[y])[0]
    ds = df.dataset.unique(); G = {k: g for k, g in df.groupby("dataset")}; bs = []
    for _ in range(B):
        s = pd.concat([G[k] for k in rng.choice(ds, len(ds))])
        if s.dose.nunique() > 2: bs.append(spearmanr(s.dose, s[y])[0])
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    hi_dose = df.dose >= df.dose.median()
    wr, wn = within_rho(df, y)
    return dict(outcome=label, control=control, n_perturbations=len(df), n_datasets=len(ds), spearman_rho=rho, ci_lo=lo, ci_hi=hi,
                mean_low_dose=df.loc[~hi_dose, y].mean(), mean_high_dose=df.loc[hi_dose, y].mean(),
                within_dataset_rho=wr, within_dataset_n=wn)
rows = []
for m in SINGLE: rows.append(analyse(d, m, m, "none (raw AUROC)"))
for m, c in PAIRS:
    d[f"{m}-{c}"] = d[m] - d[c]; rows.append(analyse(d, f"{m}-{c}", m, c))
out = pd.DataFrame(rows)
for c in ["spearman_rho", "ci_lo", "ci_hi", "mean_low_dose", "mean_high_dose", "within_dataset_rho"]: out[c] = out[c].round(3)
out.insert(0, "run_type", "reaggregated_author_output"); out.insert(1, "analysis", "dose_response_route_C")
out.to_csv(ROOT / "results/tables/p01_leakage_dose.tsv", sep="\t", index=False)
d.reset_index().rename(columns={"index": "perturbation"})[["perturbation", "dataset", "TFs", "Cells", "dose"] + SINGLE].to_csv(ROOT / "results/plot_data/p01_leakage_dose_points.tsv", sep="\t", index=False)
print(out.drop(columns=["run_type", "analysis"]).to_string(index=False))
print("dose range", d.dose.min().round(4), d.dose.median().round(4), d.dose.max().round(4))

# ---- same-TF leakage (route B) into the metaTF prior: number of KnockTF knockdown experiments on the same TF ----
# The metaTF prior includes KnockTF v1 knockdown targets; v1 was not obtained, so KnockTF 2.0 counts are a proxy.
k = pd.read_csv(ROOT / "results/tables/p01_knocktf_presence.tsv", sep="\t").set_index("perturbation")
d2 = d.join(k[["knocktf2_n_exp_same_tf"]]).rename(columns={"knocktf2_n_exp_same_tf": "nsame"})
rowsB = []
for y, c in [("metaTF_Prior", None), ("ULM_CollecTRI", None), ("metaTF_Prior", "ULM_CollecTRI")]:
    col = y if c is None else f"{y}-{c}"
    if c is not None: d2[col] = d2[y] - d2[c]
    s = d2[["dataset", "nsame", col]].dropna()
    rho = spearmanr(s.nsame, s[col])[0]; ds = s.dataset.unique(); G = {kk: g for kk, g in s.groupby("dataset")}; bs = []
    for _ in range(B):
        t = pd.concat([G[kk] for kk in rng.choice(ds, len(ds))])
        if t.nsame.nunique() > 2: bs.append(spearmanr(t.nsame, t[col])[0])
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    rowsB.append(dict(run_type="reaggregated_author_output", analysis="same_TF_count_route_B_proxy", outcome=y, control=c or "none (raw AUROC)",
                      n_perturbations=len(s), n_datasets=len(ds), spearman_rho=round(rho, 3), ci_lo=round(lo, 3), ci_hi=round(hi, 3),
                      mean_low_dose=round(s.loc[s.nsame == 0, col].mean(), 3), mean_high_dose=round(s.loc[s.nsame > 0, col].mean(), 3),
                      within_dataset_rho=np.nan, within_dataset_n=(s.nsame > 0).sum()))
outB = pd.DataFrame(rowsB); print(outB.to_string(index=False))
pd.concat([out, outB]).to_csv(ROOT / "results/tables/p01_leakage_dose.tsv", sep="\t", index=False)
