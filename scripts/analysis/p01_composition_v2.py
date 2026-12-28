"""Zhu benchmark (01): perturbed-cell composition vs per-perturbation AUROC, re-analysed (supersedes p01_leakage_dose.py, kept).

    /data/conda/envs/rba2-dcp/bin/python scripts/analysis/p01_composition_v2.py

Terms. "Perturbed-cell composition" = cells of the perturbation / all cells of the dataset (authors' tf_exp.csv, Cell_fraction).
It is NOT the participation of evaluated cells in fitting: for the seven fitting methods the fit input is the full dataset
matrix, so participation of evaluated perturbed and control cells is 100% by construction (PISCES: one ARACNe3 subnetwork on a
default 0.632 subsample, expected 63%, cell IDs not recoverable; checked against code, see results/tables/p01_participation.tsv).
Outcomes: raw AUROC (absolute performance) and AUROC difference vs a no-fitting method on the same perturbation (gain).
Uncertainty: (i) resampling datasets (17), (ii) resampling GSE_ID groups (same source merged), B=10000, seed 20261228,
(iii) leave-one-GSE-out range. Within-dataset: ranks centred in each dataset, (rank-(n+1)/2)/n, average ties; datasets with
<3 perturbations or zero variance in composition or outcome excluded (counted); pooled Pearson of centred ranks, GSE bootstrap.
Exploratory (docs/amendments.md 2026-12-28).
"""
import numpy as np, pandas as pd, pathlib
from scipy.stats import spearmanr, rankdata, pearsonr
ROOT = pathlib.Path(__file__).resolve().parents[2]; Z = pathlib.Path("/data/rba2/src/p01_zhu")
e = pd.read_csv(Z / "tfclass/tf_exp.csv", index_col=0)
a = pd.read_csv(Z / "result/auc/auroc_cell.csv", index_col=0)
D = pd.read_csv(Z / "dataset/dataset_filtered.csv", encoding="utf-8-sig"); gse = dict(zip(D["Data Index"], D["GSE_ID"]))
x = e[e.TFs != "CTRL"][["Data Index", "TFs", "Cells", "Cell_fraction"]].rename(columns={"Data Index": "dataset", "Cell_fraction": "composition"})
d = x.join(a); d["gse"] = d.dataset.map(gse); assert d.gse.notna().all()
FIT = ["metaTF_Merge", "pySCENIC", "PISCES", "hdWGCNA", "scMINER", "TIGER_CollecTRI", "scRegulate_CollecTRI"]
PAIRS = [("metaTF_Merge", "metaTF_Prior")] + [(m, "ULM_CollecTRI") for m in FIT]
SINGLE = ["ULM_CollecTRI", "metaTF_Prior"] + FIT
B = 10000

def centred(df, y):
    out, excl = [], 0
    for _, g in df.groupby("dataset"):
        if len(g) < 3 or g.composition.nunique() < 2 or g[y].nunique() < 2: excl += 1; continue
        n = len(g); out.append(pd.DataFrame({"rx": (rankdata(g.composition) - (n + 1) / 2) / n, "ry": (rankdata(g[y]) - (n + 1) / 2) / n, "gse": g.gse.values}))
    return (pd.concat(out) if out else pd.DataFrame(columns=["rx", "ry", "gse"])), excl

def boot(df, unit, f, rng):
    G = {k: g for k, g in df.groupby(unit)}; ks = list(G); r = []
    for _ in range(B):
        s = pd.concat([G[k] for k in rng.choice(ks, len(ks))]); v = f(s)
        if np.isfinite(v): r.append(v)
    return np.percentile(r, [2.5, 97.5]) if r else (np.nan, np.nan)

def analyse(df, y, method, control, kind):
    rng = np.random.default_rng(20261228)
    df = df[["dataset", "gse", "composition", y]].dropna()
    sp = lambda s: spearmanr(s.composition, s[y])[0] if s.composition.nunique() > 2 else np.nan
    rho = sp(df); lo_d, hi_d = boot(df, "dataset", sp, rng); lo_g, hi_g = boot(df, "gse", sp, rng)
    loo = [sp(df[df.gse != g]) for g in df.gse.unique()]
    c, excl = centred(df, y)
    pc = lambda s: pearsonr(s.rx, s.ry)[0] if len(s) > 4 and s.rx.std() > 0 else np.nan
    wr = pc(c) if len(c) else np.nan; wlo, whi = boot(c, "gse", pc, rng) if len(c) else (np.nan, np.nan)
    return dict(kind=kind, method=method, control=control, n_perturbations=len(df), n_datasets=df.dataset.nunique(), n_gse=df.gse.nunique(),
                spearman_rho=rho, ci_dataset_lo=lo_d, ci_dataset_hi=hi_d, ci_gse_lo=lo_g, ci_gse_hi=hi_g,
                loo_gse_min=np.nanmin(loo), loo_gse_max=np.nanmax(loo), within_rho=wr, within_ci_gse_lo=wlo, within_ci_gse_hi=whi,
                within_n_perturbations=len(c), within_n_gse=c.gse.nunique() if len(c) else 0, within_datasets_excluded=excl)

rows = [analyse(d, m, m, "none", "absolute_auroc") for m in SINGLE]
for m, c in PAIRS:
    col = f"{m}-{c}"; d[col] = d[m] - d[c]; rows.append(analyse(d, col, m, c, "gain_vs_no_fit"))
out = pd.DataFrame(rows); out.insert(0, "run_type", "reaggregated_author_output")
out.to_csv(ROOT / "results/tables/p01_composition_v2.tsv", sep="\t", index=False, float_format="%.4f")
d.reset_index().rename(columns={"index": "perturbation"}).to_csv(ROOT / "results/plot_data/p01_composition_points.tsv", sep="\t", index=False, float_format="%.6g")
print(out.drop(columns=["run_type"]).round(3).to_string(index=False))
print("composition min/median/max", d.composition.min().round(4), d.composition.median().round(4), d.composition.max().round(4), "GSE groups", d.gse.nunique())
# participation table (by construction from code; structural, not estimated)
P = pd.DataFrame([dict(method=m, fit_input="full dataset matrix (all filtered cells)", participation_perturbed=1.0, participation_control=1.0, note="") for m in FIT])
P.loc[P.method == "PISCES", ["participation_perturbed", "participation_control", "note"]] = [0.632, 0.632, "ARACNe3 one subnetwork, default --subsample 0.63212 (expected value; cell IDs not recoverable)"]
P = pd.concat([P, pd.DataFrame([dict(method=m, fit_input="none (fixed prior, scoring only)", participation_perturbed=0.0, participation_control=0.0, note="structural zero") for m in ["ULM_CollecTRI", "metaTF_Prior"]])])
P.insert(0, "run_type", "code_inspection"); P.to_csv(ROOT / "results/tables/p01_participation.tsv", sep="\t", index=False)
