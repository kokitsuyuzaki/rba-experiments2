"""Round 4: pre-specified primary comparisons (one or more per candidate) and the candidate list.

Row selection follows docs/r4_prespec/<ID>.md (primary comparison). Values come from
results/tables/r4_selfmrna_all.tsv; nothing is typed by hand except labels and classes.
"""
import pathlib
import numpy as np
import pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"; PD = ROOT / "results/plot_data"
S = pd.read_csv(T / "r4_selfmrna_all.tsv", sep="\t")

PRIM = S.notes.astype(str).str.contains("primary|P1", case=False)
def pick(cid, primary_only=False, **kw):
    d = S[(S.candidate_id == cid) & (PRIM if primary_only else True)]
    for k, v in kw.items():
        d = d[d[k].astype(str) == str(v)] if not k.endswith("__c") else d[d[k[:-3]].astype(str).str.contains(v, regex=False)]
    return d

P = []
def add(label, group, d, paper, unit_label, primary=True):
    for _, r in d.iterrows():
        x = r.to_dict(); x.update(label=label, group=group, paper_short=paper, unit_label=unit_label, primary=primary); P.append(x)

# direct comparisons (human)
add("TIGER, A375", "direct", pick("C010", figure_panel="Fig3a", method="TIGER"), "TIGER (Chen 2024)", "mean rank")
add("TIGER, MCF7", "direct", pick("C010", figure_panel="Fig3b", method="TIGER"), "TIGER (Chen 2024)", "mean rank")
c13 = pick("C013", figure_panel="Fig2C", method="M2Kb (consensus_estimate)")
c13 = c13[c13.notes.astype(str).str.contains("primary|P1", case=False)]
for _, r in c13.iterrows():
    cl = "K562" if r.n_units == 15 else ("MCF7" if r.n_units == 9 else "HepG2")
    add(f"M2Kb, {cl}", "direct", pd.DataFrame([r]), "Cell-line regulons (Minaeva 2025)", "MC-AUPRC")
v = pick("C015", method="msVIPER_3T_IC_PC", figure_panel="Fig1e/SuppFig3a/SuppTable2 (main-text ranks)")
add("VIPER, per experiment", "direct", v, "VIPER (Alvarez 2016)", "rank")
g = S[(S.candidate_id == "gedi") & (S.method == "GEDI hyperellipsoid") & S.figure_panel.str.match(r"SuppFig11[ab] right")]
add("GEDI, batch swap", "direct", g, "GEDI (Madrigal 2024)", "per-TF AUROC")
re_ = pick("regenrich", figure_panel="Table1 (recomputed)"); re_ = re_[re_.method.str.contains("GSEA:RegEnrich_sum")]
add("RegEnrich, full score", "direct", re_, "RegEnrich (Tao 2022)", "rank")
# non-human
for fp, lab in [("Fig2A (S17)", "DE-PC, yeast induction"), ("Fig2A (S18)", "DE-PC, yeast deletion")]:
    add(lab, "nonhuman", pick("nonhuman_mabrent", metric="median_rank_pct", figure_panel=fp), "Ma & Brent 2021 (yeast)", "median rank percentile")
add("CelEsT mlm (rebuilt subset)", "nonhuman_additional", pick("nonhuman_celest", figure_panel="Fig1f analogue [all]", method="CelEsT mlm", metric="pooled_AUROC"), "CelEsT (Perez 2024, worm)", "AUROC", primary=False)
# different input
for m in ["BART", "ChIP-Atlas", "Lisa"]:
    add(f"{m} (top 200 genes)", "different_input", pick("c017", primary_only=True, figure_panel="Fig. 6 (G=200)", metric="mrr100", method=m), "Lu 2024", "MRR@100")
add("TRAPT", "different_input", pick("trapt", primary_only=True, figure_panel="Fig. 2a (TF panel)", method="TRAPT", metric="MRR (rank<=1500)"), "TRAPT (Zhang 2025)", "MRR")
P = pd.DataFrame(P)
def verdict(r):
    if pd.isna(r["diff"]): return "NA"
    if pd.notna(r.ci_lo) and pd.notna(r.ci_hi):
        return "method ahead" if r.ci_lo > 0 else ("baseline ahead" if r.ci_hi < 0 else "not resolved")
    return "method higher, no interval" if r["diff"] > 0 else ("baseline higher, no interval" if r["diff"] < 0 else "tie")
P["verdict"] = P.apply(verdict, axis=1)
P.to_csv(T / "r4_primary.tsv", sep="\t", index=False)
P.to_csv(PD / "ms_fig5_r4.tsv", sep="\t", index=False)
print(P[["label", "group", "metric", "method_value", "own_value", "diff", "ci_lo", "ci_hi", "n_units", "n_resample_units", "verdict"]].to_string())
