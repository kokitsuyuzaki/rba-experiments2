"""01: re-aggregate author output CSVs (result/auc/*.csv, commit b904196) and compare to reported values.
run_type = reaggregated_author_output. Writes results/tables/p01_reaggregate.tsv and p01_intersections.tsv"""
import sys, pathlib, itertools, numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]; S = "/data/rba2/src/p01_zhu/result/auc/"
M8 = {"decoupleR": "Consensus_CollecTRI", "pySCENIC": "pySCENIC", "PISCES": "PISCES", "hdWGCNA": "hdWGCNA",
      "scMINER": "scMINER", "TIGER": "TIGER_DoRothEA", "metaTF": "metaTF_Merge", "scRegulate": "scRegulate_CollecTRI"}
roc = pd.read_csv(S + "auroc_cell.csv", index_col=0); prc = pd.read_csv(S + "auprc_cell.csv", index_col=0)
rk = pd.read_csv(S + "au_rank.csv", index_col=0); ep = pd.read_csv(S + "au_epr.csv", index_col=0)
cov = pd.read_csv(S + "au_coverages.csv", index_col=0)
assert len(roc) == 174
reported = {  # docs/literature/01.md claims table (text values exact; [fig] approx)
 ("coverage", "metaTF"): 0.994, ("coverage", "pySCENIC"): 0.477, ("coverage", "decoupleR"): 0.891, ("coverage", "PISCES"): 0.897,
 ("coverage", "hdWGCNA"): 0.672, ("coverage", "scMINER"): 0.908, ("coverage", "TIGER"): 0.736, ("coverage", "scRegulate"): 0.598,
 ("auroc_mean", "metaTF"): 0.681, ("auroc_mean", "pySCENIC"): 0.645, ("auroc_mean", "decoupleR"): 0.597, ("auroc_mean", "PISCES"): 0.591,
 ("auroc_mean", "hdWGCNA"): 0.552, ("auroc_mean", "scMINER"): 0.603, ("auroc_mean", "TIGER"): 0.543, ("auroc_mean", "scRegulate"): 0.514,
 ("auroc_mean", "random"): 0.505,
 ("ap_median", "metaTF"): 0.179, ("ap_median", "pySCENIC"): 0.146, ("ap_median", "decoupleR"): 0.102, ("ap_median", "PISCES"): 0.094,
 ("ap_median", "hdWGCNA"): 0.102, ("ap_median", "scMINER"): 0.099, ("ap_median", "TIGER"): 0.099, ("ap_median", "scRegulate"): 0.079,
 ("ap_median", "random"): 0.060,
 ("nrank_mean", "metaTF"): 0.327, ("nrank_mean", "pySCENIC"): 0.352, ("nrank_mean", "decoupleR"): 0.413, ("nrank_mean", "PISCES"): 0.427,
 ("nrank_mean", "hdWGCNA"): 0.458, ("nrank_mean", "scMINER"): 0.420, ("nrank_mean", "TIGER"): 0.458, ("nrank_mean", "scRegulate"): 0.449,
 ("nrank_mean", "random"): 0.496,
 ("auroc_mean", "metaTF_PUIC"): 0.431, ("auroc_mean", "metaTF_Prior"): 0.549,
 ("auroc_mean", "ULM_CollecTRI"): 0.595, ("auroc_mean", "AUCell_CollecTRI"): 0.568, ("auroc_mean", "VIPER_CollecTRI"): 0.577,
 ("auroc_mean", "GSEA_CollecTRI"): 0.517, ("auroc_mean", "GSVA_CollecTRI"): 0.577, ("auroc_mean", "MDT_CollecTRI"): 0.523,
 ("auroc_mean", "MLM_CollecTRI"): 0.573, ("auroc_mean", "ORA_CollecTRI"): 0.498, ("auroc_mean", "UDT_CollecTRI"): 0.544,
 ("auroc_mean", "WAGGR_CollecTRI"): 0.594, ("auroc_mean", "Zscore_CollecTRI"): 0.595, ("auroc_mean", "UCell_CollecTRI"): 0.555,
 ("auroc_mean", "Consensus_TFLink"): 0.566, ("auroc_mean", "Consensus_ChIP-Atlas"): 0.584,
 ("auroc_mean", "pySCENIC_ULM"): 0.678, ("auroc_mean", "metaTF_ULM"): 0.701,
}
fig_read = {k for k in reported if not ((k[0] in ("auroc_mean", "ap_median", "nrank_mean") and k[1] in ("metaTF", "pySCENIC", "decoupleR")) or (k == ("coverage", "metaTF")) or (k == ("coverage", "pySCENIC")))}
alias = {v: k for k, v in M8.items()}
rows = []
for (metric, m), rep in reported.items():
    col = M8.get(m, m)
    if col not in roc.columns:
        rows.append(dict(metric=metric, method=m, column=col, reported=rep, reaggregated=np.nan, n=np.nan, status="column_missing")); continue
    if metric == "coverage":
        v, n = roc[col].notna().sum() / 174, int(roc[col].notna().sum())
    elif metric == "auroc_mean":
        v, n = roc[col].mean(), int(roc[col].notna().sum())
    elif metric == "ap_median":
        v, n = prc[col].median(), int(prc[col].notna().sum())
    elif metric == "nrank_mean":
        v, n = rk[col].mean(), int(rk[col].notna().sum())
    half = 0.0005 if (metric, m) not in fig_read else 0.0005  # printed to 3 dp
    diff = v - rep
    st = "match" if abs(diff) <= half + 1e-12 else ("within_tolerance" if abs(diff) <= 0.01 else "mismatch")
    rows.append(dict(metric=metric, method=m, column=col, reported=rep, value_source="fig" if (metric, m) in fig_read else "text",
                     reaggregated=round(float(v), 6), n=n, diff=round(float(diff), 6), status=st))
out = pd.DataFrame(rows); out["run_type"] = "reaggregated_author_output"; out["run_id"] = "author_csv_b904196"
out.to_csv(ROOT / "results/tables/p01_reaggregate.tsv", sep="\t", index=False)
print(out.to_string(index=False))
