"""01 Dox: evaluate the official decoupleR rerun (r01_dox_patched_v1, dcp.py with collectri/tflink/chip)
with the official evaluator (auc.py, run in r01_dox_dcp_eval_v1 on copies of the authors' CSVs) and with the
independent re-implementation (scripts/rba2/p01_eval.py), and compare with the authors' distributed values
for TP53__Dox. Writes results/tables/p01_dox_dcp_rerun.tsv (no per-cell data).
Usage: python scripts/p01/dox_dcp_rerun_eval.py
"""
import glob, os, pathlib, sys
import numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "scripts"))
from rba2.p01_eval import evaluate
from rba2.repro import tolerance_class, TOL_RERUN
D = pathlib.Path(os.environ.get("RBA2_DATA_ROOT", "/data/rba2"))
R = D / "runs/r01_dox_patched_v1/home/TFact"; E = D / "runs/r01_dox_dcp_eval_v1/home/TFact/result/auc"; S = D / "src/p01_zhu/result/auc"
NM = {"ulm": "ULM", "aucell": "AUCell", "viper": "VIPER", "consensus": "Consensus", "gsea": "GSEA", "gsva": "GSVA", "mdt": "MDT",
      "mlm": "MLM", "ora": "ORA", "udt": "UDT", "waggr": "WAGGR", "zscore": "Zscore"}
NT = {"collectri": "CollecTRI", "tflink": "TFLink", "chip": "ChIP-Atlas"}
MF = [("auroc_cell", "p01_auroc", "cell_auroc"), ("auprc_cell", "p01_ap", "cell_ap"), ("au_rank", "p01_nrank", "nrank"), ("au_epr", "p01_ep", "ep")]
obs = pd.read_csv(R / "result/express/Inhibition/Dox_obs.csv", index_col=0)["gene"]
rows = []
for m in NM:
    for n in NT:
        col = f"{NM[m]}_{NT[n]}"; f = R / f"result/decoupler/Inhibition/Dox_{m}_{n}_act.csv"
        re = evaluate(pd.read_csv(f, index_col=0), obs, "Inhibition") if f.exists() else None
        re = re[re.tf == "TP53"] if re is not None else None
        for fn, k, metric in MF:
            a = pd.read_csv(S / f"{fn}.csv", index_col=0); o = pd.read_csv(E / f"{fn}.csv", index_col=0)
            av = a.loc["TP53__Dox", col] if col in a.columns else np.nan
            ov = o.loc["TP53__Dox", f"{m}_{n}"] if f.exists() and f"{m}_{n}" in o.columns else np.nan
            rv = float(re[k].iloc[0]) if re is not None and len(re) else np.nan
            miss = ("rerun failed: dcp.py mlm raised 'Could not fit a multivariate linear model' (more sources than observations); author value also missing"
                    if not f.exists() and np.isnan(av) else "rerun output missing" if not f.exists() else "author value missing" if np.isnan(av) else "")
            rows.append(dict(paper_id="01", eval_unit="TP53__Dox", method=col, scoring_method=NM[m], resource=NT[n], metric=metric, author_output_csv=av,
                             official_rerun_official_eval=ov, official_rerun_reimpl_eval=rv,
                             abs_diff_vs_author=abs(ov - av) if not (np.isnan(ov) or np.isnan(av)) else np.nan,
                             status=("not produced by rerun (dcp.py mlm failed: more sources than observations); author value also NA" if not f.exists() and np.isnan(av)
                                     else "not produced by rerun" if not f.exists() else "author value NA" if np.isnan(av) else
                                     "exact" if abs(ov - av) < 1e-9 else "within 0.001" if abs(ov - av) < 1e-3 else "differs"),
                             tolerance_0_02=tolerance_class(av, ov, TOL_RERUN), missing_reason=miss))
out = pd.DataFrame(rows)[["paper_id", "eval_unit", "scoring_method", "resource", "method", "metric", "author_output_csv",
                         "official_rerun_official_eval", "official_rerun_reimpl_eval", "abs_diff_vs_author", "tolerance_0_02",
                         "status", "missing_reason"]]
out.to_csv(ROOT / "results/tables/p01_dox_dcp_rerun.tsv", sep="\t", index=False)
print(out.status.value_counts().to_string()); print(out.tolerance_0_02.value_counts().to_string()); print("max |official eval - reimpl|:", (out.official_rerun_official_eval - out.official_rerun_reimpl_eval).abs().max())
