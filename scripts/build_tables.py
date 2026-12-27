"""Build results/tables/*.tsv from run directories (re-runnable; no per-cell data written).
Usage: python scripts/build_tables.py
"""
import json, os, pathlib, datetime
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = pathlib.Path(os.environ.get("RBA2_DATA_ROOT", "/data/rba2"))
T = ROOT / "results" / "tables"
T.mkdir(parents=True, exist_ok=True)
perf, expo, paired = [], [], []

# ---------------- 01 Dox ----------------
src = DATA / "src/p01_zhu/result/auc"
r01 = DATA / "runs/r01_dox_patched_v1/home/TFact/result/auc"
metric_files = {"auroc_cell.csv": "cell_auroc", "auprc_cell.csv": "cell_ap", "au_rank.csv": "nrank", "au_epr.csv": "ep"}
if r01.exists():
    for f, m in metric_files.items():
        a = pd.read_csv(src / f, index_col=0)
        r = pd.read_csv(r01 / f, index_col=0)
        for col_author, col_run in [("pySCENIC", "scenic")]:
            if "TP53__Dox" in a.index and col_run in r.columns:
                for run_type, v, rid in [("reaggregated_author_output", r.loc["TP53__Dox", col_run], "r01_dox_patched_v1"),
                                         ("author_output_csv", a.loc["TP53__Dox", col_author], "author_b904196")]:
                    perf.append(dict(paper_id="01", panel="per-perturbation metrics (result/auc)", task="cell_identification" if "cell" in m else ("tf_identification" if m == "nrank" else "cell_enrichment"),
                                     method=col_author, prior="pySCENIC de novo", scorer="AUCell", eval_unit="TP53__Dox",
                                     metric=m, higher_is_better=(m != "nrank"), value=float(v), run_type=run_type, run_id=rid))

# ---------------- 02 KnockTF ----------------
r02 = DATA / "runs/r02_knocktf_reimpl_v1"
if (r02 / "summary.json").exists():
    s = json.load(open(r02 / "summary.json"))["CollecTRI_zenodo8192729"]
    perf += [dict(paper_id="02", panel="Fig2B", task="tf_identification_pooled", method="CollecTRI", prior="CollecTRI zenodo 8192729",
                  scorer="ulm (decoupler-py 2.1.1)", eval_unit=f"KnockTF 388 filtered; scorable n_exp={s['n_exp']}",
                  metric="mcAUROC_median", higher_is_better=True, value=s["mc_auroc_median"], run_type="independent_reimpl", run_id="r02_knocktf_reimpl_v1"),
             dict(paper_id="02", panel="Fig2B", task="tf_identification_pooled", method="CollecTRI", prior="CollecTRI (paper)",
                  scorer="ulm consensus (decoupler 1.2.0)", eval_unit="KnockTF 388 filtered", metric="mcAUROC_median", higher_is_better=True,
                  value=0.73, run_type="reported", run_id="paper_text")]
if (r02 / "pmid_overlap_check.csv").exists():
    d = pd.read_csv(r02 / "pmid_overlap_check.csv")
    n = len(d); hit = int((d.n_edges_same_tf > 0).sum())
    # PMID co-citation is NOT primary evidence of the same contrast -> counted as 'unknown' (same_study_contrast_unclear), not confirmed
    expo.append(dict(paper_id="02", setting="CollecTRI x KnockTF388", route="A", unit="experiment", N=n, confirmed=0,
                     unknown_same_study=hit, unknown_other=n - hit, refuted=0,
                     lower=0.0, upper=1.0, tracked=0.0,
                     note=f"{hit}/{n} experiments: own PMID cited for >=1 CollecTRI edge of the same TF (same_study_contrast_unclear). "
                          "Remaining experiments: no PMID match, but text-mined/curated evidence from the same contrast is not excluded -> unknown. "
                          "Bounds therefore [0,1] until sentence-level verification."))
if (r02 / "intervention_pmid.json").exists():
    j = json.load(open(r02 / "intervention_pmid.json"))
    import numpy as np
    rnd = [x["mc_auroc"] for x in j["random"]]
    paired.append(dict(paper_id="02", setting="CollecTRI ulm, KnockTF388", intervention="A_remove_eval_PMIDs_approx (signs not rebuilt)",
                       n_I=j["n_I"], n_lost=j["n_lost"], metric="mcAUROC_median", P_O=j["O"][0], P_int=j["A"][0],
                       delta=j["O"][0] - j["A"][0], random_delta_median=j["O"][0] - float(np.median(rnd)),
                       random_delta_min=j["O"][0] - max(rnd), random_delta_max=j["O"][0] - min(rnd), n_random=len(rnd),
                       run_type="additional_condition", run_id="r02_knocktf_reimpl_v1"))
    paired.append(dict(paper_id="02", setting="CollecTRI ulm, KnockTF388", intervention="A_remove_eval_PMIDs_approx (signs not rebuilt)",
                       n_I=j["n_I"], n_lost=j["n_lost"], metric="mean_scaled_rank", P_O=j["O_mean_scaled_rank"], P_int=j["A_mean_scaled_rank"],
                       delta=j["O_mean_scaled_rank"] - j["A_mean_scaled_rank"],
                       random_delta_median=j["O_mean_scaled_rank"] - float(np.median([x["mean_scaled_rank"] for x in j["random"]])),
                       random_delta_min=j["O_mean_scaled_rank"] - max(x["mean_scaled_rank"] for x in j["random"]),
                       random_delta_max=j["O_mean_scaled_rank"] - min(x["mean_scaled_rank"] for x in j["random"]), n_random=len(rnd),
                       run_type="additional_condition", run_id="r02_knocktf_reimpl_v1"))

for name, rows in [("performance", perf), ("exposure", expo), ("paired", paired)]:
    pd.DataFrame(rows).to_csv(T / f"{name}.tsv", sep="\t", index=False)
    print(name, len(rows))
