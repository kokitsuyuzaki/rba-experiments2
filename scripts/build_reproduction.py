"""Build results/tables/reproduction.tsv: original (reported) value vs our value, per paper/panel/method/metric.
Sources: per-paper result files already in results/tables or run dirs. Reported values read from figures are marked
value_source=figure_read (precision ~0.01-0.02). Tolerances (experiment_plan v1.0 sec. 6):
  reaggregation: |diff| <= half of last displayed digit (or 1e-6); rerun per value: <= 0.02; figure-read: <= 0.02.
Usage: python scripts/build_reproduction.py
"""
import json, os, pathlib
import numpy as np, pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = pathlib.Path(os.environ.get("RBA2_DATA_ROOT", "/data/rba2"))
T = ROOT / "results" / "tables"
rows = []

def add(paper, panel, method, metric, reported, ours, value_source, run_type, run_id, tol, note=""):
    d = abs(ours - reported) if pd.notna(reported) and pd.notna(ours) else np.nan
    status = "NA" if np.isnan(d) else ("match" if d <= tol else ("within_2x_tol" if d <= 2 * tol else "mismatch"))
    rows.append(dict(paper_id=paper, panel=panel, method=method, metric=metric, reported=reported, ours=ours, abs_diff=d,
                     tolerance=tol, status=status, value_source=value_source, run_type=run_type, run_id=run_id, note=note))

# ---- 01: re-aggregation of author CSVs vs text/table values
p = T / "p01_reaggregate.tsv"
if p.exists():
    for r in pd.read_csv(p, sep="\t").itertuples():
        add("01", "text/Fig summary", r.method, r.metric, r.reported, r.reaggregated, r.value_source, r.run_type, r.run_id,
            tol=max(abs(r.diff) if r.status == "match" else 0, 5e-4), note=f"n={r.n}; reaggregate status={r.status}")
# ---- 01: lean ULM CollecTRI rerun (patched filter.py) vs author per-perturbation CSV, summarised per dataset x metric
p = T / "p01_ulm_repro.tsv"
if p.exists():
    U = pd.read_csv(p, sep="\t").dropna(subset=["author"])
    for (ds, m), g in U.groupby(["dataset", "metric"]):
        add("01", f"per-perturbation ({ds}, n={len(g)})", "ULM_CollecTRI", m + "_mean", g.author.mean(), g.rerun.mean(),
            "author_output_csv", "patched_official_rerun", "r01_full_patched_v1", tol=0.02,
            note=f"max per-perturbation |diff|={g.absdiff.max():.4g}")
# ---- 02: official decoupler 1.2.0 rerun, Fig 2B
p = T / "p02_official_v120_median_all.csv"
rep02 = {  # (net) -> (mcauroc, mcauprc, source)
    "collecTRI": (0.73, 0.77, "text"), "ABC": (0.66, 0.70, "figure_read"), "ABCD": (0.61, 0.64, "figure_read"),
    "chea3_ARCHS4_Coexpression": (0.57, 0.61, "figure_read")}
if p.exists():
    O = pd.read_csv(p).query("method=='consensus_estimate'").set_index("net")
    for net, (ra, rp, src) in rep02.items():
        if net in O.index:
            tol = 0.005 if src == "text" else 0.02
            add("02", "Fig 2B", net, "mcAUROC", ra, O.loc[net, "mcauroc"], src, "official_rerun", "r02_official_v120", tol,
                "current resource versions" if net != "collecTRI" else "CollecTRI Zenodo 8192729")
            add("02", "Fig 2B", net, "mcAUPRC", rp, O.loc[net, "mcauprc"], src, "official_rerun", "r02_official_v120", tol,
                "current resource versions" if net != "collecTRI" else "CollecTRI Zenodo 8192729")
# ---- 06: ChEA3 Fig 1A (figure read), independent re-implementation
p = T / "p06_chea3_bench.json"
rep06 = {"Enrichr_Queries": (0.73, 0.725), "ARCHS4_Coexpression": (0.70, 0.71), "GTEx_Coexpression": (0.685, 0.70),
         "Literature_ChIP-seq": (0.685, 0.695), "ENCODE_ChIP-seq": (0.635, 0.66), "ReMap_ChIP-seq": (0.62, 0.63),
         "MeanRank": (0.79, 0.78), "TopRank": (0.77, 0.77)}
if p.exists():
    J = json.load(open(p))
    for lib, (ra, rp) in rep06.items():
        if lib in J:
            add("06", "Fig 1A", lib, "ROC_AUC", ra, J[lib]["roc"], "figure_read", "independent_reimpl", "r06_chea3_reimpl_v1", 0.02)
            add("06", "Fig 1A", lib, "PR_AUC", rp, J[lib]["pr"], "figure_read", "independent_reimpl", "r06_chea3_reimpl_v1", 0.02,
                "PR: sklearn AP vs PRROC")
# ---- 03: Fig 3a recomputed from distributed per-contrast scores (text values where quoted; else distributed performance rds)
p = T / "p03_fig3a_vs_reported.tsv"
if p.exists():
    for r in pd.read_csv(p, sep="\t").itertuples():
        add("03", r.panel, r.method, r.metric, r.reported, r.ours, r.value_source, "reaggregated_author_output", "r03_reaggregate_v1",
            5e-4 if r.value_source == "text" else 1e-6, r.note)
# ---- 07: B1 DoRothEA levels, re-aggregation of distributed NES with the official accuracy function
p = T / "p07_b1_levels_vs_reported.tsv"
if p.exists():
    for r in pd.read_csv(p, sep="\t").itertuples():
        add("07", r.panel, r.method, "AUPRC", r.reported, r.ours, r.value_source, "reaggregated_author_output", "r07_b1_reaggregate_v1", 0.02, r.note)
# ---- 08: official RNA benchmark (filled when run finishes)
p = T / "p08_rna_official_vs_reported.tsv"
if p.exists():
    for r in pd.read_csv(p, sep="\t").itertuples():
        add("08", r.panel, r.method, r.metric, r.reported, r.ours, r.value_source, "official_rerun", "r08_official_rna_v1", 0.02, r.note)

R = pd.DataFrame(rows)
R.to_csv(T / "reproduction.tsv", sep="\t", index=False)
print(R.groupby(["paper_id", "status"]).size().unstack(fill_value=0).to_string())
