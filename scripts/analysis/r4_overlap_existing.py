"""Round 4: which evaluation units of each new candidate are already in the first-round studies.

Existing pairs (TF, series): DoRothEA B1 (07), decoupleR RNA set (08), all KnockTF v1 profiles (02, and
via GEO/PMID notes), plus single-cell series used by 01/03/04 (GSE127202, GSE90063). Pairs are compared
on (TF, GEO series); when a candidate's source is not a GEO series the pair is 'unknown', never 'new'.
"""
import pathlib, re
import pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"; RUN = pathlib.Path("/data/rba2/runs")
b1 = [l.strip() for l in open(RUN / "r07_b1_reaggregate_v1/B1_experiments.txt") if l.strip()]
ex = {(i.split(".")[0], i.split(".")[1].split("-")[0]) for i in b1}
m8 = pd.read_csv(RUN / "r08_selfmrna_v1/rna_meta.tsv", sep="\t"); ex |= set(zip(m8.target, m8.accession))
k = pd.read_csv("/data/rba2/raw/p02/zenodo_7035528/knockTF_meta.csv", index_col=0)
gse_col = [c for c in k.columns if k[c].astype(str).str.contains(r"^GSE\d+", regex=True).mean() > 0.3]
if gse_col: ex |= set(zip(k.TF, k[gse_col[0]].astype(str)))
SC = {"GSE127202", "GSE90063"}
O = pd.read_csv(T / "r4_overlap_map.tsv", sep="\t")
def gse(r):
    for c in ["accession", "source_study", "notes"]:
        m = re.search(r"GSE\d+", str(r.get(c, "")))
        if m: return m.group(0)
    return None
O["gse"] = O.apply(gse, axis=1)
def status(r):
    if r.gse is None: return "unknown"
    if r.gse in SC: return "existing"
    return "existing" if (str(r.tf), r.gse) in ex else "new"
O["vs_first_round"] = O.apply(status, axis=1)
O.to_csv(T / "r4_overlap_map.tsv", sep="\t", index=False)
g = O.drop_duplicates(["candidate_id", "tf", "gse", "contrast_id"]).groupby(["candidate_id", "vs_first_round"]).size().unstack(fill_value=0)
g["n_source_series"] = O.groupby("candidate_id").gse.nunique()
g["n_new_series"] = O[O.vs_first_round == "new"].groupby("candidate_id").gse.nunique()
g = g.fillna(0).astype(int); g.to_csv(T / "r4_overlap_summary.tsv", sep="\t"); print(g.to_string()); print("knockTF GSE column:", gse_col)
