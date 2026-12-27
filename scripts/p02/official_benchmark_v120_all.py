"""02 Fig 2B official benchmark (decoupler 1.2.0) with comparator networks rebuilt per scripts/helper/get_networks.R:
DoRothEA ABC/ABCD (decoupleR 2.16 get_dorothea -> CURRENT OmniPath version, not the 2023 snapshot; recorded),
ChEA3 6 libraries (GMT from maayanlab.cloud, get_chea3 logic: TF name = prefix, unify_chea3_names, weight 1, filter_for_TFs).
RegNetwork / Pathway Commons not yet rebuilt. Usage: python official_benchmark_v120_all.py OUTDIR"""
import sys, pandas as pd, numpy as np, decoupler as dc
OUT = sys.argv[1]; N = "/data/rba2/raw/p02/networks/"; G = "/data/rba2/raw/literature/06/chea3_gmt/"
Z = "/data/rba2/raw/p02/zenodo_7035528/"
mat = pd.read_csv(Z + "knockTF_expr.csv", index_col=0); obs = pd.read_csv(Z + "knockTF_meta.csv", index_col=0)
msk = obs["logFC"] < -1; mat = mat[msk]; obs = obs[msk]
cat = pd.read_csv(N + "TF_category.csv", sep=";"); tfset = set(cat.iloc[:, 0])
def unify(t):
    if t.startswith("NKX") and "-" not in t: t = t[:-1] + "-" + t[-1]
    return {"ZNF875": "HKR1", "TBXT": "T", "CBLL2": "ZNF645", "ZNF788P": "ZNF788", "ZUP1": "ZUFSP"}.get(t, t)
nets = {"collecTRI": pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv"),
        "ABC": pd.read_csv(N + "filtered_dorothea_ABC.csv"), "ABCD": pd.read_csv(N + "filtered_dorothea_ABCD.csv")}
for L in ["ARCHS4_Coexpression", "ENCODE_ChIP-seq", "Enrichr_Queries", "GTEx_Coexpression", "Literature_ChIP-seq", "ReMap_ChIP-seq"]:
    rows = []
    for l in open(G + L + ".gmt"):
        p = [x for x in l.rstrip("\n").split("\t")]; tf = unify(p[0].split("_")[0])
        rows += [(tf, t) for t in p[1:] if t]
    df = pd.DataFrame(rows, columns=["source", "target"]).drop_duplicates(); df["weight"] = 1.0
    nets["chea3_" + L] = df[df["source"].isin(tfset)]
for k, v in nets.items(): print(k, v.shape, v["source"].nunique())
kws = {k: {"methods": "ulm"} for k in nets}
df = dc.benchmark(mat, obs, nets, perturb="TF", sign=-1, verbose=False, decouple_kws=kws)
df.to_csv(f"{OUT}/benchmark_res_all.csv")
s = df.groupby(["net", "method", "metric"])["score"].median().unstack(); print(s.round(4).to_string()); s.to_csv(f"{OUT}/benchmark_median_all.csv")
