"""02 official benchmark call (decoupler 1.2.0), cells 7, 9, 12 (CollecTRI part), 17, 26, 27 of
scripts/benchmark/02_benchmark.ipynb. CollecTRI file: Zenodo 8192729 CollecTRI_regulons.csv (output/CollecTRI_GRN.csv not in repo).
run_type = official_rerun (env: input path substitution only). Usage: python official_benchmark_v120.py OUTDIR"""
import sys, pandas as pd, numpy as np, decoupler as dc
OUT = sys.argv[1]; print("decoupler", dc.__version__)
Z = "/data/rba2/raw/p02/zenodo_7035528/"
mat = pd.read_csv(Z + "knockTF_expr.csv", index_col=0); obs = pd.read_csv(Z + "knockTF_meta.csv", index_col=0)
msk = obs["logFC"] < -1; mat = mat[msk]; obs = obs[msk]; print(mat.shape, obs.shape, pd.unique(obs["TF"].values).shape)
collecTRI = pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv")
np.random.seed(0)  # shuffle_net has no seed in the original; fixed here and recorded
collecTRI_rand = dc.shuffle_net(collecTRI, target="target", weight="weight").drop_duplicates(["source", "target"])
ag = collecTRI.copy(); ag["weight"] = 1
pm = collecTRI.copy(); pm["weight"] = pm["weight"].where(pm["sign_decision"].isin(["PMID"]), 1)
rep = collecTRI.copy(); rep["weight"] = rep["weight"].where(rep["sign_decision"] != "default activation", -1)
nets = {"collecTRI": collecTRI, "rand": collecTRI_rand, "collecTRI_agnostic": ag, "collecTRI_PMID": pm, "collecTRI_repression": rep}
kws = {k: {"methods": "ulm"} for k in nets}
df = dc.benchmark(mat, obs, nets, perturb="TF", sign=-1, verbose=True, decouple_kws=kws)
df.to_csv(f"{OUT}/benchmark_res.csv")
s = df.groupby(["net", "method", "metric"])["score"].median().unstack()
print(s.round(4).to_string()); s.to_csv(f"{OUT}/benchmark_median.csv")
