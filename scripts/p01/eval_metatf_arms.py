"""Evaluate metaTF Merge route-C arms (r01_metatf_crestrict_v1) with the 01 evaluator re-implementation."""
import sys, glob, pathlib, pandas as pd, anndata as ad
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from rba2.p01_eval import evaluate
RUN = "/data/rba2/runs/r01_metatf_crestrict_v1"
a = ad.read_h5ad("/data/rba2/runs/r01_dox_patched_v1/home/TFact/dataset/Inhibition/Dox/filtered.h5ad", backed="r")
obs = a.obs["gene"]
res = []
for f in sorted(glob.glob(f"{RUN}/Dox_*_act.csv")):
    arm = f.split("Dox_")[1].replace("_act.csv", "")
    act = pd.read_csv(f, index_col=0)
    if act.shape[0] == len(obs) and set(act.index) == set(obs.index): act = act.T   # need TF x cell
    e = evaluate(act, obs, "Inhibition"); e["arm"] = arm; res.append(e)
R = pd.concat(res); R.to_csv(f"{RUN}/eval_arms.tsv", sep="\t", index=False)
print(R.to_string())
