"""01 + 05: TFActProfiler as an ADDED comparator (not part of 01's original 8 methods), same input/ULM/evaluator.
Arms: CollecTRI (01 net file) ULM [control], TFActProfiler_all ULM, TFActProfiler_all without self-edges ULM.
run_type = additional_condition. Usage: added_comparators.py FILTERED_H5AD IMPACT DATASET OUTDIR"""
import sys, pathlib, pandas as pd, scanpy as sc, decoupler as dc
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "scripts"))
from rba2.p01_eval import evaluate
h5, impact, name, out = sys.argv[1:5]
ad = sc.read_h5ad(h5); ad.var_names_make_unique(); sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
obs = ad.obs["gene"].astype(str)
tap = pd.read_csv("/data/rba2/src/p05_tfactprofiler/example/TFactprofiler_all.csv")
res = []
for label, n in [("ulm_tfactprofiler_all", tap), ("ulm_tfactprofiler_all_no_self", tap[tap.source != tap.target])]:
    dc.mt.ulm(ad, n, tmin=3)
    e = evaluate(ad.obsm["score_ulm"].T.copy(), obs, impact); e["condition"] = label; e["dataset"] = name; e["coverage"] = e.attrs["coverage"]; res.append(e)
R = pd.concat(res); R.to_csv(f"{out}/added_{name}.tsv", sep="\t", index=False); print(R.to_string(index=False))
