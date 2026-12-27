"""01 self-expression intervention (run_type=additional_condition; mechanism analysis with a fixed scorer).
For one dataset: (a) TF own mRNA (log1p-normalised) as the score, (b) ULM CollecTRI (01 net file) as in dcp.py,
(c) ULM with self-edges removed, (d) ULM where every candidate TF's own mRNA is removed from ITS OWN regulon
(identical to (c) for self-edges; kept explicit), all evaluated with the 01 evaluator re-implementation.
Usage: selfexpr.py FILTERED_H5AD OBS_IMPACT(Activation|Inhibition) DATASET OUTDIR
"""
import sys, pathlib, numpy as np, pandas as pd, scanpy as sc, decoupler as dc
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "scripts"))
from rba2.p01_eval import evaluate
h5, impact, name, out = sys.argv[1:5]
ad = sc.read_h5ad(h5); ad.var_names_make_unique()
sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)                     # as dcp.py:47-48
net = pd.read_csv("/data/rba2/src/p01_zhu/dataset/net_collectri_filter.csv")
obs = ad.obs["gene"].astype(str)
res = []
def ev(act, label):
    e = evaluate(act, obs, impact); e["condition"] = label; e["dataset"] = name; e["coverage"] = e.attrs["coverage"]; res.append(e)
X = ad.to_df()
tfs = sorted(set(net["source"]) & set(X.columns))
ev(X[tfs].T, "tf_own_mrna")
for label, n in [("ulm_collectri", net), ("ulm_collectri_no_self", net[net["source"] != net["target"]])]:
    dc.mt.ulm(ad, n, tmin=3)
    ev(ad.obsm["score_ulm"].T.copy(), label)
R = pd.concat(res); R.to_csv(f"{out}/selfexpr_{name}.tsv", sep="\t", index=False)
print(R.drop(columns=["n_tf_rows"]).to_string(index=False))
print("self-edges in net:", int((net.source == net.target).sum()))
