"""01 (Zhu benchmark): TF own-mRNA baseline extended to all measurable perturbed TFs (supersedes the CollecTRI-source-restricted
selfexpr.py tf_own_mrna rows; old table results/tables/p01_selfexpr.tsv kept).

    /data/conda/envs/rba2-dcp/bin/python scripts/p01/selfmrna_v2.py

For each of the 17 datasets (patched rerun filtered.h5ad, run r01_full_patched_v1; cell sets match the authors' except extend_61):
log1p(normalize_total 1e4) as dcp.py; activity matrix = own mRNA of candidates, candidates = GO:0003700 TFs (01's list) that are
genes of the matrix, plus every perturbed gene of the dataset that is a gene of the matrix. Evaluated with the 01 evaluator
re-implementation (cell AUROC/AP per perturbed TF, Inhibition: lower = perturbed; Activation: higher; NRank/scaled rank over the
same candidate rows = TF identification, reported separately). Perturbed TFs whose gene is not in the matrix are listed as
unmeasured (not scored, not zero-filled). run_type: additional_condition. Outputs: results/tables/p01_selfmrna_v2.tsv,
results/tables/p01_selfmrna_v2_coverage.tsv."""
import sys, glob, pathlib, numpy as np, pandas as pd, scanpy as sc
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "scripts"))
from rba2.p01_eval import evaluate
BASE = "/data/rba2/runs/r01_full_patched_v1/per"
GO = set(pd.read_csv("/data/rba2/src/p01_zhu/dataset/GO-0003700.csv").TF)
files = {}
for f in sorted(glob.glob(f"{BASE}/*/home/TFact/dataset/*/*/filtered.h5ad")):
    p = pathlib.Path(f); ds, typ = p.parent.name, p.parent.parent.name
    files.setdefault(ds, (typ, f))
res, cov = [], []
for ds, (typ, f) in sorted(files.items()):
    ad = sc.read_h5ad(f); ad.var_names_make_unique()
    sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
    obs = ad.obs["gene"].astype(str)
    pert = sorted(set(obs) - {"CTRL"}); genes = set(ad.var_names)
    cands = sorted((GO | set(pert)) & genes)
    X = ad[:, cands].to_df().T
    e = evaluate(X, obs, typ); e["dataset"] = ds; e["impact"] = typ; e["n_candidates"] = len(cands); res.append(e)
    for t in pert:
        cov.append(dict(dataset=ds, tf=t, measured=t in genes, n_cells=int((obs == t).sum()),
                        n_cells_nonzero_own=int((np.asarray(ad[obs == t, t].X.todense() if hasattr(ad.X, "todense") else ad[obs == t, t].X) > 0).sum()) if t in genes else 0))
    print(ds, typ, len(pert), "perturbed;", sum(t in genes for t in pert), "measured;", len(cands), "candidates", flush=True)
R = pd.concat(res); R["perturbation"] = R.tf + "__" + R.dataset; R.insert(0, "run_type", "additional_condition")
R.to_csv(ROOT / "results/tables/p01_selfmrna_v2.tsv", sep="\t", index=False)
pd.DataFrame(cov).to_csv(ROOT / "results/tables/p01_selfmrna_v2_coverage.tsv", sep="\t", index=False)
print(R[["perturbation", "p01_auroc"]].describe())
