"""05 KD benchmark: TF-cluster bootstrap CIs (B=1000) for AUROC differences between nets (ulm only).
Pooled AUROC as in decoupler benchmark (rows = KD experiments, cols = sources in the net, positive = perturbed TF, score sign flipped).
Fixed experiment set: KDs whose TF is a source in all compared nets. Usage: kd_bench_bootstrap.py OUTDIR"""
import sys, numpy as np, pandas as pd, scanpy as sc, decoupler as dc
from sklearn.metrics import roc_auc_score
out = sys.argv[1]
tap = pd.read_csv("/data/rba2/src/p05_tfactprofiler/example/TFactprofiler_all.csv")[["source", "target", "weight"]]
col = pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv")[["source", "target", "weight"]]
ns = lambda n: n[n.source != n.target]; uw = lambda n: n.assign(weight=1.0)
nets = {"CollecTRI": col, "CollecTRI_noself": ns(col), "TFActProfiler": tap, "TFActProfiler_noself": ns(tap),
        "TFActProfiler-": uw(tap), "TFActProfiler-_noself": uw(ns(tap))}
comps = [("TFActProfiler", "CollecTRI"), ("TFActProfiler_noself", "CollecTRI_noself"), ("TFActProfiler", "TFActProfiler-"),
         ("TFActProfiler_noself", "TFActProfiler-_noself"), ("TFActProfiler", "TFActProfiler_noself"), ("CollecTRI", "CollecTRI_noself")]
rows = []; rng = np.random.default_rng(3)
for cl, f in [("RPE1", "rpe1_normalized_bulk_01.h5ad"), ("K562", "K562_essential_normalized_bulk_01.h5ad")]:
    ad = sc.read_h5ad("/data/rba2/raw/p05/replogle_bulk/" + f)
    ad = ad[ad.obs["fold_expr"] < 1].copy(); ad = ad[:, ~ad.var["gene_name"].duplicated()].copy()
    X = np.asarray(ad.X); X[~np.isfinite(X)] = 0
    tf = ad.obs.index.to_series().str.split("_", expand=True)[1].values
    M = pd.DataFrame(X, index=ad.obs.index, columns=ad.var["gene_name"].values)
    S = {}
    for k, n in nets.items():
        e = dc.mt.ulm(data=M, net=n, tmin=5, verbose=False); S[k] = -(e[0] if isinstance(e, tuple) else e)
    for a, b in comps:
        keep = np.array([t in S[a].columns and t in S[b].columns for t in tf]); rows_i = np.where(keep)[0]
        def auc(k, idx):
            E = S[k].iloc[idx].to_numpy(); cols = list(S[k].columns); y = np.zeros_like(E)
            for j, i in enumerate(idx): y[j, cols.index(tf[i])] = 1
            s, t = E.ravel(), y.ravel(); ok = np.isfinite(s); return roc_auc_score(t[ok], s[ok])
        d0 = auc(a, rows_i) - auc(b, rows_i)
        g = pd.Series(rows_i).groupby(tf[rows_i]).apply(list).to_dict(); ut = list(g); bs = []
        for _ in range(1000):
            idx = np.concatenate([g[u] for u in rng.choice(ut, len(ut))]); bs.append(auc(a, idx) - auc(b, idx))
        rows.append(dict(cell_line=cl, arm=a, comparator=b, n_exp=len(rows_i), n_tf=len(ut), auroc_arm=auc(a, rows_i), auroc_comp=auc(b, rows_i),
                         diff=d0, ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5), run_type="additional_condition", run_id="r05_kd_selfedge_v1"))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(f"{out}/kd_bench_bootstrap.tsv", sep="\t", index=False)
