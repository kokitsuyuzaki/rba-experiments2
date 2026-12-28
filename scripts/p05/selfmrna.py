"""05 (TFActProfiler) KD benchmark (Fig 2A-B; RPE1 and K562 essential pseudobulk, as in kd_bench_selfedge.py): TF own-mRNA baseline.

    /data/conda/envs/rba2-dcp/bin/python scripts/p05/selfmrna.py

Same preprocessing as kd_bench_selfedge.py (supplement.py: fold_expr < 1, duplicated genes removed, non-finite->0 for the methods; for own-mRNA non-finite values stay
missing and are dropped by the official metric's NaN removal,
type_p = -1, candidate sources and targets restricted to genes in the matrix). For each net the official dc.bm steps are run
(prune tmin=5, _filter, _sign, decouple ulm). Own-mRNA score of candidate s in experiment e = the signed matrix value of gene s
(the same layer the methods receive), placed in the same experiment x source tensor, evaluated with the official metric
(dc.bm metric "auc": per-experiment max-abs normalisation, pooled AUROC and calibrated AUPRC pi0=0.5).
The perturbed-TF labels (obs source) are not used to build the score matrix.
Conditions: authors' selection (fold_expr < 1); selection removed (all KDs whose TF is a candidate and own gene measured);
excluded only. Nets: TFActProfiler, CollecTRI (Zenodo 8192729), and both without self-edges.
Uncertainty: TF-cluster bootstrap of ulm - own-mRNA, B=1000, seed 20261228 (pooled metrics recomputed per replicate).
COI: the auditor is a co-author of 05. run_type: additional_condition. Output: results/tables/p05_selfmrna.tsv."""
import pathlib, numpy as np, pandas as pd, scanpy as sc, decoupler as dc
from decoupler.bm._pp import _filter, _sign
from decoupler.bm.metric import dict_metric
from decoupler.bm.metric._auc import auroc as _auroc, auprc as _auprc
from decoupler.pp.net import prune
ROOT = pathlib.Path(__file__).resolve().parents[2]; OUT = pathlib.Path("/data/rba2/runs/r05_selfmrna_v1")
tap = pd.read_csv("/data/rba2/src/p05_tfactprofiler/example/TFactprofiler_all.csv")[["source", "target", "weight"]]
col = pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv")[["source", "target", "weight"]]
ns = lambda n: n[n.source != n.target]
NETS = {"TFActProfiler": tap, "CollecTRI": col, "TFActProfiler_noself": ns(tap), "CollecTRI_noself": ns(col)}
AUC = dict_metric["auc"]

def load(f):
    ad = sc.read_h5ad("/data/rba2/raw/p05/replogle_bulk/" + f)
    fold = ad.obs["fold_expr"].copy()
    ad = ad[:, ~ad.var["gene_name"].duplicated()].copy()
    X = np.asarray(ad.X, dtype=float); R = X.copy(); R[~np.isfinite(R)] = np.nan
    X[~np.isfinite(X)] = 0; ad.X = X; ad.layers["own_raw"] = R   # methods: NaN/inf -> 0 as supplement.py; own-mRNA: kept missing
    sym = ad.obs.index.to_series().str.split("_", expand=True)[1].values
    ad.obs = pd.DataFrame({"source": sym, "type_p": -1, "fold_expr": fold.values}, index=ad.obs.index)
    ad.var = pd.DataFrame(index=ad.var["gene_name"].values)
    return ad[ad.obs.source.isin(set(ad.var.index))].copy()

def score(ad, net):
    valid = set(ad.var.index); n = net[net.source.isin(valid) & net.target.isin(valid)]
    n = prune(features=ad.var_names, net=n, tmin=5, verbose=False)
    a, n = _filter(adata=ad.copy(), net=n, sfilt=False, verbose=False); _sign(adata=a)
    dc.mt.decouple(data=a, net=n, verbose=False, layer="tmp", methods=["ulm"], cons=False, tmin=5)
    S = {"ulm": a.obsm["score_ulm"]}
    srcs = S["ulm"].columns
    L = pd.DataFrame(np.asarray(a.layers["own_raw"]) * a.obs["type_p"].to_numpy().reshape(-1, 1), index=a.obs_names, columns=a.var_names)
    S["ownmrna"] = L[srcs]                                  # label-free: depends only on the candidate list and the matrix
    grt = pd.DataFrame(0.0, index=a.obs_names, columns=srcs)
    for e, s in a.obs.source.items():
        if s in srcs: grt.loc[e, s] = 1.0
    return S, grt, a.obs.source

def f_auc_nan(y_true, y_score, pi0=0.5):
    # identical to decoupler.bm.metric f_auc (row max-abs normalisation, flatten, drop NaN, auroc, calibrated auprc),
    # except that its range assert is evaluated after NaN removal (f_auc asserts before dropping NaN and fails on missing own-mRNA)
    norm = np.nanmax(np.abs(y_score), axis=1); norm[norm == 0.0] = 1.0
    ys = (y_score / norm.reshape(-1, 1)).ravel(); yt = y_true.ravel(); ok = ~np.isnan(ys)
    return _auroc(y_true=yt[ok], y_score=ys[ok]), _auprc(y_true=yt[ok], y_score=ys[ok], pi0=pi0)

def metric(S, grt, idx=None):
    out = {}
    for k, v in S.items():
        sv, gv = v.to_numpy(float), grt.to_numpy(float)
        if idx is not None: sv, gv = sv[idx], gv[idx]
        out[k] = f_auc_nan(gv, sv)
    return out

import json
CACHE = OUT / "rows.jsonl"   # completed (cell_line, condition, net) rows; a rerun skips them
rows = [json.loads(l) for l in open(CACHE)] if CACHE.exists() else []
done = {(r["cell_line"], r["condition"], r["net"]) for r in rows}
for cl, f in [("RPE1", "rpe1_normalized_bulk_01.h5ad"), ("K562", "K562_essential_normalized_bulk_01.h5ad")]:
    full = load(f)
    conds = {"authors_selection": full.obs.fold_expr < 1, "selection_removed": full.obs.fold_expr.notna(),
             "excluded_only": full.obs.fold_expr.notna() & ~(full.obs.fold_expr < 1)}
    for cname, msk in conds.items():
        ad = full[msk.values].copy()
        for nname, net in NETS.items():
            if (cl, cname, nname) in done: continue
            try:
                S, grt, src = score(ad, net)
            except AssertionError as err:   # e.g. too few experiments/sources left in a small subset: recorded, not imputed
                rows.append(dict(run_type="additional_condition", cell_line=cl, condition=cname, net=nname, n_experiments=int(ad.n_obs), note=f"not computable: {str(err).splitlines()[0]}"))
                open(CACHE, "a").write(json.dumps(rows[-1]) + "\n"); print(rows[-1], flush=True); continue
            m = metric(S, grt)
            tf = src.to_numpy(); ut = np.unique(tf); g = {u: np.where(tf == u)[0] for u in ut}
            rng = np.random.default_rng(20261228); bs = []
            for _ in range(1000):
                idx = np.concatenate([g[u] for u in rng.choice(ut, len(ut))]); mb = metric(S, grt, idx)
                bs.append((mb["ulm"][0] - mb["ownmrna"][0], mb["ulm"][1] - mb["ownmrna"][1]))
            bs = np.array(bs)
            rows.append(dict(run_type="additional_condition", cell_line=cl, condition=cname, net=nname, n_experiments=len(grt), n_tfs=len(ut),
                             own_missing_frac=float(S["ownmrna"].isna().to_numpy().mean()),
                             n_sources=grt.shape[1], ulm_auroc=m["ulm"][0], ulm_auprc=m["ulm"][1], own_auroc=m["ownmrna"][0], own_auprc=m["ownmrna"][1],
                             diff_auroc=m["ulm"][0] - m["ownmrna"][0], diff_auroc_ci_lo=np.percentile(bs[:, 0], 2.5), diff_auroc_ci_hi=np.percentile(bs[:, 0], 97.5),
                             diff_auprc=m["ulm"][1] - m["ownmrna"][1], diff_auprc_ci_lo=np.percentile(bs[:, 1], 2.5), diff_auprc_ci_hi=np.percentile(bs[:, 1], 97.5)))
            open(CACHE, "a").write(json.dumps({k: (float(v) if isinstance(v, (np.floating,)) else v) for k, v in rows[-1].items()}) + "\n")
            print(pd.Series(rows[-1]).to_dict(), flush=True)
T = pd.DataFrame(rows); T.to_csv(ROOT / "results/tables/p05_selfmrna.tsv", sep="\t", index=False, float_format="%.4f"); T.to_csv(OUT / "p05_selfmrna.tsv", sep="\t", index=False)
