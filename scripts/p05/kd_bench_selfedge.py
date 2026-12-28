"""05 headline KD benchmark (Fig 2A-B), re-run with the shipped supplement.py preprocessing on Replogle 2022 pseudobulk
(RPE1, K562 essential; HepG2/Jurkat not run), decoupler-py 2.1.1 dc.bm.benchmark. Test of lead S1 (self-edge leverage) and T2:
nets = CollecTRI, TFActProfiler, TFActProfiler without self-edges, TFActProfiler- (weights dropped -> 1), TFActProfiler- without
self-edges, CollecTRI without self-edges. Methods ulm, zscore (waggr/udt/mdt/gsea/gsva not run: cost).
Deviation: valid_symbols (GRCh38 gene table) not shipped -> genes present in the matrix. CollecTRI = Zenodo 8192729 file (05 used
decoupleR 2.1.1's omnipath download). run_type: official_rerun-like preprocessing + additional_condition arms.
Usage: kd_bench_selfedge.py OUTDIR"""
import sys, numpy as np, pandas as pd, scanpy as sc, decoupler as dc
out = sys.argv[1]
tap = pd.read_csv("/data/rba2/src/p05_tfactprofiler/example/TFactprofiler_all.csv")[["source", "target", "weight"]]
col = pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv")[["source", "target", "weight"]]
ns = lambda n: n[n.source != n.target]
nets = {"CollecTRI": col, "CollecTRI_noself": ns(col), "TFActProfiler": tap, "TFActProfiler_noself": ns(tap),
        "TFActProfiler-": tap.drop(columns="weight"), "TFActProfiler-_noself": ns(tap).drop(columns="weight")}
res = []
for cl, f in [("RPE1", "rpe1_normalized_bulk_01.h5ad"), ("K562", "K562_essential_normalized_bulk_01.h5ad")]:
    ad = sc.read_h5ad("/data/rba2/raw/p05/replogle_bulk/" + f)
    ad = ad[ad.obs["fold_expr"] < 1].copy(); ad = ad[:, ~ad.var["gene_name"].duplicated()].copy()
    X = np.asarray(ad.X); X[~np.isfinite(X)] = 0; ad.X = X
    sym = ad.obs.index.to_series().str.split("_", expand=True)[1].values
    ad.obs = pd.DataFrame({"source": sym, "type_p": -1}, index=ad.obs.index)
    ad.var = pd.DataFrame(index=ad.var["gene_name"].values)
    valid = set(ad.var.index); ad = ad[ad.obs.source.isin(valid)].copy()
    nn = {k: v[v.source.isin(valid) & v.target.isin(valid)] for k, v in nets.items()}
    print(cl, ad.shape, {k: (len(v), v.source.nunique()) for k, v in nn.items()}, flush=True)
    df = dc.bm.benchmark(adata=ad, net=nn, kws_decouple={"cons": False, "methods": ["ulm", "zscore"]}, verbose=False)
    df["cell_line"] = cl; df["n_exp"] = ad.n_obs; res.append(df)
R = pd.concat(res); R.to_csv(f"{out}/kd_bench_selfedge.tsv", sep="\t", index=False); print(R.to_string())
