"""C013: run dc.benchmark() exactly as the original scripts (authors' selection) and save the per-iteration table for comparison
with Zenodo 13861224 '*_comparison_benchmark.tsv' (official_rerun; env changes: input paths only).

    NUMBA_NUM_THREADS=4 nice -n 10 /data/conda/envs/rba2-c013-dcp15/bin/python scripts/r4/c013/repro_check.py NETDIR OUTDIR
"""
import sys, os
import pandas as pd, decoupler as dc
NETDIR, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
Z = "/data/rba2/raw/p02/zenodo_7035528/"
mat0 = pd.read_csv(Z + "knockTF_expr.csv", index_col=0); obs0 = pd.read_csv(Z + "knockTF_meta.csv", index_col=0)
NETS = ["S2Mb", "M2Kb", "S100Kb", "M100Kb", "ChIP-Atlas", "CollecTri", "Dorothea", "RegNet", "TRRUST"]
for cell in ["K562", "MCF7", "HepG2"]:
    msk = (obs0["logFC"] < -1) & (obs0["Biosample.Name"] == cell)
    mat, obs = mat0[msk], obs0[msk]
    nets = {n: pd.read_csv(f"{NETDIR}/{cell}__{n}.tsv.gz", sep="\t") for n in NETS}
    kws = {n: {"min_n": 5, "weight": None} for n in NETS}
    if cell == "MCF7":
        kws["RegNet"]["min_n"] = 11
    extra = {"min_exp": 2} if cell == "HepG2" else {}
    df = dc.benchmark(mat, obs, nets, perturb="TF", sign=-1, verbose=False, decouple_kws=kws, **extra)
    df.to_csv(f"{OUT}/{cell.lower()}_comparison_benchmark_rerun.tsv.gz", sep="\t", index=False)
    print(cell, df[df.method == "consensus_estimate"].groupby(["net", "metric"]).score.mean().unstack().round(4), flush=True)
