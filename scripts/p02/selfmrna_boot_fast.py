"""02 own-mRNA: study (Pubmed.ID) cluster bootstrap of method - own-mRNA with pooled metrics recomputed per replicate.

    /data/conda/envs/rba2-dcp12/bin/python scripts/p02/selfmrna_boot_fast.py OUTDIR

Uses the same score matrices as selfmrna.py (imported). Per replicate the pooled AUROC and the calibrated AUPRC (pi0 = 0.5,
decoupler 1.2.0 metric functions) are computed on all mirrored (experiment x candidate) entries without negative down-sampling
(the down-sampled mcAUROC has the pooled AUROC as its expectation; calibrated AUPRC is prevalence-adjusted). B=2000, seed 20261228.
Point estimates for the manuscript remain the official mc metrics from selfmrna.py; this script provides the intervals."""
import sys, pathlib, numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import selfmrna as S
from decoupler.metrics import metric_auroc, metric_auprc
OUT = sys.argv[1]; rows = []
sel = S.META["logFC"] < -1
for net_name, net in S.NETS.items():
    for cname, msk in {"authors_selection": sel, "selection_removed": pd.Series(True, index=S.META.index)}.items():
        res, o, om = S.run(S.MAT[msk], S.META[msk], net)
        tf = S.META.loc[o.index, "TF"].to_numpy(); cols = list(res["ownmrna_estimate"].columns)
        Y = np.zeros((len(o), len(cols)), dtype=np.float32)
        for i, t in enumerate(tf): Y[i, cols.index(t)] = 1
        M = {k: (-res[k][cols].to_numpy(np.float32)) for k in ("consensus_estimate", "ulm_estimate", "ownmrna_estimate")}  # sign = -1 mirroring
        pm = S.META.loc[o.index, "Pubmed.ID"].astype(str).to_numpy(); us = np.unique(pm); G = {u: np.where(pm == u)[0] for u in us}
        def m(idx):
            return {k: (metric_auroc(Y[idx], v[idx]), metric_auprc(Y[idx], v[idx], pi0=0.5)) for k, v in M.items()}
        full = m(np.arange(len(o))); rng = np.random.default_rng(20261228); bs = []
        for b in range(2000):
            idx = np.concatenate([G[u] for u in rng.choice(us, len(us))]); r = m(idx)
            bs.append([r[k][j] - r["ownmrna_estimate"][j] for k in ("consensus_estimate", "ulm_estimate") for j in (0, 1)])
        bs = np.array(bs)
        for c, (k, j) in enumerate([(k, j) for k in ("consensus_estimate", "ulm_estimate") for j in (0, 1)]):
            rows.append(dict(run_type="additional_condition", net=net_name, condition=cname, method=k.split("_")[0], metric=["pooled_auroc", "pooled_auprc_pi0.5"][j],
                             method_value=float(full[k][j]), own_value=float(full["ownmrna_estimate"][j]), diff=float(full[k][j] - full["ownmrna_estimate"][j]),
                             ci_lo=float(np.percentile(bs[:, c], 2.5)), ci_hi=float(np.percentile(bs[:, c], 97.5)), frac_boot_gt0=float((bs[:, c] > 0).mean()),
                             n_experiments=len(o), n_studies=len(us), n_sources=len(cols), B=2000, seed=20261228))
        print(pd.DataFrame(rows[-4:]).to_string(), flush=True)
T = pd.DataFrame(rows); T.to_csv(f"{OUT}/selfmrna_boot_fast.tsv", sep="\t", index=False)
T.to_csv(pathlib.Path(__file__).resolve().parents[2] / "results/tables/p02_selfmrna_boot.tsv", sep="\t", index=False, float_format="%.4f")
