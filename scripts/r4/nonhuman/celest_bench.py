"""nonhuman_celest additional condition, step 3: CelEsT (mlm/ulm/wsum) vs own-mRNA on GEO-count DESeq2 statistics.

Mirrors the CelEsT benchmark: DE stat per experiment, OE experiments sign-reversed, NA -> 0 for the method input
(as in the authors' 01_Benchmark_DE_stats.R), decoupler methods with the published CelEsT network, perturbation sign -1
(score = -activity), pooled AUROC and calibrated AUPRC (decoupler metric, pi0=0.5) over experiment x network-TF pairs.
Own-mRNA = -(own-gene DE stat after the OE flip); NaN (unmeasured / DESeq2 NA) is never zero-filled: those pairs are
dropped for all methods in the pair-common set, and counted.
Run: nice -n 10 /data/conda/envs/rba2-dcp/bin/python -I scripts/r4/nonhuman/celest_bench.py
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import decoupler as dc

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "scripts"))
from rba2.selfmrna import own_score_matrix, rank_of_true, paired_bootstrap, label_permutation_invariant  # noqa
from decoupler.bm.metric._auc import auroc as dc_auroc, auprc as dc_auprc  # noqa

D = Path("/data/rba2/runs/r4_nonhuman_v1/celest")
NET = pd.read_csv("/data/rba2/raw/r4/nonhuman/celest_app_grn/CelEsT_GRN.txt", sep="\t")
B, SEED = 2000, 20261228


def stratum(row):
    if row["mode"] == "overexpression":
        return "OE"
    return {"RNAi": "LoF_RNAi", "mutant": "LoF_mutant", "mutation": "LoF_mutant", "degron": "LoF_degron"}[row["method"]]


def pooled(scores: pd.DataFrame, truth: pd.Series, mask: pd.DataFrame | None = None):
    """scores: experiments x TFs (higher = more perturbed). Pooled AUROC / calibrated AUPRC."""
    y = pd.DataFrame(False, index=scores.index, columns=scores.columns)
    for e, tf in truth.items():
        y.loc[e, tf] = True
    m = scores.notna() if mask is None else mask
    yt, ys = y.values[m.values], scores.values[m.values]
    return dc_auroc(yt, ys.astype(float)), dc_auprc(yt, ys.astype(float)), int(yt.sum()), int((~yt).sum())


def main():
    st = pd.read_csv(D / "experiment_status.tsv", sep="\t")
    st = st[st.status == "used"].set_index("experiment")
    de = pd.read_csv(D / "de_stat.tsv", sep="\t", index_col=0)  # genes x experiments
    de = de[[c for c in de.columns if c in st.index]]
    oe = [e for e in de.columns if st.loc[e, "mode"] == "overexpression"]
    de[oe] = -de[oe]
    X = de.T.fillna(0.0)  # method input, as in the original pipeline
    tfs = sorted(set(NET.source))
    res = {}
    for name, fn in [("mlm", dc.mt.mlm), ("ulm", dc.mt.ulm), ("wsum", lambda **k: dc.mt.waggr(fun="wsum", times=0, **k))]:
        out = fn(data=X, net=NET, tmin=5)
        es = out[0] if isinstance(out, tuple) else out
        res[name] = -es  # sign = -1 for every experiment (OE already flipped)
    cand = sorted(set.intersection(*[set(v.columns) for v in res.values()]))
    keep = [e for e in X.index if st.loc[e, "tf_gseq"] in cand]
    truth = pd.Series({e: st.loc[e, "tf_gseq"] for e in keep})
    # own-mRNA score matrix: built without labels
    build = lambda expr, c: own_score_matrix(expr, c)  # noqa: E731
    assert label_permutation_invariant(build, de[keep], cand, truth.to_dict())
    own = -own_score_matrix(de[keep], cand).T  # experiments x TFs, NaN kept
    scores = {k: v.loc[keep, cand] for k, v in res.items()}
    scores["own_mRNA"] = own
    common = own.notna()
    n_pairs_total = common.size
    n_drop = int((~common).sum().sum())
    true_unmeasured = [e for e in keep if pd.isna(own.loc[e, truth[e]])]
    groups = pd.Series({e: st.loc[e, "gse"] for e in keep})
    strat = pd.Series({e: stratum(st.loc[e]) for e in keep})
    rows = []

    def summarise(label, exps):
        exps = [e for e in exps if e not in true_unmeasured]
        if not exps:
            return
        msk = common.loc[exps]
        base = {k: pooled(v.loc[exps], truth[exps], msk) for k, v in scores.items()}
        full = {k: pooled(v.loc[exps], truth[exps]) for k, v in scores.items() if k != "own_mRNA"}
        gs = groups[exps].unique()
        rng = np.random.default_rng(SEED)
        bs = {k: [] for k in scores if k != "own_mRNA"}
        if len(gs) >= 5:
            idx = {g: [e for e in exps if groups[e] == g] for g in gs}
            for _ in range(B):
                pick = np.concatenate([idx[g] for g in rng.choice(gs, len(gs))])
                sub = {k: v.loc[pick].reset_index(drop=True) for k, v in scores.items()}
                t = truth[pick].reset_index(drop=True); mk = common.loc[pick].reset_index(drop=True)
                o = pooled(sub["own_mRNA"], t, mk)[0]
                for k in bs:
                    bs[k].append(pooled(sub[k], t, mk)[0] - o)
        for k in bs:
            lo, hi = (np.percentile(bs[k], [2.5, 97.5]) if bs[k] else (np.nan, np.nan))
            rows.append(dict(stratum=label, metric="pooled_AUROC", method=k, method_value=base[k][0],
                             own_value=base["own_mRNA"][0], diff=base[k][0] - base["own_mRNA"][0], ci_lo=lo, ci_hi=hi,
                             n_experiments=len(exps), n_gse=len(gs), n_tp=base[k][2], n_tn=base[k][3],
                             method_value_allpairs=full[k][0]))
            rows.append(dict(stratum=label, metric="pooled_AUPRC_calibrated", method=k, method_value=base[k][1],
                             own_value=base["own_mRNA"][1], diff=base[k][1] - base["own_mRNA"][1], ci_lo=np.nan,
                             ci_hi=np.nan, n_experiments=len(exps), n_gse=len(gs), n_tp=base[k][2], n_tn=base[k][3],
                             method_value_allpairs=full[k][1]))
    summarise("all", keep)
    for s in sorted(strat.unique()):
        summarise(s, list(strat.index[strat == s]))
    pooled_tab = pd.DataFrame(rows)
    # per-experiment scaled rank among pair-common candidates
    per = []
    for e in keep:
        cands = list(common.columns[common.loc[e]])
        r = {k: rank_of_true(v.loc[e, cands], truth[e], 1)["scaled"] for k, v in scores.items()}
        per.append(dict(experiment=e, gse=groups[e], tf=st.loc[e, "tf"], tf_gseq=truth[e], stratum=strat[e],
                        method_S2=st.loc[e, "method"], k=len(cands),
                        own_stat_flipped=float(de.loc[truth[e], e]) if truth[e] in de.index else np.nan,
                        **{f"scaled_{k}": v for k, v in r.items()}))
    per = pd.DataFrame(per)
    rk = []
    for label, sub in [("all", per)] + [(s, per[per.stratum == s]) for s in sorted(per.stratum.unique())]:
        sub = sub.dropna(subset=["scaled_own_mRNA"])
        for k in ("mlm", "ulm", "wsum"):
            d = sub[f"scaled_{k}"] - sub["scaled_own_mRNA"]
            mean, lo, hi, ng = paired_bootstrap(d, sub.gse, B=B, seed=SEED)
            rk.append(dict(stratum=label, metric="mean_scaled_rank", method=k, method_value=sub[f"scaled_{k}"].mean(),
                           own_value=sub["scaled_own_mRNA"].mean(), diff=mean, ci_lo=lo, ci_hi=hi,
                           n_experiments=len(sub), n_gse=ng, wins=int((d > 0).sum()), ties=int((d == 0).sum()),
                           losses=int((d < 0).sum())))
    rk = pd.DataFrame(rk)
    meta = dict(n_experiments_used=len(keep), n_tf=truth.nunique(), n_candidates=len(cand), n_pairs_total=n_pairs_total,
                n_pairs_dropped_own_nan=n_drop, true_tf_unmeasured=";".join(true_unmeasured),
                experiments_tf_not_in_net=";".join(sorted(set(X.index) - set(keep))))
    pooled_tab.to_csv(D / "pooled_metrics.tsv", sep="\t", index=False)
    rk.to_csv(D / "rank_metrics.tsv", sep="\t", index=False)
    per.to_csv(D / "per_experiment.tsv", sep="\t", index=False)
    pd.Series(meta).to_csv(D / "meta.tsv", sep="\t", header=False)
    pd.set_option("display.width", 250)
    print(pd.Series(meta)); print(pooled_tab.round(3).to_string()); print(rk.round(3).to_string())


if __name__ == "__main__":
    main()
