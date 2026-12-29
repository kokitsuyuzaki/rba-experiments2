"""C013: paired study-level bootstrap and per-unit values for method - own-mRNA (pooled MC-AUPRC / MC-AUROC, decoupler 1.5.0 metrics).

    NUMBA_NUM_THREADS=4 nice -n 10 /data/conda/envs/rba2-c013-dcp15/bin/python scripts/r4/c013/bootstrap.py RUNDIR [B]

Reads RUNDIR/long_{cell}_{cond}_{net}.tsv.gz (pair-common sets from run_benchmark.py).
Pooled metric = decoupler 1.5.0 metric_mc* on the experiments x candidates vector, sorted by (experiment, source) exactly like
get_performances (checked: equals summary.tsv). Source study: Pubmed.ID; ENCODE rows (Data.Source == ENCODE) form one study 'ENCODE';
non-ENCODE rows with Pubmed.ID '-' use Profile.ID. Sensitivity unit: Profile.ID (GSE / ENCSR).
Bootstrap: B=2000, seed 20261228; each replicate draws studies with replacement, concatenates their experiments (numpy, draw order), recomputes
both methods' MC means with n_iter=100 (seed = replicate index; same negatives for both methods), records the difference.
Fewer than 5 studies -> no interval (per-study / per-experiment values only).
"""
import sys, glob, os, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c013_common import own_matrix, study_key
from decoupler.metrics import metric_mcauroc, metric_mcauprc, metric_auroc, metric_auprc

RUN = sys.argv[1]; B = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
ONLY = sys.argv[3].split(",") if len(sys.argv) > 3 else None   # optional cell subset; outputs suffixed _<cells>
SUF = ("_" + "_".join(ONLY)) if ONLY else ""
SEED = 20261228
PRIMARY = {"K562": ["M2Kb", "CollecTri"], "MCF7": ["M2Kb", "CollecTri"], "HepG2": ["M2Kb", "ChIP-Atlas"]}



def pooled(lt, col, n_iter=1000, seed=42):
    d = lt.sort_values(["experiment", "source"]).dropna(subset=[col, "own"])
    y = d.grt.values.astype(np.float32); s = d[col].values.astype(np.float32)
    return dict(mcauprc=float(np.mean(metric_mcauprc(y, s, n_iter=n_iter, seed=seed))),
                mcauroc=float(np.mean(metric_mcauroc(y, s, n_iter=n_iter, seed=seed))))


def scaled_rank(lt, col):
    from scipy.stats import rankdata
    out = {}
    for e, d in lt.groupby("experiment"):
        d = d.dropna(subset=[col])
        if d.grt.sum() != 1 or len(d) < 2:
            out[e] = np.nan; continue
        r = rankdata(-d[col].values, method="average")[int(np.where(d.grt.values == 1)[0][0])]
        out[e] = (len(d) - r) / (len(d) - 1)
    return pd.Series(out)


def boot(lt, col, unit, B):
    """numpy implementation: per-unit arrays in (experiment, source) order, concatenated in draw order per replicate."""
    units = lt[unit].unique(); n = len(units)
    if n < 5:
        return None, n
    rng = np.random.default_rng(SEED)
    d = lt.sort_values(["experiment", "source"]).dropna(subset=[col, "own"])
    arr = {u: (g.grt.values.astype(np.float32), g[col].values.astype(np.float32), g["own"].values.astype(np.float32))
           for u, g in d.groupby(unit)}
    out = np.zeros((B, 2))
    for b in range(B):
        pick = rng.choice(units, n)
        y = np.concatenate([arr[u][0] for u in pick]); sm = np.concatenate([arr[u][1] for u in pick]); so = np.concatenate([arr[u][2] for u in pick])
        out[b, 0] = np.mean(metric_mcauprc(y, sm, n_iter=100, seed=b)) - np.mean(metric_mcauprc(y, so, n_iter=100, seed=b))
        out[b, 1] = np.mean(metric_mcauroc(y, sm, n_iter=100, seed=b)) - np.mean(metric_mcauroc(y, so, n_iter=100, seed=b))
    return {"diff_mcauprc": (float(np.percentile(out[:, 0], 2.5)), float(np.percentile(out[:, 0], 97.5))),
            "diff_mcauroc": (float(np.percentile(out[:, 1], 2.5)), float(np.percentile(out[:, 1], 97.5)))}, n


if __name__ == "__main__":
    rows, units_rows, rank_rows = [], [], []
    for f in sorted(glob.glob(f"{RUN}/long_*_*.tsv.gz")):
        base = os.path.basename(f)[5:-7]
        cell, rest = base.split("_", 1)
        cond, net = rest.rsplit("_", 1) if not rest.endswith("ALL_COMMON") else (rest[:-len("_ALL_COMMON")], "ALL_COMMON")
        if cond not in ("authors_selection", "selection_removed", "excluded_only") or (ONLY and cell not in ONLY):
            continue
        lt = pd.read_csv(f, sep="\t", dtype={"Pubmed.ID": str})
        lt["study"] = study_key(lt)
        cols = ["consensus"] if net != "ALL_COMMON" else ["M2Kb", PRIMARY[cell][1]]
        for col in cols:
            netname = net if net != "ALL_COMMON" else f"ALL_COMMON:{col}"
            pm, po = pooled(lt, col), pooled(lt, "own")
            r = dict(cell=cell, condition=cond, net=netname, n_exp=lt.experiment.nunique(), n_src=lt.source.nunique(),
                     n_study=lt.study.nunique(), n_profile=lt["Profile.ID"].nunique(),
                     method_mcauprc=pm["mcauprc"], own_mcauprc=po["mcauprc"], method_mcauroc=pm["mcauroc"], own_mcauroc=po["mcauroc"])
            # sensitivity (b): drop (experiment, candidate) entries whose own logFC is exactly 0 (indistinguishable from unmeasured)
            ltz = lt.copy(); ltz.loc[ltz.own == 0, ["own", col]] = np.nan
            pmz, poz = pooled(ltz.dropna(subset=["own"]), col), pooled(ltz.dropna(subset=["own"]), "own")
            r.update(zero_excl_method_mcauprc=pmz["mcauprc"], zero_excl_own_mcauprc=poz["mcauprc"],
                     zero_excl_method_mcauroc=pmz["mcauroc"], zero_excl_own_mcauroc=poz["mcauroc"],
                     n_own_exact_zero=int((lt.own == 0).sum()), n_pos_own_exact_zero=int(((lt.own == 0) & (lt.grt == 1)).sum()))
            do_boot = (net in PRIMARY[cell] or net == "ALL_COMMON") and cond in ("authors_selection", "selection_removed")
            if do_boot:
                for unit in ("study", "Profile.ID"):
                    ci, n = boot(lt, col, unit, B)
                    r[f"n_units_{unit}"] = n
                    if ci:
                        for k, v in ci.items():
                            r[f"ci_{unit}_{k}"] = list(v)
                # per-study pooled values (reported when < 5 studies), per-experiment scaled ranks
                for u, d in lt.groupby("study"):
                    if d.grt.sum() >= 1 and d.experiment.nunique() >= 1:
                        a, o = pooled(d, col), pooled(d, "own")
                        units_rows.append(dict(cell=cell, condition=cond, net=netname, study=u, n_exp=d.experiment.nunique(),
                                               method_mcauprc=a["mcauprc"], own_mcauprc=o["mcauprc"],
                                               method_mcauroc=a["mcauroc"], own_mcauroc=o["mcauroc"]))
                sr_m, sr_o = scaled_rank(lt, col), scaled_rank(lt, "own")
                meta = lt.drop_duplicates("experiment").set_index("experiment")
                for e in sr_m.index:
                    rank_rows.append(dict(cell=cell, condition=cond, net=netname, experiment=e, TF=meta.loc[e, "TF"] if "TF" in meta else np.nan,
                                          study=meta.loc[e, "study"], profile=meta.loc[e, "Profile.ID"],
                                          method_scaled_rank=sr_m[e], own_scaled_rank=sr_o[e]))
            rows.append(r); print(json.dumps(r, default=float), flush=True)
            pd.DataFrame(rows).to_csv(f"{RUN}/boot_summary{SUF}.tsv", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(f"{RUN}/boot_summary{SUF}.tsv", sep="\t", index=False)
    pd.DataFrame(units_rows).to_csv(f"{RUN}/per_study{SUF}.tsv", sep="\t", index=False)
    pd.DataFrame(rank_rows).to_csv(f"{RUN}/per_experiment_ranks{SUF}.tsv", sep="\t", index=False)
