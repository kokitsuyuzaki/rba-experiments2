"""02 (CollecTRI, KnockTF benchmark): TF own-mRNA baseline under the authors' conditions (decoupler 1.2.0 official benchmark code path).

    /data/conda/envs/rba2-dcp12/bin/python scripts/p02/selfmrna.py OUTDIR [--boot B]

Own-mRNA score of candidate TF s in experiment e = KnockTF logFC of gene s in e (the matrix the methods receive), passed to the
official get_performances() exactly like a method estimate (mirrored by sign=-1, 1000 negative down-samplings, pi0=0.5, seed 42).
Candidate set = the net's sources after the official filt_min_n (>=5 targets in the matrix) whose own gene is a matrix column
(sources without their own gene dropped for all methods, not zero-filled); experiments = official f_expr on that set.
The true TF label is never used to build the score matrix (test: permuting obs["TF"] leaves it unchanged).
KnockTF exact zeros cannot be told apart from unmeasured genes (no NaN in the distributed matrix): reported, kept as provided.
Conditions: (i) authors' selection (TF own logFC < -1; 388 exps), (ii) selection removed (all 907 exps; sensitivity, step 8),
(iii) the excluded experiments only. Nets: CollecTRI (Zenodo 8192729), DoRothEA ABC (02 Fig 2B comparator, current OmniPath).
Uncertainty: study (Pubmed.ID) bootstrap of method - own-mRNA, mcAUROC/mcAUPRC recomputed per replicate (n_iter=100), seed 20261228.
run_type: additional_condition."""
import sys, json, numpy as np, pandas as pd, decoupler as dc
from decoupler.benchmark import format_benchmark_inputs, get_performances
from decoupler.decouple import decouple
OUT = sys.argv[1]; B = int(sys.argv[sys.argv.index("--boot") + 1]) if "--boot" in sys.argv else 0
Z = "/data/rba2/raw/p02/zenodo_7035528/"
MAT = pd.read_csv(Z + "knockTF_expr.csv", index_col=0); META = pd.read_csv(Z + "knockTF_meta.csv", index_col=0)
NETS = {"CollecTRI": pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv"),
        "DoRothEA_ABC": pd.read_csv("/data/rba2/raw/p02/networks/filtered_dorothea_ABC.csv")}
KW = dict(source="source", target="target", weight="weight", min_n=5, methods="ulm")

def own_matrix(mat, srcs):
    # rows: experiments, cols: candidate sources; value = logFC of the source's own gene (NaN if the gene is not a column)
    return pd.DataFrame({s: (mat[s] if s in mat.columns else np.nan) for s in srcs}, index=mat.index)

def run(mat, obs, net):
    m, o, v, n, g = format_benchmark_inputs(mat, obs, "TF", -1, net, None, "experiment", decouple_kws=dict(KW))
    res = decouple([m, o.index, v.index], n, verbose=False, **{**KW, "source": "source", "target": "target", "weight": "weight"})
    srcs = res["ulm_estimate"].columns
    md = m.toarray() if hasattr(m, "toarray") else np.asarray(m)
    assert np.allclose(md, MAT.loc[o.index, v.index].to_numpy(np.float32), equal_nan=True), "matrix passed to decouple differs from KnockTF rows"
    om = own_matrix(MAT.loc[o.index], srcs)   # same values as the matrix passed to decouple (checked: m is MAT rows, float32)
    # candidates whose own gene is absent from the matrix cannot be scored by own-mRNA: drop them for ALL methods (no zero filling)
    keep = [s for s in srcs if om[s].notna().all()]
    res = {k: res[k][keep] for k in ("ulm_estimate", "consensus_estimate")}
    res["ownmrna_estimate"] = om[keep]
    ok = META.loc[o.index, "TF"].isin(keep).to_numpy()   # experiments whose perturbed TF is still a candidate
    res = {k: r.loc[ok] for k, r in res.items()}
    return res, o.loc[ok], om

def perf(res, o, n_iter=1000, seed=42):
    df = get_performances(res, o, None, "experiment", ["auroc", "auprc", "mcauroc", "mcauprc"], n_iter=n_iter, seed=seed)
    return df.groupby(["method", "metric"])["score"].median().unstack()

def boot(res, o, label):
    pm = META.loc[o.index, "Pubmed.ID"].astype(str).values; us = np.unique(pm); rng = np.random.default_rng(20261228); out = []
    for b in range(B):
        pick = rng.choice(us, len(us)); idx = np.concatenate([np.where(pm == u)[0] for u in pick])
        names = [f"{o.index[i]}#{k}" for k, i in enumerate(idx)]
        rb = {m: pd.DataFrame(r.values[idx], index=names, columns=r.columns) for m, r in res.items()}
        ob = o.iloc[idx].copy(); ob.index = names
        p = perf(rb, ob, n_iter=100, seed=b)
        out.append({f"{m}-own_{k}": p.loc[m, k] - p.loc["ownmrna_estimate", k] for m in ("consensus_estimate", "ulm_estimate") for k in ("mcauroc", "mcauprc")})
    D = pd.DataFrame(out); D.to_csv(f"{OUT}/boot_{label}.tsv", sep="\t", index=False)
    return {c: [float(np.percentile(D[c], 2.5)), float(np.percentile(D[c], 97.5))] for c in D}

if __name__ == "__main__":
    summary = []
    sel = META["logFC"] < -1
    conds = {"authors_selection": sel, "selection_removed": pd.Series(True, index=META.index), "excluded_only": ~sel}
    for net_name, net in NETS.items():
        for cname, msk in conds.items():
            mat, obs = MAT[msk], META[msk]
            res, o, om = run(mat, obs, net)
            # label-permutation test: own matrix must not depend on obs["TF"]
            # label-permutation test: scores of shared rows must not change when the perturbed-TF labels are permuted
            perm = obs.copy(); perm["TF"] = np.random.default_rng(1).permutation(perm["TF"].values)
            _, _, om_p = run(mat, perm, net); sh = om.index.intersection(om_p.index)
            assert om_p.loc[sh, om.columns.intersection(om_p.columns)].equals(om.loc[sh, om.columns.intersection(om_p.columns)]), "own matrix depends on labels"
            n_before = len(om)
            p = perf(res, o)
            ci = boot(res, o, f"{net_name}_{cname}") if (B and cname != "excluded_only") else {}
            absent = int(om.isna().all().sum()); pos = [(e, META.loc[e, "TF"]) for e in o.index]; om = res["ownmrna_estimate"]
            row = dict(run_type="additional_condition", net=net_name, condition=cname, n_experiments=len(o), n_experiments_before_own_gene_filter=n_before, n_tfs=META.loc[o.index, "TF"].nunique(),
                       n_studies=META.loc[o.index, "Pubmed.ID"].nunique(), n_sources=res["ownmrna_estimate"].shape[1],
                       own_gene_absent_sources=absent, frac_exact_zero_candidates=float((res["ownmrna_estimate"] == 0).to_numpy().mean()),
                       frac_exact_zero_positives=float(np.mean([om.loc[e, t] == 0 for e, t in pos if t in om.columns])))
            for m in ("consensus_estimate", "ulm_estimate", "ownmrna_estimate"):
                for k in ("mcauroc", "mcauprc", "auroc", "auprc"): row[f"{m.split('_')[0]}_{k}"] = float(p.loc[m, k])
            for c, v in ci.items(): row[f"ci_{c}"] = v
            summary.append(row); print(json.dumps(row, default=float))
    pd.DataFrame(summary).to_csv(f"{OUT}/selfmrna_summary.tsv", sep="\t", index=False)
