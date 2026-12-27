"""01: compare lean ULM(CollecTRI) rerun (patched filter + own runner = dcp.py ULM step) against author CSV column ULM_CollecTRI.
Also tabulate self-expression conditions. Writes results/tables/p01_ulm_repro.tsv and p01_selfexpr.tsv"""
import glob, pathlib, pandas as pd, numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; A = "/data/rba2/src/p01_zhu/result/auc/"
au = {m: pd.read_csv(A + f, index_col=0) for m, f in [("p01_auroc", "auroc_cell.csv"), ("p01_ap", "auprc_cell.csv"), ("p01_nrank", "au_rank.csv"), ("p01_ep", "au_epr.csv")]}
files = sorted(glob.glob("/data/rba2/runs/r01_full_patched_v1/selfexpr/selfexpr_*.tsv")) + ["/data/rba2/runs/r01_selfexpr_v1/selfexpr_Dox.tsv"]
S = pd.concat([pd.read_csv(f, sep="\t") for f in files]); S["perturbation"] = S.tf + "__" + S.dataset
S.to_csv(ROOT / "results/tables/p01_selfexpr.tsv", sep="\t", index=False)
U = S[S.condition == "ulm_collectri"].set_index("perturbation"); rows = []
for p, r in U.iterrows():
    for m in au:
        a = au[m].loc[p, "ULM_CollecTRI"] if p in au[m].index else np.nan
        rows.append(dict(perturbation=p, dataset=r.dataset, metric=m, author=a, rerun=r[m], absdiff=abs(r[m] - a) if pd.notna(a) else np.nan))
R = pd.DataFrame(rows)
R["status"] = np.where(R.author.isna(), "author_NA", np.where(R.absdiff <= 1e-6, "match", np.where(R.absdiff <= 0.02, "within_tolerance", "mismatch")))
R.to_csv(ROOT / "results/tables/p01_ulm_repro.tsv", sep="\t", index=False)
print(R.groupby(["dataset", "status"]).size().unstack(fill_value=0).to_string())
# author perturbations not covered by rerun for finished datasets
done = set(U.dataset); miss = [p for p in au["p01_auroc"].index if p.split("__")[1] in done and pd.notna(au["p01_auroc"].loc[p, "ULM_CollecTRI"]) and p not in U.index]
print("author-scored perturbations missing in rerun:", miss)
