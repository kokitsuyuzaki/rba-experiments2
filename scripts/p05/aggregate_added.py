"""05 on 01 data: TFActProfiler (ULM) vs CollecTRI (ULM) and TF own mRNA, same perturbations and evaluator.
Paired per-perturbation differences, study(dataset)-cluster bootstrap B=2000. run_type = additional_condition.
Output: results/tables/p05_on_p01.tsv"""
import glob, pathlib, numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]
A = pd.concat(pd.read_csv(f, sep="\t") for f in glob.glob("/data/rba2/runs/r05_added_comparator_v1/added_*.tsv"))
A["perturbation"] = A.tf + "__" + A.dataset
S = pd.read_csv(ROOT / "results/tables/p01_selfexpr.tsv", sep="\t")
W = pd.concat([A, S]).pivot_table(index=["perturbation", "dataset"], columns="condition", values="p01_auroc").reset_index()
rng = np.random.default_rng(5); rows = []
pairs = [("ulm_tfactprofiler_all", "ulm_collectri"), ("ulm_tfactprofiler_all", "tf_own_mrna"),
         ("ulm_tfactprofiler_all", "ulm_tfactprofiler_all_no_self"), ("ulm_collectri", "tf_own_mrna")]
for a, b in pairs:
    d = W[["dataset", a, b]].dropna(); d["x"] = d[a] - d[b]; us = d.dataset.unique(); bs = []
    g = {u: d.x[d.dataset == u].values for u in us}
    for _ in range(2000):
        bs.append(np.concatenate([g[u] for u in rng.choice(us, len(us))]).mean())
    rows.append(dict(arm=a, comparator=b, n=len(d), n_datasets=len(us), mean_arm=d[a].mean(), mean_comp=d[b].mean(), diff=d.x.mean(),
                     ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5), frac_arm_gt=(d.x > 0).mean(),
                     frac_arm_below_0_5=(d[a] < 0.5).mean(), run_type="additional_condition", run_id="r05_added_comparator_v1"))
R = pd.DataFrame(rows); R.to_csv(ROOT / "results/tables/p05_on_p01.tsv", sep="\t", index=False); print(R.round(3).to_string(index=False))
