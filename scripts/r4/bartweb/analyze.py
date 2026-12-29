"""BARTweb (Ma et al. 2021 NAR Genom Bioinform) Fig. 3A: reconstruct the 512/354 KnockTF datasets and score the own-mRNA
baseline with a composite rule matching the original (top 10% of TRs AND P < 0.01). Method values are aggregate only
(Supplementary Tables S3/S4 are not obtainable).

Usage: python -I analyze.py <BARTweb_custom_code dir> <c017 run dir> <out run dir> <repo root>
"""
import os
import sys

import numpy as np
import pandas as pd

gh, ktrun, out, repo = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
sys.path.insert(0, os.path.join(repo, "scripts"))
from rba2.selfmrna import oriented, paired_bootstrap, label_permutation_invariant  # noqa: E402
from scipy.stats import rankdata  # noqa: E402

SEED, B = 20261228, 2000
meta = pd.read_csv(f"{ktrun}/kt_meta.tsv", sep="\t").set_index("sample_id")
lfc = pd.read_parquet(f"{ktrun}/kt_log2fc.parquet")
pv = pd.read_parquet(f"{ktrun}/kt_pval.parquet")

names = [l.strip() for l in open(f"{gh}/figure5_knockTF_validation/fz_results_compr_append/f1_gene_set_pre_selection/deg_FC1.5_name_list.txt") if l.strip()]
recs = []
for n in names:
    i = n.index("_DataSet_")
    recs.append(dict(name=n, tf_name=n[:i], sample_id=n[i + 1:]))
L = pd.DataFrame(recs)
L["in_tables"] = L.sample_id.isin(meta.index)
L["tf_match"] = [meta.at[s, "tf"] == t if s in meta.index else False for s, t in zip(L.sample_id, L.tf_name)]

# BARTweb human TR library: the 918 TRs listed in the authors' example BARTweb output (figure4_example).
# (data/human_factor.txt is the whole Cistrome factor table, 1,359 factors, and gives 401 datasets, not 354; post-hoc change, see prespec.)
fac_all = pd.read_csv(f"{gh}/data/human_factor.txt", sep="\t")
lib = pd.read_csv(f"{gh}/figure4_example/test_POU5F1_15751798580178106___Geneset_bart_results.txt", sep="\t")
FACT = sorted(set(lib.TF.astype(str)))
L_cistrome_n = None
L["tf_in_bartweb_lib"] = L.tf_name.isin(FACT)
L["tf_in_cistrome_factor_table"] = L.tf_name.isin(set(fac_all.Factor.astype(str)))
# reproduce the 512 selection rule from the tables (>100 up or >100 down genes by KnockTF up_down)
sel_rule = meta[(meta.n_up_fc15 > 100) | (meta.n_down_fc15 > 100)].index
chk = dict(n_names=len(L), n_unique_samples=L.sample_id.nunique(), all_in_tables=bool(L.in_tables.all()), tf_match=float(L.tf_match.mean()),
           n_rule_reproduced=len(sel_rule), rule_equal_to_list=set(sel_rule) == set(L.sample_id),
           n_list_not_rule=len(set(L.sample_id) - set(sel_rule)), n_rule_not_list=len(set(sel_rule) - set(L.sample_id)),
           n_factors_library=len(FACT), n_with_tf_in_library=int(L.tf_in_bartweb_lib.sum()),
           n_unique_tf_in_library=L.loc[L.tf_in_bartweb_lib, "tf_name"].nunique(),
           n_with_tf_in_cistrome_table=int(L.tf_in_cistrome_factor_table.sum()))
L.to_csv(f"{out}/bartweb_512.tsv", sep="\t", index=False)

S = L.loc[L.tf_in_bartweb_lib, "sample_id"].tolist()
truth = dict(zip(L.sample_id, L.tf_name))


def build_own(expr, candidates):
    return expr.reindex(index=list(candidates), columns=S)


own = build_own(lfc, FACT)
perm_ok = label_permutation_invariant(build_own, lfc, FACT, truth)
K = len(FACT)
rows = []
for direction in (-1, 0):
    rr = []
    for s in S:
        col = own[s].dropna()
        tf = truth[s]
        rec = dict(sample_id=s, tf=tf, k_meas=len(col), n_un=K - len(col), true_measured=tf in col.index,
                   own_p=pv.at[tf, s] if tf in pv.index else np.nan)
        if tf in col.index:
            r = float(rankdata(-oriented(col.values, direction), method="average")[list(col.index).index(tf)])
            rec.update(rank_meas=r, rank_cons=r + rec["n_un"])
        rr.append(rec)
    d = pd.DataFrame(rr)
    d.to_csv(f"{out}/bartweb_own_dir{direction}.tsv", sep="\t", index=False)
    for side, rcol, denom in (("conservative", "rank_cons", K), ("optimistic", "rank_meas", None)):
        for pct in (10, 1, 0.5):
            kk = d.k_meas if denom is None else K
            top = (d[rcol] <= pct / 100 * kk).fillna(False)
            pok = d.own_p < 0.01
            p_avail = d.own_p.notna()
            comp = top & pok
            g = meta.loc[d.sample_id, "resample_pmid"].values
            mean, lo, hi, ng = paired_bootstrap(pd.Series(comp.astype(float).values), pd.Series(g), B=B, seed=SEED)
            reported = {10: (104, 354), 1: (np.nan, 354), 0.5: (np.nan, 354)}[pct]
            for rule, val, (m_, lo_, hi_) in (("composite (top%% AND P<0.01)", comp, (mean, lo, hi)),
                                              ("top%% only (NOT the original composite rule)", top, (np.nan, np.nan, np.nan))):
                rows.append(dict(candidate_id="bartweb", paper="Ma W et al. 2021 NAR Genom Bioinform (BARTweb)", figure_panel="Fig. 3A" if pct == 10 else "Fig. 3C",
                                 panel_role="main" if (pct == 10 and direction == -1 and side == "conservative" and rule.startswith("composite")) else "supp",
                                 task="TR identification from FC1.5 up/down gene sets (KnockTF v1 KD/KO)",
                                 metric=f"true-prediction rate, {rule.replace('%%', f' {pct}%')}", eval_unit="dataset",
                                 n_units=len(d), method="BARTweb",
                                 method_value=(reported[0] / reported[1]) if (pct == 10 and rule.startswith("composite")) else np.nan,
                                 own_value=float(val.mean()), diff=np.nan, ci_lo=np.nan, ci_hi=np.nan, resample_unit="PMID (own rate only)",
                                 n_resample_units=ng, comparison_class="different_input", run_type="additional_condition",
                                 repro_status="method value = reported aggregate (104/354); S3/S4 not obtainable",
                                 n_original=354, n_pair_common=np.nan, n_all_common=np.nan,
                                 notes=(f"aggregate_only; own direction {'-Log2FC' if direction == -1 else '|Log2FC|'}; {side} own rank among {K} BARTweb TRs; "
                                        f"own rate 95% CI (PMID bootstrap) [{lo_:.3f}, {hi_:.3f}]; own P missing in {int((~p_avail).sum())} datasets (counted as not true); "
                                        f"true TR unmeasured in {int((~d.true_measured).sum())}") +
                                       ("; PRIMARY (pre-specified)" if (pct == 10 and direction == -1 and side == "conservative" and rule.startswith("composite")) else "")))
res = pd.DataFrame(rows)
res.to_csv(f"{repo}/results/tables/r4_bartweb_selfmrna.tsv", sep="\t", index=False)
chk.update(label_permutation_invariant=bool(perm_ok), n_scored=len(S))
pd.Series(chk).to_csv(f"{out}/bartweb_checks.tsv", sep="\t", header=False)
print(chk)
print(res[["figure_panel", "metric", "n_units", "method_value", "own_value", "notes"]].to_string())
