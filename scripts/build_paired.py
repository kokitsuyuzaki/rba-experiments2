"""Build results/tables/paired.tsv: same evaluation units, only the evaluation information changed (paired effects).
Delta = P(original) - P(intervention); positive = original performance depended on the removed information.
Rows: 02 A-removal (CollecTRI, PMID approx), 02 sign-rule selection split-half, 07 regulon-design selection split-half,
01 self-edge removal (ULM CollecTRI), 01 metaTF route-C restriction (control-cell fit; random size-matched control), when available.
CIs: bootstrap over the stated cluster unit (B = 2000) unless noted."""
import json, os, pathlib, numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = pathlib.Path(os.environ.get("RBA2_DATA_ROOT", "/data/rba2"))
T = ROOT / "results/tables"; rng = np.random.default_rng(2000); rows = []

def boot_mean(x, groups=None, B=2000):
    x = np.asarray(x);
    if groups is None: idx = [rng.integers(0, len(x), len(x)) for _ in range(B)]; return np.percentile([x[i].mean() for i in idx], [2.5, 97.5])
    g = pd.Series(x).groupby(np.asarray(groups)); parts = [v.to_numpy() for _, v in g]; k = len(parts)
    return np.percentile([np.concatenate([parts[j] for j in rng.integers(0, k, k)]).mean() for _ in range(B)], [2.5, 97.5])

# 02 A-removal
r02 = DATA / "runs/r02_knocktf_reimpl_v1"
j = json.load(open(r02 / "intervention_pmid.json")); E = pd.read_csv(r02 / "intervention_pmid_per_exp.csv", index_col=0)
d = E.scaled_rank - E.scaled_rank_A; lo, hi = boot_mean(d)
rnd = np.array([x["mean_scaled_rank"] for x in j["random"]])
rows.append(dict(paper_id="02", intervention="A removal (edges supported only by evaluation PMIDs)", unit="experiment", n=len(E), metric="mean scaled rank",
                 P_O=j["O_mean_scaled_rank"], P_int=j["A_mean_scaled_rank"], delta=j["O_mean_scaled_rank"] - j["A_mean_scaled_rank"], ci_lo=lo, ci_hi=hi,
                 ci_unit="experiment bootstrap", null_median=float(np.median(j["O_mean_scaled_rank"] - rnd)), null_lo=float((j["O_mean_scaled_rank"] - rnd).min()),
                 null_hi=float((j["O_mean_scaled_rank"] - rnd).max()), null_desc=f"degree-matched random edge removal x{len(rnd)}",
                 run_type="additional_condition", run_id="r02_knocktf_reimpl_v1"))
# 02 H4: CollecTRI - DoRothEA ABC difference on the common set, original vs both A-removed
a, b = json.load(open(r02 / "common_set.json")), json.load(open(r02 / "common_set_Aremoved.json"))
rows.append(dict(paper_id="02", intervention="H4 claim: CollecTRI minus DoRothEA ABC (common set) after A removal in both resources", unit="experiment", n=a["n_common_exp"],
                 metric="scaled-rank difference", P_O=a["diff_scaled_rank"], P_int=b["diff_scaled_rank"], delta=a["diff_scaled_rank"] - b["diff_scaled_rank"],
                 ci_unit="claim CI after intervention (study bootstrap)", ci_lo=np.nan, ci_hi=np.nan,
                 note=f"original {a['diff_scaled_rank']:.3f} [{a['diff_ci'][0]:.3f},{a['diff_ci'][1]:.3f}]; A-removed {b['diff_scaled_rank']:.3f} [{b['diff_ci'][0]:.3f},{b['diff_ci'][1]:.3f}]",
                 run_type="additional_condition", run_id="r02_knocktf_reimpl_v1"))
# 02 sign rule selection (split-half by study)
S = pd.read_csv(r02 / "sign_rule_split.tsv", sep="\t"); dd = S.auc_B_chosen - S.auc_B_published
rows.append(dict(paper_id="02", intervention="selection: sign rule chosen on held-in half (vs published) evaluated on held-out half", unit="study split", n=len(S),
                 metric="AUROC (ulm)", P_O=S.auc_B_published.mean(), P_int=S.auc_B_chosen.mean(), delta=float(-dd.mean()), ci_lo=float(-dd.quantile(.975)), ci_hi=float(-dd.quantile(.025)),
                 ci_unit="split distribution", run_type="additional_condition", run_id="r02_knocktf_reimpl_v1"))
# 07 selection split-half
for mode in ["as_coded", "intended"]:
    p = DATA / f"runs/r07_b1_reaggregate_v1/selection_split_{mode}.tsv"
    if p.exists():
        X = pd.read_csv(p, sep="\t"); dd = X.chosen_h2 - X.A_h2
        rows.append(dict(paper_id="07", intervention=f"selection: best regulon design on held-in half vs published level A, held-out half ({mode})", unit="study split", n=len(X),
                         metric="balanced AUPRC", P_O=X.A_h2.mean(), P_int=X.chosen_h2.mean(), delta=float(-dd.mean()), ci_lo=float(-dd.quantile(.975)), ci_hi=float(-dd.quantile(.025)),
                         ci_unit="split distribution", run_type="additional_condition", run_id="r07_b1_reaggregate_v1"))
        rows.append(dict(paper_id="07", intervention=f"selection optimism: chosen design, held-in minus held-out ({mode})", unit="study split", n=len(X),
                         metric="balanced AUPRC", P_O=X.chosen_h1.mean(), P_int=X.chosen_h2.mean(), delta=float(X.optimism.mean()), ci_lo=float(X.optimism.quantile(.025)),
                         ci_hi=float(X.optimism.quantile(.975)), ci_unit="split distribution", run_type="additional_condition", run_id="r07_b1_reaggregate_v1"))
# 01 self-edge removal
SE = pd.read_csv(T / "p01_selfexpr.tsv", sep="\t").drop_duplicates(["perturbation", "condition"])
P = SE.pivot_table(index=["perturbation", "dataset"], columns="condition", values="p01_auroc").dropna(subset=["ulm_collectri", "ulm_collectri_no_self"]).reset_index()
study = pd.read_csv(DATA / "src/p01_zhu/dataset/dataset_filtered.csv", encoding="utf-8-sig").set_index("Data Index").GSE_ID
P["study"] = P.dataset.map(study); d = P.ulm_collectri - P.ulm_collectri_no_self; lo, hi = boot_mean(d, P.study)
rows.append(dict(paper_id="01", intervention="remove TF self-edge from CollecTRI (ULM)", unit="perturbation", n=len(P), metric="cell AUROC",
                 P_O=P.ulm_collectri.mean(), P_int=P.ulm_collectri_no_self.mean(), delta=float(d.mean()), ci_lo=lo, ci_hi=hi, ci_unit="study bootstrap",
                 run_type="additional_condition", run_id="r01_full_patched_v1"))
# 01 metaTF route-C restriction (Dox; one perturbation -> no CI)
p = DATA / "runs/r01_metatf_crestrict_v1/eval_arms.tsv"
if p.exists():
    M = pd.read_csv(p, sep="\t").set_index("arm")
    if "all" in M.index:
        for arm, lab in [("ctrl", "C restriction: PIDC GRN fit on control cells only (metaTF Merge, Dox TP53)"), ("rand1", "sample-size control: PIDC on size-matched random cells (seed 1)")]:
            if arm in M.index:
                for m in ["p01_auroc", "p01_ap"]:
                    rows.append(dict(paper_id="01", intervention=lab, unit="perturbation", n=1, metric=m, P_O=M.loc["all", m], P_int=M.loc[arm, m],
                                     delta=M.loc["all", m] - M.loc[arm, m], ci_unit="none (single perturbation)", run_type="additional_condition", run_id="r01_metatf_crestrict_v1"))
R = pd.DataFrame(rows); R.to_csv(T / "paired.tsv", sep="\t", index=False)
print(R[["paper_id", "intervention", "n", "metric", "P_O", "P_int", "delta", "ci_lo", "ci_hi"]].round(4).to_string())
