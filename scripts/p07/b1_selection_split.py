"""07 B1: audit of selecting the regulon-confidence design on the evaluation set (split-half by GEO study).
Candidates = regulon definitions evaluated in the paper's design phase that are available in the distributed NES table:
DoRothEA levels A-E (cumulative) and the evidence-combination consensus networks (1/2/3 curated, e2_*, e3, e4).
For each of S splits (study-level halves): choose the candidate with the highest balanced AUPRC on half 1;
report its AUPRC on half 2 minus that of the published level A on half 2 (negative = published choice holds).
Metric: AUPRC by average precision on balanced down-samples (R reps), the same for all candidates (PRROC integral not used:
approximation, stated). Positives: perturbed TF in its experiment; negatives: other experiments' perturbed TFs scored by the same
regulon set (as in lib_accuracy.r: all rows of the regulon set with is_TF_perturbed FALSE).
MODE as_coded: foreground = non-perturbed rows, score = NES (what lib_accuracy.r computes: PRROC scores.class0 is the
foreground class and receives the negatives). MODE intended: foreground = perturbed TF, score = -NES.
Usage: python b1_selection_split.py [S=200] [R=20] [MODE=as_coded|intended]"""
import sys, numpy as np, pandas as pd, json
from sklearn.metrics import average_precision_score
S = int(sys.argv[1]) if len(sys.argv) > 1 else 200
RREP = int(sys.argv[2]) if len(sys.argv) > 2 else 20
MODE = sys.argv[3] if len(sys.argv) > 3 else "as_coded"
RUN = "/data/rba2/runs/r07_b1_reaggregate_v1"
X = pd.read_csv(f"{RUN}/B1_nes_subset.tsv.gz", sep="\t")
X = X[(X.regulon_evidence == "omnipath_scores") | ((X.regulon_evidence == "consensus") & X.regulon_dataset.str.match(r"^([123]curateddatabases|e[234].*)$"))]
X = X[X.regulon_dataset != "TOP"]
cands = sorted(X.regulon_dataset.unique())
G = {c: g for c, g in X.groupby("regulon_dataset")}
rng = np.random.default_rng(1)

def auprc(g, studies):
    g = g[g.perturbation_GEOid.isin(studies)]
    pos = g.NES[g.is_TF_perturbed].to_numpy(); neg = g.NES[~g.is_TF_perturbed].to_numpy()
    if len(pos) < 3 or len(neg) < 3: return np.nan
    n = min(len(pos), len(neg)); v = []
    for _ in range(RREP):
        p = rng.choice(pos, n, replace=False); q = rng.choice(neg, n, replace=False)
        y = np.r_[np.ones(n), np.zeros(n)]; sc = np.r_[p, q]
        v.append(average_precision_score(1 - y, sc) if MODE == 'as_coded' else average_precision_score(y, -sc))
    return float(np.mean(v))

studies = np.array(sorted(X.perturbation_GEOid.unique()))
full = {c: auprc(G[c], studies) for c in cands}
rows = []
for s in range(S):
    perm = rng.permutation(studies); h1, h2 = perm[: len(perm) // 2], perm[len(perm) // 2:]
    a1 = {c: auprc(G[c], h1) for c in cands}
    best = max((c for c in cands if not np.isnan(a1[c])), key=lambda c: a1[c])
    rows.append(dict(split=s, chosen=best, chosen_h1=a1[best], chosen_h2=auprc(G[best], h2), A_h1=a1["A"], A_h2=auprc(G["A"], h2)))
R = pd.DataFrame(rows); R["diff_h2"] = R.chosen_h2 - R.A_h2; R["optimism"] = R.chosen_h1 - R.chosen_h2
R.to_csv(f"{RUN}/selection_split_{MODE}.tsv", sep="\t", index=False)
out = dict(n_studies=len(studies), n_candidates=len(cands), full_set_auprc=full, chosen_counts=R.chosen.value_counts().to_dict(),
           mean_diff_chosen_minus_A_on_h2=float(R.diff_h2.mean()), q025=float(R.diff_h2.quantile(.025)), q975=float(R.diff_h2.quantile(.975)),
           mean_optimism_chosen=float(R.optimism.mean()), S=S, RREP=RREP, MODE=MODE)
json.dump(out, open(f"{RUN}/selection_split_{MODE}.json", "w"), indent=1)
print(json.dumps(out, indent=1))
