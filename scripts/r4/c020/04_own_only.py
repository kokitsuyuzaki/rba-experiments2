"""C020 BITFAM (Gao 2021): own-mRNA side only (BITFAM rerun aborted -> P1/P2 NA; P3 aggregate_only).

Pre-spec docs/r4_prespec/c020.md. run_id r4_c020_v1, run_type additional_condition. python rba2-dcp, PYTHONPATH=scripts.
Own score = Seurat NormalizeData (log1p CP10k) of the TF's own gene, full gene matrix (01_preprocess.R), lower = perturbed.
Pooled score (paper's metric analogue) = expr[c,X] - mean expr[., X] over cells where X is not perturbed; pooled over (cell, TF) pairs.
"""
import sys
sys.path.insert(0, "/home/ubuntu/rba-experiments2/scripts")
import numpy as np, pandas as pd, scipy.io
from rba2.metrics import auroc
from rba2.selfmrna import own_score_matrix, cell_auroc, label_permutation_invariant

RUN = "/data/rba2/runs/r4_c020_v1"
meta = pd.read_csv(f"{RUN}/cells.tsv", sep="\t").set_index("cell")
pert_tfs = sorted(set(meta.tf) - {"Scramble"})
ctrl = (meta.tf == "Scramble").values
N = scipy.io.mmread(f"{RUN}/norm_all.mtx").tocsr()
genes = open(f"{RUN}/norm_all_genes.txt").read().split(); cells = open(f"{RUN}/norm_all_cells.txt").read().split()
assert cells == list(meta.index)
gi = {g: i for i, g in enumerate(genes)}
rows = [g for g in pert_tfs if g in gi]
E = pd.DataFrame(N[[gi[g] for g in rows]].toarray(), index=rows, columns=cells)
build = lambda expr, cand: own_score_matrix(expr, cand)
truth = {c: meta.tf[c] for c in meta.index}
assert label_permutation_invariant(build, E, pert_tfs, truth)
O = build(E, pert_tfs).T.loc[meta.index]
measured = [t for t in pert_tfs if O[t].notna().all()]
tu = pd.read_csv(f"{RUN}/bitfam_tf_used.tsv", sep="\t")
bitfam_elig = sorted(set(tu.loc[tu.used & tu.perturbed_in_data, "tf"]) & set(measured))


def pooled(tfs, neg="others"):
    ys, ss = [], []
    for t in tfs:
        pos = (meta.tf == t).values
        negm = ~pos if neg == "others" else ctrl
        keep = pos | negm
        s = O[t].values - O[t].values[~pos].mean()
        ys.append(pos[keep]); ss.append(-s[keep])
    return auroc(np.concatenate(ys), np.concatenate(ss))


rec = []
for t in measured:
    pos = meta.tf == t
    a_oth = cell_auroc(O[t], pos, -1)
    keep = pos | pd.Series(ctrl, index=meta.index)
    a_scr = cell_auroc(O[t][keep], pos[keep], -1)
    rec.append(dict(tf=t, n_pos=int(pos.sum()), n_guides=meta.loc[pos, "guide"].nunique(), own_auc_negothers=a_oth, own_auc_negscramble=a_scr,
                    det_rate_pos=float((O[t][pos] > 0).mean()), det_rate_ctrl=float((O[t][ctrl] > 0).mean()),
                    bitfam_tf_used_ourprep=t in bitfam_elig))
P = pd.DataFrame(rec)
P.to_csv(f"{RUN}/own_per_tf.tsv", sep="\t", index=False)
g = []
for gname, sub in meta.groupby("guide"):
    t = sub.tf.iloc[0]
    if t == "Scramble" or t not in measured: continue
    pos = meta.guide == gname; keep = pos | (meta.tf != t)
    g.append(dict(guide=gname, tf=t, n_pos=int(pos.sum()), own_auc=cell_auroc(O[t][keep], pos[keep], -1)))
G = pd.DataFrame(g); G.to_csv(f"{RUN}/own_per_guide.tsv", sep="\t", index=False)
S = pd.Series(dict(
    n_perturbed_tfs=len(pert_tfs), n_measured=len(measured), unmeasured=",".join(sorted(set(pert_tfs) - set(measured))),
    n_bitfam_eligible_ourprep=len(bitfam_elig), bitfam_eligible=",".join(bitfam_elig),
    pooled_own_all_negothers=pooled(measured), pooled_own_all_negscramble=pooled(measured, "scramble"),
    pooled_own_bitfamelig_negothers=pooled(bitfam_elig), pooled_own_bitfamelig_negscramble=pooled(bitfam_elig, "scramble"),
    mean_per_tf_own_negothers=P.own_auc_negothers.mean(), mean_per_tf_own_negscramble=P.own_auc_negscramble.mean(),
    mean_per_tf_own_bitfamelig=P.loc[P.bitfam_tf_used_ourprep, "own_auc_negothers"].mean(),
    n_guides=len(G), mean_per_guide_own=G.own_auc.mean()))
S.to_csv(f"{RUN}/own_summary.tsv", sep="\t", header=False)
print(S.to_string()); print(P.round(3).to_string())
