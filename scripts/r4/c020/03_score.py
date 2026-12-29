"""NOT RUN: requires bitfam_Z_mean.tsv; the BITFAM rerun was aborted (see /data/rba2/runs/r4_c020_v1/bitfam_ABORTED.txt).
C020 BITFAM (Gao 2021) Fig. 6B / S18: reproduction (pooled AUROC) and own-mRNA comparison (pre-spec docs/r4_prespec/c020.md).

run_id r4_c020_v1; python rba2-dcp; PYTHONPATH=scripts. stage: 'repro' (BITFAM only) or 'own' (adds own-mRNA).
"""
import sys
sys.path.insert(0, "/home/ubuntu/rba-experiments2/scripts")
import numpy as np, pandas as pd, scipy.io
from rba2.metrics import auroc
from rba2.selfmrna import own_score_matrix, cell_auroc, label_permutation_invariant, paired_bootstrap

STAGE = sys.argv[1]
RUN = "/data/rba2/runs/r4_c020_v1"; T = "/home/ubuntu/rba-experiments2/results/tables"
meta = pd.read_csv(f"{RUN}/cells.tsv", sep="\t").set_index("cell")
Z = pd.read_csv(f"{RUN}/bitfam_Z_mean.tsv", sep="\t", index_col=0).loc[meta.index]
hvg = set(open(f"{RUN}/hvg5000.txt").read().split())
pert_tfs = sorted(set(meta.tf) - {"Scramble"})
tf_used = list(Z.columns)
ctrl = (meta.tf == "Scramble").values
print("cells", len(meta), "perturbed TFs", len(pert_tfs), "BITFAM TF_used", len(tf_used), "perturbed in TF_used", len(set(pert_tfs) & set(tf_used)))


def pooled_auc(S, tfs, neg="others"):
    """S: cells x TF (lower = perturbed already turned into logFC). Pool (cell, TF) pairs over tfs."""
    ys, ss = [], []
    for t in tfs:
        pos = (meta.tf == t).values
        negm = ~pos if neg == "others" else ctrl
        keep = pos | negm
        ys.append(pos[keep]); ss.append(-S[t].values[keep])
    return auroc(np.concatenate(ys), np.concatenate(ss))


def logfc_activity(A, tfs):
    out = {}
    for t in tfs:
        pos = (meta.tf == t).values
        out[t] = np.log(A[t].values) - np.log(A[t].values[~pos].mean())
    return pd.DataFrame(out, index=A.index)


def diff_expr(E, tfs):
    out = {}
    for t in tfs:
        pos = (meta.tf == t).values
        out[t] = E[t].values - E[t].values[~pos].mean()
    return pd.DataFrame(out, index=E.index)


def per_tf(S, tfs, neg="others", unit="tf"):
    rec = []
    for t in tfs:
        pos = (meta.tf == t) if unit == "tf" else None
        negm = ~pos if neg == "others" else pd.Series(ctrl, index=meta.index)
        keep = pos | negm
        rec.append(dict(tf=t, n_pos=int(pos.sum()), n_neg=int((negm & ~pos).sum()), auc=cell_auroc(S[t][keep], pos[keep], -1)))
    return pd.DataFrame(rec).set_index("tf")


common_bitfam = [t for t in pert_tfs if t in tf_used]
bit_lfc = logfc_activity(Z, common_bitfam)
rep = dict(pooled_bitfam_others=pooled_auc(bit_lfc, common_bitfam), pooled_bitfam_scramble=pooled_auc(bit_lfc, common_bitfam, "scramble"))
print(rep)
if STAGE == "repro":
    pd.Series(rep).to_csv(f"{RUN}/repro_pooled.tsv", sep="\t", header=False)
    per_tf(Z, common_bitfam).to_csv(f"{RUN}/bitfam_per_tf.tsv", sep="\t")
    sys.exit()

# ---- own mRNA (Seurat NormalizeData, full gene matrix) ----
N = scipy.io.mmread(f"{RUN}/norm_all.mtx").tocsr()
genes = open(f"{RUN}/norm_all_genes.txt").read().split(); cells = open(f"{RUN}/norm_all_cells.txt").read().split()
gi = {g: i for i, g in enumerate(genes)}
rows = [g for g in pert_tfs if g in gi]
E = pd.DataFrame(N[[gi[g] for g in rows]].toarray(), index=rows, columns=cells)
build = lambda expr, cand: own_score_matrix(expr, cand)
truth = {c: meta.tf[c] for c in meta.index[:500]}
assert label_permutation_invariant(build, E, pert_tfs, truth)
O = build(E, pert_tfs).T.loc[meta.index]           # cells x TF, NaN rows for unmeasured
measured = [t for t in pert_tfs if O[t].notna().all()]
unmeasured = [t for t in pert_tfs if t not in measured]
pair = [t for t in common_bitfam if t in measured]
print("own measured", len(measured), "unmeasured", unmeasured, "pair-common", len(pair))

res, recs = [], []
def add(label, tfs, neg="others", note=""):
    b = per_tf(Z, tfs, neg); o = per_tf(O, tfs, neg)
    d = b.auc - o.auc
    m, lo, hi, ng = paired_bootstrap(d, pd.Series(d.index, index=d.index))
    res.append(dict(analysis=label, n_tf=len(tfs), bitfam_mean=b.auc.mean(), own_mean=o.auc.mean(), diff=m, ci_lo=lo, ci_hi=hi,
                    bitfam_wins=int((d > 0).sum()), own_wins=int((d < 0).sum()), note=note))
    for t in tfs:
        recs.append(dict(analysis=label, tf=t, n_pos=b.n_pos[t], n_neg=b.n_neg[t], bitfam_auc=b.auc[t], own_auc=o.auc[t], diff=d[t],
                         own_gene_in_hvg=t in hvg))
add("P1_per_tf_negothers", pair)
add("S1_per_tf_negscramble", pair, "scramble")
add("S2_own_gene_in_bitfam_input", [t for t in pair if t in hvg])

# pooled (P2): BITFAM logFC vs own difference on log-normalised scale; TF-cluster bootstrap of the pooled difference
own_d = diff_expr(O, pair); bl = logfc_activity(Z, pair)
pb, po = pooled_auc(bl, pair), pooled_auc(own_d, pair)
rng = np.random.default_rng(20261228); bs = []
for _ in range(2000):
    pick = list(rng.choice(pair, len(pair)))
    # pooled AUROC with repeated TFs: duplicate their pairs
    bs.append(pooled_auc(bl, pick) - pooled_auc(own_d, pick))
res.append(dict(analysis="P2_pooled_negothers", n_tf=len(pair), bitfam_mean=pb, own_mean=po, diff=pb - po,
                ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5), note="pooled (cell,TF) AUROC, TF-cluster bootstrap"))
res.append(dict(analysis="P2_pooled_all_measured_own_only", n_tf=len(measured), bitfam_mean=np.nan,
                own_mean=pooled_auc(diff_expr(O, measured), measured), note="own pooled over all measured perturbed TFs (for P3)"))

# S3 guide-level units
grec = []
for gname, sub in meta.groupby("guide"):
    t = sub.tf.iloc[0]
    if t == "Scramble" or t not in pair: continue
    pos = meta.guide == gname
    other = ~(meta.tf == t)       # exclude sibling guides of the same TF from negatives
    keep = pos | other
    grec.append(dict(guide=gname, tf=t, n_pos=int(pos.sum()), bitfam_auc=cell_auroc(Z[t][keep], pos[keep], -1),
                     own_auc=cell_auroc(O[t][keep], pos[keep], -1)))
G = pd.DataFrame(grec); G["diff"] = G.bitfam_auc - G.own_auc
m, lo, hi, ng = paired_bootstrap(G.set_index("guide")["diff"], G.set_index("guide").tf)
res.append(dict(analysis="S3_per_guide", n_tf=G.tf.nunique(), bitfam_mean=G.bitfam_auc.mean(), own_mean=G.own_auc.mean(), diff=m,
                ci_lo=lo, ci_hi=hi, bitfam_wins=int((G["diff"] > 0).sum()), own_wins=int((G["diff"] < 0).sum()),
                note=f"{len(G)} guides; bootstrap clusters = TF; negatives exclude sibling guides"))
R = pd.DataFrame(res); P = pd.DataFrame(recs)
R.to_csv(f"{RUN}/own_summary.tsv", sep="\t", index=False); P.to_csv(f"{RUN}/own_per_tf.tsv", sep="\t", index=False); G.to_csv(f"{RUN}/own_per_guide.tsv", sep="\t", index=False)
pd.Series(dict(n_perturbed=len(pert_tfs), n_tf_used=len(tf_used), n_bitfam_common=len(common_bitfam), n_measured=len(measured),
               n_pair=len(pair), unmeasured=",".join(unmeasured), not_in_bitfam=",".join(sorted(set(pert_tfs) - set(tf_used))))).to_csv(f"{RUN}/denominators.tsv", sep="\t", header=False)
print(R.to_string()); print(P[P.analysis == "P1_per_tf_negothers"].round(3).to_string())
