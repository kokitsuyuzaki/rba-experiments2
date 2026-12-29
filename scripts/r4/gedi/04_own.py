"""GEDI Supp Fig 11: own-mRNA on the same evaluation cells / TFs / labels (pre-spec docs/r4_prespec/gedi.md).

Own score = logNormCounts (scran, whole dataset) of the TF's own gene in the evaluation batch; lower = perturbed (CRISPRi).
Positives = evaluation-batch cells with any guide of the TF; negatives = all other evaluation-batch cells.
Method values = authors' per-TF AUROC from Source Data (run_type reported). run_id r4_gedi_v1.
"""
import sys
sys.path.insert(0, "/home/ubuntu/rba-experiments2/scripts")
import numpy as np, pandas as pd, scipy.io
from rba2.selfmrna import own_score_matrix, cell_auroc, label_permutation_invariant, paired_bootstrap

RUN = "/data/rba2/runs/r4_gedi_v1"
meta = pd.read_csv(f"{RUN}/cells.tsv", sep="\t", dtype={"batch": str}).set_index("cell")
genes = open(f"{RUN}/genes.txt").read().split(); cells = open(f"{RUN}/cells.txt").read().split()
assert cells == list(meta.index)
L = scipy.io.mmread(f"{RUN}/logcounts_all.mtx").tocsr()
gi = {g: i for i, g in enumerate(genes)}
tfs = sorted(set(meta.tf) - {"Scramble"})
rows = [t for t in tfs if t in gi]
E = pd.DataFrame(L[[gi[t] for t in rows]].toarray(), index=rows, columns=cells)
build = lambda expr, cand: own_score_matrix(expr, cand)
assert label_permutation_invariant(build, E, tfs, meta.tf.to_dict())
O = build(E, tfs).T.loc[meta.index]
unmeasured = [t for t in tfs if O[t].isna().all()]
pub = pd.read_csv(f"{RUN}/published_per_tf.tsv", sep="\t", dtype={"train_batch": str, "eval_batch": str})
curve = pd.read_csv(f"{RUN}/published_curve.tsv", sep="\t")
pv = pd.read_csv(f"{RUN}/train_lrt_pvalues.tsv", sep="\t", dtype={"train_batch": str})
SUF = sys.argv[1] if len(sys.argv) > 1 else "_py"   # which reimplementation feeds the additional all-TF rows
rep = pd.read_csv(f"{RUN}/repro_auroc{SUF}.tsv", sep="\t", dtype={"train_batch": str, "eval_batch": str})
VAR = open(f"{RUN}/r1_chosen_variant.txt").read().strip()

own = []
for eb in ["1", "2"]:
    sub = meta[meta.batch == eb]
    ctrl = sub.tf == "Scramble"
    for t in tfs:
        pos = sub.tf == t
        if pos.sum() == 0 or t in unmeasured: continue
        keep = pos | ctrl
        own.append(dict(eval_batch=eb, tf=t, n_pos=int(pos.sum()), n_neg=int((~pos).sum()), own_auc=cell_auroc(O.loc[sub.index, t], pos, -1),
                        own_auc_negscramble=cell_auroc(O.loc[sub.index[keep.values], t], pos[keep], -1),
                        own_auc_absdir=max(cell_auroc(O.loc[sub.index, t], pos, -1), 1 - cell_auroc(O.loc[sub.index, t], pos, -1)),
                        det_ctrl=float((O.loc[sub.index[ctrl.values], t] > 0).mean())))
own = pd.DataFrame(own); own.to_csv(f"{RUN}/own_per_tf.tsv", sep="\t", index=False)

res, per = [], []
methods = sorted(pub.method.unique())
for panel, (tb, eb) in {"SuppFig11a": ("1", "2"), "SuppFig11b": ("2", "1")}.items():
    P = pub[pub.panel == panel].pivot(index="tf", columns="method", values="auc")
    o = own[own.eval_batch == eb].set_index("tf").own_auc
    common = [t for t in P.index if t in o.index]
    for m in methods:
        d = P.loc[common, m] - o[common]
        mean, lo, hi, ng = paired_bootstrap(d, pd.Series(common, index=common))
        res.append(dict(panel=panel, train_batch=tb, eval_batch=eb, tf_set="p<=1e-5 (published)", method=m, n_published=len(P), n_common=len(common),
                        method_mean=P.loc[common, m].mean(), own_mean=o[common].mean(), diff=mean, ci_lo=lo, ci_hi=hi,
                        method_wins=int((d > 0).sum()), own_wins=int((d < 0).sum())))
    for t in common:
        per.append(dict(panel=panel, eval_batch=eb, tf=t, own_auc=o[t], **{f"{m}": P.loc[t, m] for m in methods}))
    # rank including own (mean over common TFs)
# pooled over both directions (TF clusters)
PP = pd.DataFrame(per)
for m in methods:
    d = PP[m] - PP.own_auc
    mean, lo, hi, ng = paired_bootstrap(d, PP.tf)
    res.append(dict(panel="SuppFig11a+b", tf_set="p<=1e-5 (published), both directions", method=m, n_common=len(PP), method_mean=PP[m].mean(),
                    own_mean=PP.own_auc.mean(), diff=mean, ci_lo=lo, ci_hi=hi, method_wins=int((d > 0).sum()), own_wins=int((d < 0).sum()),
                    note=f"{ng} TF clusters"))
R = pd.DataFrame(res); R.to_csv(f"{RUN}/own_vs_published.tsv", sep="\t", index=False); PP.to_csv(f"{RUN}/own_vs_published_per_tf.tsv", sep="\t", index=False)

# threshold curve with reproduced TF sets (chosen variant) and own mean; all-TF (p<=1) aggregate
cur = []
for panel, (tb, eb) in {"SuppFig11a": ("1", "2"), "SuppFig11b": ("2", "1")}.items():
    evtf = set(meta.loc[meta.batch == eb, "tf"]) - {"Scramble"}
    g = pv[(pv.variant == VAR) & (pv.train_batch == tb) & pv.tf.isin(evtf)]
    o = own[own.eval_batch == eb].set_index("tf")
    u = rep[(rep.method == "ulm") & (rep.train_batch == tb)].set_index("tf").auc_hi
    for thr in sorted(curve.pvalue.unique(), reverse=True):
        sel = [t for t in g.loc[g.p <= thr, "tf"] if t in o.index]
        pubm = curve[(curve.panel == panel) & (curve.pvalue == thr)].set_index("method").mean_auc
        cur.append(dict(panel=panel, pvalue=thr, n_tf_reproduced_set=len(sel), own_mean=o.loc[sel, "own_auc"].mean() if sel else np.nan,
                        ulm_reimpl_mean=u.reindex(sel).mean() if sel else np.nan,
                        pub_gedi_hyperellipsoid=pubm.get("GEDI hyperellipsoid"), pub_gedi_hyperplane=pubm.get("GEDI hyperplane"),
                        pub_ulm=pubm.get("ulm"), pub_best=pubm.max(), pub_best_method=pubm.idxmax()))
C = pd.DataFrame(cur); C.to_csv("/home/ubuntu/rba-experiments2/results/plot_data/r4_gedi_threshold_curve.tsv", sep="\t", index=False)
# all-TF: reimplemented ulm vs own, paired per TF (additional condition; not GEDI)
allres = []
for panel, (tb, eb) in {"SuppFig11a": ("1", "2"), "SuppFig11b": ("2", "1")}.items():
    o = own[own.eval_batch == eb].set_index("tf").own_auc
    for m in sorted(rep.method.unique()):
        u = rep[(rep.method == m) & (rep.train_batch == tb)].set_index("tf").auc_hi
        c = [t for t in u.index if t in o.index]
        d = u[c] - o[c]
        mean, lo, hi, ng = paired_bootstrap(d, pd.Series(c, index=c))
        allres.append(dict(panel=panel, method=m + (" (reimpl, decoupler-py 2.1.1)" if SUF == "_py" else " (reimpl, decoupleR 2.16.0)"), n_tf=len(c), method_mean=u[c].mean(), own_mean=o[c].mean(), diff=mean, ci_lo=lo, ci_hi=hi,
                           method_wins=int((d > 0).sum()), own_wins=int((d < 0).sum())))
A = pd.DataFrame(allres); A.to_csv(f"{RUN}/alltf_reimpl_vs_own.tsv", sep="\t", index=False)
print("unmeasured", unmeasured)
print(R.round(3).to_string()); print(PP.round(3).to_string()); print(C.round(3).to_string()); print(A.round(3).to_string())
print(own.round(3).to_string())
