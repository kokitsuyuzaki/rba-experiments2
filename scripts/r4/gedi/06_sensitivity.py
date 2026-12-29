"""GEDI sensitivity analyses (pre-spec S1, S2) + leave-GSC-out (post-hoc, GSC is the one TF whose reimplemented AUROC deviates)."""
import sys
sys.path.insert(0, "/home/ubuntu/rba-experiments2/scripts")
import pandas as pd
from rba2.selfmrna import paired_bootstrap
RUN = "/data/rba2/runs/r4_gedi_v1"
PP = pd.read_csv(f"{RUN}/own_vs_published_per_tf.tsv", sep="\t", dtype={"eval_batch": str})
own = pd.read_csv(f"{RUN}/own_per_tf.tsv", sep="\t", dtype={"eval_batch": str})
PP = PP.merge(own[["eval_batch", "tf", "own_auc_negscramble", "det_ctrl"]], on=["eval_batch", "tf"])
rows = []
for panel, g in list(PP.groupby("panel")) + [("SuppFig11a+b", PP)]:
    for lab, sub, owncol in [("S1 own negatives=Scramble (method values unchanged; descriptive)", g, "own_auc_negscramble"),
                             ("S2 TFs with control detection rate >= 0.10", g[g.det_ctrl >= 0.10], "own_auc"),
                             ("S2 TFs with control detection rate < 0.10", g[g.det_ctrl < 0.10], "own_auc"),
                             ("post-hoc leave GSC out", g[g.tf != "GSC"], "own_auc")]:
        if len(sub) == 0:
            rows.append(dict(panel=panel, analysis=lab, n=0)); continue
        d = sub["GEDI hyperellipsoid"] - sub[owncol]
        m, lo, hi, ng = paired_bootstrap(d, sub.tf)
        rows.append(dict(panel=panel, analysis=lab, n=len(sub), gedi_mean=sub["GEDI hyperellipsoid"].mean(), own_mean=sub[owncol].mean(), diff=m, ci_lo=lo, ci_hi=hi, n_tf_clusters=ng))
R = pd.DataFrame(rows); R.to_csv(f"{RUN}/sensitivity.tsv", sep="\t", index=False); print(R.round(3).to_string())
