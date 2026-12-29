"""GEDI Supp Fig 11: reproduction checks (R1 TF selection, R2 decoupleR per-TF AUROC vs Source Data).

run_id r4_gedi_v1. Python: rba2-dcp, PYTHONPATH=scripts. Reads Source Data (MOESM7.xlsx) as data (run with -I).
Outputs: results/tables/r4_gedi_repro.tsv, /data/rba2/runs/r4_gedi_v1/{published_per_tf.tsv, published_curve.tsv, r1_tfsets.tsv, repro_auroc.tsv}
"""
import sys
sys.path.insert(0, "/home/ubuntu/rba-experiments2/scripts")
import numpy as np, pandas as pd
from rba2.metrics import auroc

RUN = "/data/rba2/runs/r4_gedi_v1"; T = "/home/ubuntu/rba-experiments2/results/tables"
SD = "/data/rba2/raw/r4/gedi/supp/41467_2024_50963_MOESM7_ESM.xlsx"
PANEL = {"SuppFig11a": ("1", "2"), "SuppFig11b": ("2", "1")}   # (train, eval)

pub, curve = [], []
for s, (tb, eb) in PANEL.items():
    d = pd.read_excel(SD, sheet_name=s, header=1)
    L = d.iloc[:, 1:4].dropna(); L.columns = ["mean_auc", "pvalue", "method"]
    L["panel"], L["train_batch"], L["eval_batch"] = s, tb, eb; curve.append(L)
    R = d.iloc[:, 5:8].dropna(); R.columns = ["auc", "tf", "method"]
    R["panel"], R["train_batch"], R["eval_batch"] = s, tb, eb; pub.append(R)
pub = pd.concat(pub); curve = pd.concat(curve)
pub.to_csv(f"{RUN}/published_per_tf.tsv", sep="\t", index=False); curve.to_csv(f"{RUN}/published_curve.tsv", sep="\t", index=False)
pubsets = {s: set(pub.loc[pub.panel == s, "tf"]) for s in PANEL}

# R1: TF selection
pv = pd.read_csv(f"{RUN}/train_lrt_pvalues.tsv", sep="\t", dtype={"train_batch": str})
meta = pd.read_csv(f"{RUN}/cells.tsv", sep="\t", dtype={"batch": str})
r1 = []
for v, g in pv.groupby("variant"):
    for s, (tb, eb) in PANEL.items():
        evtf = set(meta.loc[meta.batch == eb, "tf"]) - {"Scramble"}
        gg = g[(g.train_batch == tb) & g.tf.isin(evtf)]
        sel = set(gg.loc[gg.p <= 1e-5, "tf"])
        r1.append(dict(variant=v, panel=s, n_eval_tfs=len(gg), n_sel=len(sel), n_pub=len(pubsets[s]),
                       n_match=len(sel & pubsets[s]), missing=",".join(sorted(pubsets[s] - sel)), extra=",".join(sorted(sel - pubsets[s])),
                       exact=sel == pubsets[s]))
r1 = pd.DataFrame(r1); r1.to_csv(f"{RUN}/r1_tfsets.tsv", sep="\t", index=False)
print(r1.to_string())

# R2: decoupleR per-TF AUROC on evaluation batch, positives = TF guide cells, negatives = all other eval cells, higher = perturbed
SUF = sys.argv[1] if len(sys.argv) > 1 else ""   # "" = R decoupleR 2.16.0, "_py" = decoupler-py 2.1.1
sc = pd.read_csv(f"{RUN}/eval_decoupler_scores{SUF}.tsv.gz", sep="\t", dtype={"train_batch": str, "eval_batch": str})
rows = []
for (m, tb, eb), g in sc.groupby(["method", "train_batch", "eval_batch"]):
    M = g.pivot(index="condition", columns="source", values="score")
    lab = meta.set_index("cell").loc[M.index, "tf"]
    for t in M.columns:
        y = (lab == t).values
        if y.sum() == 0: continue
        rows.append(dict(method=m, train_batch=tb, eval_batch=eb, tf=t, n_pos=int(y.sum()), n_neg=int((~y).sum()),
                         auc_hi=auroc(y, M[t].values)))
rep = pd.DataFrame(rows); rep.to_csv(f"{RUN}/repro_auroc{SUF}.tsv", sep="\t", index=False)
out = []
for s, (tb, eb) in PANEL.items():
    for m in sorted(rep.method.unique()):
        P = pub[(pub.panel == s) & (pub.method == m)].set_index("tf").auc
        Rr = rep[(rep.method == m) & (rep.train_batch == tb)].set_index("tf").auc_hi
        c = P.index.intersection(Rr.index)
        dd = (Rr[c] - P[c])
        out.append(dict(candidate_id="gedi", figure_panel=s + "_right", method=m, quantity="per-TF AUROC (p<=1e-5 TFs)",
                        n_published=len(P), n_reproduced=len(c), published_mean=P[c].mean(), reproduced_mean=Rr[c].mean(),
                        max_abs_diff=dd.abs().max(), n_within_002=int((dd.abs() <= 0.02).sum()), pearson=np.corrcoef(P[c], Rr[c])[0, 1],
                        tolerance="per-TF |diff|<=0.02", run_type="independent_reimpl", impl="decoupleR-R 2.16.0" if SUF == "" else "decoupler-py 2.1.1"))
        # left panel p<=1 mean over all evaluated TFs
        Pl = curve[(curve.panel == s) & (curve.method == m) & (curve.pvalue == 1)].mean_auc.iloc[0]
        out.append(dict(candidate_id="gedi", figure_panel=s + "_left_p1", method=m, quantity="mean AUROC all TFs (p<=1)",
                        n_published=np.nan, n_reproduced=int(Rr.notna().sum()), published_mean=Pl, reproduced_mean=Rr.mean(),
                        max_abs_diff=abs(Rr.mean() - Pl), tolerance="|diff|<=0.02", run_type="independent_reimpl", impl="decoupleR-R 2.16.0" if SUF == "" else "decoupler-py 2.1.1"))
out = pd.DataFrame(out)
print(out.to_string())
out.to_csv(f"{RUN}/repro_summary_decoupler{SUF}.tsv", sep="\t", index=False)
