"""Map ranking-list column IDs (<TF>_<idx>) to KnockTF Sample_ID (DataSet_XX_YY) by matching the
distributed top-200 gene list against candidate cuts of each full limma table with the same TF.
Also records which ordering rule reproduces the distributed top-G lists exactly (200/600/1000)."""
import pandas as pd, numpy as np, glob, os, re, sys
base, out = sys.argv[1], sys.argv[2]
kt = os.path.join(base, "knockTF/knockTF")
full = {}
for f in sorted(glob.glob(f"{kt}/knockTF/*.txt")):
    d = pd.read_csv(f)
    full[os.path.basename(f)[:-4]] = d
def orders(d):
    d = d.dropna(subset=["Gene"])
    return {"Rank": d.sort_values("Rank", kind="mergesort").Gene.tolist(),
            "P_value": d.sort_values("P_value", kind="mergesort").Gene.tolist(),
            "absLog2FC": d.reindex(d.Log2FC.abs().sort_values(ascending=False, kind="mergesort").index).Gene.tolist()}
ords = {s: orders(d) for s, d in full.items()}
tf_of = {s: d.TF.iloc[0] for s, d in full.items()}
recs = []
for f in sorted(glob.glob(f"{kt}/knockTF_200/*_200.txt")):
    col = os.path.basename(f)[:-len("_200.txt")]
    tf, i = col.rsplit("_", 1)
    g = [l.strip() for l in open(f) if l.strip()]
    best = None
    for s in [s for s in full if tf_of[s] == tf]:
        for rule, o in ords[s].items():
            ov = len(set(o[:200]) & set(g)) / len(g)
            exact = o[:len(g)] == g
            if best is None or (ov, exact) > (best[2], best[3]):
                best = (s, rule, ov, exact)
    rec = dict(column_id=col, tf=tf, col_index=int(i), sample_id=best[0] if best else None,
               rule=best[1] if best else None, overlap200=best[2] if best else np.nan, exact_order200=best[3] if best else False, n200=len(g))
    # check 600 / 1000 with the same rule
    for G in (600, 1000):
        fg = f"{kt}/knockTF_{G}/{col}_{G}.txt"
        if best and os.path.exists(fg):
            gg = [l.strip() for l in open(fg) if l.strip()]
            o = ords[best[0]][best[1]]
            rec[f"overlap{G}"] = len(set(o[:G]) & set(gg)) / len(gg)
            rec[f"n{G}"] = len(gg)
    recs.append(rec)
r = pd.DataFrame(recs)
# uniqueness
r["sample_dup"] = r.sample_id.duplicated(keep=False)
r.to_csv(out, sep="\t", index=False)
print(r.rule.value_counts(), r.exact_order200.mean(), r.overlap200.describe(), r.sample_dup.sum(), r[["overlap600","overlap1000"]].describe())
print(r.sort_values("overlap200").head(10))
