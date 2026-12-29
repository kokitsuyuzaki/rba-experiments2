"""Explore: map ranking-list column 'TF_idx' to KnockTF DataSet files, and how top-G sets were cut."""
import pandas as pd, numpy as np, glob, os, re, sys
base = sys.argv[1]
kt = os.path.join(base, "knockTF/knockTF")
files = {}
for f in glob.glob(f"{kt}/knockTF/*.txt"):
    m = re.match(r"DataSet_(\d+)_(\d+)\.txt", os.path.basename(f))
    files[(int(m.group(1)), int(m.group(2)))] = f
def idx(s, k):
    return (s - 1) * 364 + k
recs = []
for (s, k), f in sorted(files.items()):
    i = idx(s, k)
    d = pd.read_csv(f)
    tf = d.TF.iloc[0]
    top = glob.glob(f"{kt}/knockTF_200/*_{i}_200.txt")
    topname = os.path.basename(top[0]).rsplit("_", 2)[0] if top else None
    g200 = [l.strip() for l in open(top[0])] if top else []
    rr = dict(sample=f"DataSet_{s:02d}_{k:02d}", idx=i, tf=tf, topname=topname, n=len(d))
    d = d.dropna(subset=["Gene"])
    for name, order in [("rank", d.sort_values("Rank")), ("p", d.sort_values(["P_value"], kind="mergesort")),
                        ("absfc", d.reindex(d.Log2FC.abs().sort_values(ascending=False, kind="mergesort").index))]:
        rr["ov_" + name] = len(set(order.Gene.head(200)) & set(g200)) / max(1, len(g200))
    recs.append(rr)
r = pd.DataFrame(recs)
print((r.tf == r.topname).mean(), r[r.tf != r.topname].head())
print(r[["ov_rank", "ov_p", "ov_absfc"]].describe())
r.to_csv(sys.argv[2], sep="\t", index=False)
