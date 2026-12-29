"""C017 / BARTweb / TRAPT shared inputs (round 4): KnockTF v1 limma tables -> matrices, mapping, metadata.

Outputs (run dir):
  kt_log2fc.parquet      genes x 570 experiments (Log2FC; NaN = gene row absent from that table; never zero-filled)
  kt_pval.parquet        genes x 570 (limma P_value; '-' -> NaN)
  kt_meta.tsv            per experiment: sample_id, tf, column_id (ranking lists), method, GSE/ENCSR, PMID, IDs in 02 format,
                         n_genes, own_measured, own_log2fc, own_exact_zero, own_in_top200/600/1000, lambert_tf, duplicate group
  column_map.tsv         ranking-list column id -> sample_id (content match of top-200 lists)
Usage: python -I build_inputs.py <c017 extract dir> <TRAPT SD5 xlsx> <02 knockTF_meta.csv> <lambert TF list> <outdir>
"""
import glob
import hashlib
import os
import re
import sys

import numpy as np
import pandas as pd

ext, sd5_path, meta02_path, lambert_path, out = sys.argv[1:6]
os.makedirs(out, exist_ok=True)
kt = os.path.join(ext, "knockTF/knockTF")

# --- full limma tables
tabs = {}
for f in sorted(glob.glob(f"{kt}/knockTF/*.txt")):
    s = os.path.basename(f)[:-4]
    d = pd.read_csv(f, na_values=["-"], low_memory=False)
    d = d.dropna(subset=["Gene"])
    assert d.Gene.is_unique, s
    tabs[s] = d
samples = sorted(tabs, key=lambda s: tuple(int(x) for x in s.split("_")[1:]))
assert len(samples) == 570

lfc = pd.DataFrame({s: tabs[s].set_index("Gene").Log2FC.astype(float) for s in samples})
pv = pd.DataFrame({s: tabs[s].set_index("Gene").P_value.astype(float) for s in samples})
lfc.to_parquet(f"{out}/kt_log2fc.parquet")
pv.to_parquet(f"{out}/kt_pval.parquet")

# --- top-G lists: rule = first G rows by KnockTF 'Rank' (verified exact for 570/570 in build_mapping.py)
def topG(s, G):
    return tabs[s].sort_values("Rank", kind="mergesort").Gene.head(G).tolist()

# --- column map by exact content of the distributed top-200 list (ties: identical tables -> assign in order)
lists200 = {}
for f in sorted(glob.glob(f"{kt}/knockTF_200/*_200.txt")):
    col = os.path.basename(f)[: -len("_200.txt")]
    lists200[col] = [l.strip() for l in open(f) if l.strip()]
by_content = {}
for s in samples:
    by_content.setdefault(tuple(topG(s, 200)), []).append(s)
cmap = []
used = {}
for col in sorted(lists200, key=lambda c: int(c.rsplit("_", 1)[1])):
    cands = by_content.get(tuple(lists200[col]), [])
    k = used.get(tuple(lists200[col]), 0)
    used[tuple(lists200[col])] = k + 1
    cmap.append(dict(column_id=col, tf_in_column=col.rsplit("_", 1)[0], col_index=int(col.rsplit("_", 1)[1]),
                     sample_id=cands[k] if k < len(cands) else None, n_identical_tables=len(cands)))
cmap = pd.DataFrame(cmap)
assert cmap.sample_id.notna().all() and cmap.sample_id.is_unique
cmap.to_csv(f"{out}/column_map.tsv", sep="\t", index=False)

# --- metadata
sd5 = pd.read_excel(sd5_path, header=2)
sd5 = sd5.rename(columns={"DatasetID": "sample_id"})
m02 = pd.read_csv(meta02_path, index_col=0)
lam = set(l.strip() for l in open(lambert_path) if l.strip())
def id02(s):
    a, b, c = s.split("_")
    return f"{a}_{b}_{int(c):03d}"
meta = []
for s in samples:
    d = tabs[s]
    tf = d.TF.iloc[0]
    own = d[d.Gene == tf]
    r = dict(sample_id=s, tf=tf, id_02_format=id02(s), n_genes=len(d),
             own_measured=len(own) > 0,
             own_log2fc=float(own.Log2FC.iloc[0]) if len(own) else np.nan,
             own_pval=float(own.P_value.iloc[0]) if len(own) else np.nan,
             pval_available=bool(d.P_value.notna().any()),
             n_exact_zero_lfc=int((d.Log2FC == 0).sum()),
             lambert_tf=tf in lam)
    r["own_exact_zero"] = bool(r["own_measured"] and r["own_log2fc"] == 0)
    for G in (200, 500, 600, 1000):
        r[f"own_in_top{G}_absfc"] = tf in set(topG(s, G))
    # top 500 up / down by Log2FC (TRAPT-like cut on the KnockTF table; TRAPT's own DE not available)
    up = d[d.Log2FC > 0].sort_values("Log2FC", ascending=False).Gene.head(500)
    dn = d[d.Log2FC < 0].sort_values("Log2FC").Gene.head(500)
    r["own_in_up500"] = tf in set(up)
    r["own_in_down500"] = tf in set(dn)
    # BARTweb-like FC1.5 sets (KnockTF up_down calls)
    r["n_up_fc15"] = int((d.up_down == 1).sum())
    r["n_down_fc15"] = int((d.up_down == 2).sum())
    r["own_in_down_fc15"] = bool(((d.Gene == tf) & (d.up_down == 2)).any())
    r["own_in_up_fc15"] = bool(((d.Gene == tf) & (d.up_down == 1)).any())
    r["content_md5"] = hashlib.md5(pd.util.hash_pandas_object(
        d.drop(columns=["Sample_ID"]).sort_values("Gene").reset_index(drop=True), index=False).values.tobytes()).hexdigest()[:10]
    meta.append(r)
meta = pd.DataFrame(meta)
meta = meta.merge(cmap[["sample_id", "column_id"]], on="sample_id", how="left")
meta = meta.merge(sd5[["sample_id", "TF", "Knock.Method", "BiosampleName", "ProfileID", "Platform", "PubmedID",
                       "Sequencing_method", "Case", "Control"]].rename(columns={"TF": "tf_sd5"}), on="sample_id", how="left")
m02s = m02[["TF", "Knock.Method", "Biosample.Name", "Profile.ID", "Pubmed.ID", "logFC", "Data.Source"]].add_suffix("_02")
meta = meta.merge(m02s, left_on="id_02_format", right_index=True, how="left")
meta["dup_group"] = meta.groupby("content_md5").sample_id.transform(lambda x: "|".join(x) if len(x) > 1 else "")
# resampling unit: PMID; fallback ProfileID
pm = meta.PubmedID.astype(str).str.replace(r"\.0$", "", regex=True)
meta["resample_pmid"] = np.where(pm.isin(["nan", "-", ""]), "GSE:" + meta.ProfileID.astype(str), "PMID:" + pm)
meta["resample_series"] = meta.ProfileID.astype(str)
meta.to_csv(f"{out}/kt_meta.tsv", sep="\t", index=False)

chk = dict(
    n=len(meta), tf_match_sd5=(meta.tf == meta.tf_sd5).mean(), tf_match_02=(meta.tf == meta["TF_02"]).mean(),
    gse_match_02=(meta.ProfileID.astype(str) == meta["Profile.ID_02"].astype(str)).mean(),
    own_lfc_match_02=np.nanmean(np.isclose(meta.own_log2fc, meta.logFC_02, atol=1e-4)),
    own_measured=meta.own_measured.sum(), n_regulators=meta.tf.nunique(),
    n_lambert_tf_regulators=meta.loc[meta.lambert_tf, "tf"].nunique(), n_pmid=meta.resample_pmid.nunique(),
    n_series=meta.resample_series.nunique(), n_dup_groups=(meta.dup_group != "").sum())
print(chk)
pd.Series(chk).to_csv(f"{out}/build_checks.tsv", sep="\t", header=False)
