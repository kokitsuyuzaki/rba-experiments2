"""Compare GRETA Zenodo 17872739 hg38 KnockTF matrix/meta with paper-02 Zenodo 7035528 (local). Record only."""
import sys, numpy as np, pandas as pd
g_mat, g_meta, p_mat, p_meta = sys.argv[1:5]
gm = pd.read_csv(g_meta, index_col=0); pm = pd.read_csv(p_meta, index_col=0)
gx = pd.read_csv(g_mat, index_col=0); px = pd.read_csv(p_mat, index_col=0)
print("GRETA meta", gm.shape, "mat", gx.shape); print("02 meta", pm.shape, "mat", px.shape)
print("meta index identical set:", set(gm.index) == set(pm.index), "n common", len(set(gm.index) & set(pm.index)))
c = gm.index.intersection(pm.index)
cols = [k for k in gm.columns if k in pm.columns]
for k in cols:
    a, b = gm.loc[c, k], pm.loc[c, k]
    if a.dtype.kind in "fi":
        print(k, "max|diff|", np.nanmax(np.abs(a.values - b.values)), "nan eq", (a.isna() == b.isna()).all())
    else:
        print(k, "n mismatched", int((a.astype(str) != b.astype(str)).sum()))
rows = gx.index.intersection(px.index); genes = gx.columns.intersection(px.columns)
print("mat rows common", len(rows), "genes GRETA", gx.shape[1], "genes 02", px.shape[1], "common", len(genes))
A = gx.loc[rows, genes].to_numpy(float); B = px.loc[rows, genes].to_numpy(float)
both = ~np.isnan(A) & ~np.isnan(B)
print("NaN GRETA", np.isnan(A).mean(), "NaN 02", np.isnan(B).mean(), "NaN pattern equal", (np.isnan(A) == np.isnan(B)).mean())
print("max|diff| on both-measured", np.nanmax(np.abs(A[both] - B[both])), "frac exactly equal", np.mean(A[both] == B[both]))
print("GRETA value summary", pd.Series(gx.to_numpy(float).ravel()).describe().to_dict())
# own-gene logFC in matrix vs meta logFC
own = [gx.at[i, gm.at[i, "TF"]] if gm.at[i, "TF"] in gx.columns else np.nan for i in gm.index]
d = np.abs(np.array(own, float) - gm["logFC"].to_numpy(float))
print("meta logFC vs matrix own-gene: n comparable", np.sum(~np.isnan(d)), "max|diff|", np.nanmax(d))
print("n experiments logFC< -0.5", int((gm["logFC"] < -0.5).sum()), "of", len(gm))
print("Tissue.Type top", gm["Tissue.Type"].value_counts().head(8).to_dict())
