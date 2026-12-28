"""04: independent Python cross-check of the own-mRNA AUROC in p04_per_tf_auroc.tsv (Mann-Whitney with average ranks
on log2(count / size_factor + 1), size factor = library size / mean library size within the cell set)."""
import numpy as np, pandas as pd, scipy.io, scipy.stats as st, sys
RUN0 = "/data/rba2/runs/r04_cellset_v1"
M = scipy.io.mmread(f"{RUN0}/counts_union.mtx").tocsr()
genes = pd.read_csv(f"{RUN0}/genes_union.tsv", header=None)[0].values; cells = pd.read_csv(f"{RUN0}/cells_union.tsv", header=None)[0].values
meta = pd.read_csv(f"{RUN0}/cells.tsv", sep="\t").set_index("cell").loc[cells]
s2 = pd.read_excel("/data/rba2/raw/literature/04/ADVS-12-e10745-s007.xlsx", header=3)
gi = {g: i for i, g in enumerate(genes)}; out = []
for cs in ("primary", "secondary"):
    m = meta[cs].values; X = M[:, m]; md = meta[m]
    lib = np.asarray(X.sum(0)).ravel(); sf = lib / lib.mean()
    lab = np.where(md.is_ctrl, "Scramble", md.tf)
    for tf in s2.TFs:
        sel = (lab == tf) | (lab == "Scramble"); y = lab[sel] == "Scramble"
        if (lab == tf).sum() == 0: out.append((cs, tf, np.nan)); continue
        v = np.log2(X[gi[tf]].toarray().ravel()[sel] / sf[sel] + 1)
        r = st.rankdata(v); n1 = y.sum(); n0 = (~y).sum()
        out.append((cs, tf, (r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)))
o = pd.DataFrame(out, columns=["cell_set", "tf", "auroc_own_py"])
if len(sys.argv) > 1:
    d = pd.read_csv(sys.argv[1], sep="\t").merge(o, on=["cell_set", "tf"])
    print("max |R - py| =", (d.auroc_own_mRNA - d.auroc_own_py).abs().max())
else:
    print(o.groupby("cell_set").auroc_own_py.describe()); print(o.to_string())
