"""04 (Hu 2025, metaTF) Fig. 2a / Tables S1-S2 benchmark: reconstruct the GSE127202 CRISPRi cell set.

run_type: independent_reimpl (of the preprocessing in vignettes/CRISPRi_analysis.Rmd section 1), run_id r04_cellset_v1.
Rule (from the Rmd + Experimental Section "Preprocessing of Single-Cell CRISPRi Data"):
  * expression = GEO GSM3630200/GSM3630201 cellranger filtered matrices (17,234 cells, 26,525 features incl. 160 guide rows)
  * guide call  = cells with exactly one guide feature with UMI > 0 in the expression matrix (multi-guide cells removed)
  * guides with >= 10 cells kept; controls = Scramble guides
  * per guide: raw-count mean of the target TF, logFC = log2(mean_pos) - log2(mean_ctrl), Welch t-test (R t.test default)
  * evaluation cells (primary) = cells of guides with P < 0.05 & logFC < -1 ("diff") + all Scramble cells
The assignment rule was chosen because it reproduces every mean_pos / mean_ctrl in Table S1 (checked below); other rules
tried (gAmp-only, expr+gAmp, gAmp thresholds) were rejected because they did not reproduce Table S1.
Secondary cell set (declared before computing any AUROC): all guides with >= 10 cells of the Table S2 TFs (no own-mRNA
selection of guides) + Scramble cells.
"""
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.io, scipy.stats as st, os
P = "/data/rba2/processed/p04"; RUN = "/data/rba2/runs/r04_cellset_v1"; T = "/home/ubuntu/rba-experiments2/results/tables"
LIT = "/data/rba2/raw/literature/04"; P03 = "/data/rba2/raw/p03/data_zenodo/in_vitro_benchmark/crispri"
os.makedirs(RUN, exist_ok=True)

def load(rep):
    m = sp.load_npz(f"{P}/expr_rep{rep}.npz").tocsc()
    g = pd.read_csv(f"{P}/expr_rep{rep}_genes.tsv", header=None)[0].values
    c = pd.read_csv(f"{P}/expr_rep{rep}_cells.tsv", header=None)[0].values
    return m, g, c
(m1, g1, c1), (m2, g2, c2) = load(1), load(2)
assert (g1 == g2).all()
genes = g1; X = sp.hstack([m1, m2]).tocsr(); cells = np.concatenate([c1, c2])
assert len(set(genes)) == len(genes), "duplicate gene symbols"
gi = np.array(["_gRNA" in g for g in genes]); gnames = genes[gi]
Gm = X[gi].toarray()
nguide = (Gm > 0).sum(0)
guide = np.where(nguide == 1, gnames[Gm.argmax(0)], None)
lab = pd.Series(guide, index=cells)
vc = lab.value_counts()
ctrl_guides = sorted(g for g in vc.index if g.startswith("Scramble") and vc[g] >= 10)
ctrl = lab.isin(ctrl_guides).values
gidx = {g: i for i, g in enumerate(genes)}

s1 = pd.read_excel(f"{LIT}/ADVS-12-e10745-s008.xlsx", header=3)
s2 = pd.read_excel(f"{LIT}/ADVS-12-e10745-s007.xlsx", header=3)
tf40 = list(s2.TFs)

rows = []
for g in sorted(set(vc.index) | set(s1["sample"])):
    if g.startswith("Scramble"): continue
    tf = g.split("_")[0]; n = int(vc.get(g, 0)); pos = (lab == g).values
    if tf in gidx and n > 0:
        v = X[gidx[tf]].toarray().ravel().astype(float)
        mp, mc = v[pos].mean(), v[ctrl].mean()
        lfc = np.log(mp + 1e-3) - np.log(mc + 1e-3)   # matches Table S1 (natural log, pseudocount 0.001); Rmd shows log2 without pseudocount
        lfc_rmd = (np.log2(mp) if mp > 0 else -np.inf) - np.log2(mc)
        p = st.ttest_ind(v[pos], v[ctrl], equal_var=False).pvalue if n > 1 else np.nan
    else:
        mp = mc = lfc = lfc_rmd = p = np.nan
    rows.append(dict(sample=g, tf=tf, tf_in_matrix=tf in gidx, n_cells=n, mean_pos=mp, mean_ctrl=mc, logFC=lfc, logFC_log2_rmd=lfc_rmd, pval=p))
R = pd.DataFrame(rows)
R["type_repro"] = np.where((R.pval < 0.05) & (R.logFC < -1), "diff", "not_diff")
R = R.merge(s1.rename(columns={"mean_pos": "mean_pos_rep", "mean_ctrl": "mean_ctrl_rep", "logFC": "logFC_rep", "p-value": "pval_rep", "type": "type_rep"}),
            on="sample", how="left")
R["in_tableS1"] = R.type_rep.notna()
R["mean_pos_match"] = np.isclose(R.mean_pos, R.mean_pos_rep, atol=5e-6)
R["mean_ctrl_match"] = np.isclose(R.mean_ctrl, R.mean_ctrl_rep, atol=5e-6)
# The Rmd formula (log2(mean_pos) - log2(mean_ctrl)) does NOT reproduce Table S1 (ratio ~0.69 = ln 2; finite values at
# mean_pos = 0). ln(mean + 0.001) reproduces it, so the published threshold "logFC < -1" is on the natural-log scale.
R["logFC_match"] = np.isclose(R.logFC, R.logFC_rep, atol=5e-5)
R["type_repro_log2_rmd"] = np.where((R.pval < 0.05) & (R.logFC_log2_rmd < -1), "diff", "not_diff")
R["pval_rel_diff"] = (R.pval - R.pval_rep).abs() / R.pval_rep
R["type_match"] = R.type_repro == R.type_rep
R["n_ge10"] = R.n_cells >= 10
R["in_tableS2"] = R.tf.isin(tf40)
R.to_csv(f"{T}/p04_tableS1_repro.tsv", sep="\t", index=False)
S = R[R.in_tableS1]
print("Table S1 rows", len(S), "mean_pos match", S.mean_pos_match.sum(), "mean_ctrl match", S.mean_ctrl_match.sum(),
      "logFC match", S.logFC_match.sum(), "type(log2 Rmd) match", (S.type_repro_log2_rmd == S.type_rep).sum(),
      "type match", S.type_match.sum(), "max rel p diff", S.pval_rel_diff.max())

diff_guides = list(S.loc[S.type_rep == "diff", "sample"])
prim_guides = [g for g in diff_guides if g.split("_")[0] in tf40]      # Table S2 TFs only (40 TFs in Fig. 2a)
sec_guides = list(R.loc[R.n_ge10 & R.in_tableS2 & R.tf_in_matrix, "sample"])
meta = pd.DataFrame({"cell": cells, "rep": [c[:9] for c in cells], "n_guides": nguide, "guide": guide})
meta["tf"] = meta.guide.str.split("_").str[0]
meta["is_ctrl"] = meta.guide.isin(ctrl_guides)
meta["primary_alldiff"] = meta.guide.isin(diff_guides) | meta.is_ctrl      # Rmd col_data_filter (all diff guides of Table S1)
meta["primary"] = meta.guide.isin(prim_guides) | meta.is_ctrl             # restricted to the 40 Table S2 TFs
meta["secondary"] = meta.guide.isin(sec_guides) | meta.is_ctrl
# overlap with 03's Zenodo extract of the same experiment
import subprocess
p03 = subprocess.run(["/data/conda/envs/rba2-metatf/bin/Rscript", "-e",
    f'e<-new.env();load("{P03}/guide_matrix.RData",envir=e);g<-e[[ls(e)[1]]];'
    'd<-data.frame(cell=rownames(g),guide=colnames(g)[apply(g,1,which)]);write.table(d,stdout(),sep="\\t",quote=FALSE,row.names=FALSE)'],
    capture_output=True, text=True, check=True).stdout
p03 = pd.read_csv(pd.io.common.StringIO(p03), sep="\t"); p03["guide"] = p03.guide.str.replace("-gRNA", "_gRNA")
meta = meta.merge(p03.rename(columns={"guide": "guide_p03"}), on="cell", how="left")
meta["in_p03"] = meta.guide_p03.notna()
meta.to_csv(f"{RUN}/cells.tsv", sep="\t", index=False)

summ = []
def add(name, mask, note):
    m = meta[mask]
    summ.append(dict(set=name, n_cells=len(m), n_ctrl_cells=int(m.is_ctrl.sum()), n_pert_cells=int((~m.is_ctrl).sum()),
                     n_guides=m.guide.nunique(), n_ctrl_guides=m[m.is_ctrl].guide.nunique(), n_tfs=m[~m.is_ctrl].tf.nunique(),
                     n_in_p03=int(m.in_p03.sum()), p03_same_guide=int((m.guide == m.guide_p03).sum()), note=note))
add("geo_all", np.ones(len(meta), bool), "GEO filtered matrices, both replicates")
add("single_guide", meta.n_guides == 1, "exactly one guide feature with UMI>0")
add("primary_alldiff", meta.primary_alldiff, "Rmd col_data_filter: Table S1 diff guides (all 43 TFs) + Scramble")
add("primary", meta.primary, "primary evaluation: Table S1 diff guides of the 40 Table S2 TFs + Scramble")
add("secondary", meta.secondary, "secondary: all >=10-cell guides of the 40 Table S2 TFs (no own-mRNA guide selection) + Scramble")
add("p03_extract", meta.in_p03, "cells present in 03's Zenodo extract (in_vitro_benchmark/crispri)")
summ.append(dict(set="paper_reported", n_cells=4325, n_guides=106, n_tfs=40, note="Experimental Section: 4325 cells, 40 TFs, 106 samples"))
pd.DataFrame(summ).to_csv(f"{T}/p04_cellset_summary.tsv", sep="\t", index=False)
print(pd.DataFrame(summ).to_string())
print("p03 cells not in GEO filtered:", len(set(p03.cell) - set(cells)))

# counts for the union of evaluation sets (all genes with >= 1 count in the union; guide features kept as in the Rmd)
u = (meta.primary_alldiff | meta.secondary).values
Xu = X[:, np.where(u)[0]]
keep = np.asarray(Xu.sum(1)).ravel() > 0
scipy.io.mmwrite(f"{RUN}/counts_union.mtx", Xu[keep].tocoo(), field="integer")
pd.Series(genes[keep]).to_csv(f"{RUN}/genes_union.tsv", index=False, header=False)
pd.Series(cells[u]).to_csv(f"{RUN}/cells_union.tsv", index=False, header=False)
print("union", Xu[keep].shape)
open(f"{RUN}/DONE", "w").write("ok\n")
