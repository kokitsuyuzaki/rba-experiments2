"""Overlap map for C020 (BITFAM) and GEDI: both use the Holland/03 Zenodo 3564179 extraction of GSE127202 (Genga 2019).
Writes results/tables/r4_c020_sources.tsv and r4_gedi_sources.tsv (one row per panel x TF contrast) with cell overlaps vs 01 (PerturBase
PRJNA524331 filtered.h5ad from r01_full_patched_v1) and 04 (GEO reconstruction r04_cellset_v1). python rba2-dcp (-I)."""
import anndata as ad, pandas as pd
T = "/home/ubuntu/rba-experiments2/results/tables"
m03 = pd.read_csv("/data/rba2/runs/r4_gedi_v1/cells.tsv", sep="\t", dtype={"batch": str})
m03["guide_std"] = m03.guide.str.replace("-gRNA", "_gRNA")
c04 = pd.read_csv("/data/rba2/runs/r04_cellset_v1/cells.tsv", sep="\t").set_index("cell")
a01 = ad.read_h5ad("/data/rba2/runs/r01_full_patched_v1/per/PRJNA524331/home/TFact/dataset/Inhibition/PRJNA524331/filtered.h5ad", backed="r")
o01 = a01.obs[["gene", "batch"]].copy()
o01.index = ["DE_TERA_" + b.replace("rep", "") + "_" + bc.split("-")[0] for bc, b in zip(o01.index, o01.batch)]
m03["in01"] = m03.cell.isin(o01.index)
m03["tf01"] = m03.cell.map(o01.gene)
m03["in04"] = m03.cell.isin(c04.index)
m03["guide04"] = m03.cell.map(c04.guide)
m03["in04_primary"] = m03.cell.map(c04.primary).fillna(False).astype(bool)
print("03 cells", len(m03), "in 01", m03.in01.sum(), "in 04 (any)", m03.in04.sum(), "in 04 primary", m03.in04_primary.sum())
print("guide agreement 03 vs 04 (cells in both with a 04 guide):", (m03.guide_std == m03.guide04)[m03.guide04.notna()].mean())
ok01 = m03[m03.in01]
print("TF agreement 03 vs 01:", ((ok01.tf == ok01.tf01) | ((ok01.tf == "Scramble") & (ok01.tf01 == "CTRL"))).mean())


def rows(cid, panel, sub, contrast_suffix, control_desc, extra_note=""):
    out = []
    for t, g in sub[sub.tf != "Scramble"].groupby("tf"):
        out.append(dict(candidate_id=cid, figure_panel=panel, source_study="Genga 2019 (PMID 30995470)", accession="GSE127202 (Zenodo 3564179 extraction, Holland 2020)",
                        samples_or_cells=f"{len(g)} perturbed cells / {len(sub)} cells", control=control_desc, tf=t, perturbation_type="CRISPRi (dCas9-KRAB)",
                        timepoint="definitive endoderm differentiation (hESC, as in source)", contrast_id=f"{t}{contrast_suffix}", cell_line="H1 hESC (as reported by source; not re-checked)",
                        notes=f"guides={g.guide.nunique()}; perturbed cells also in 01 PRJNA524331 filtered={int(g.in01.sum())}, in 04 GEO single-guide set={int(g.in04.sum())} "
                              f"(04 primary={int(g.in04_primary.sum())}); same matrix as 03 crispri and GEDI/BITFAM{extra_note}"))
    return out


c020 = rows("c020", "Fig6B/S18 (own-mRNA side; BITFAM not rerun)", m03, "__all_other_cells", "all cells without a guide for the TF (paper: 'cells in which X was not perturbed'); Scramble=434",
            "; BITFAM's own cell set (5,174) not recovered")
pd.DataFrame(c020).to_csv(f"{T}/r4_c020_sources.tsv", sep="\t", index=False)
g = []
for panel, eb in [("SuppFig11a (train batch1, eval batch2)", "2"), ("SuppFig11b (train batch2, eval batch1)", "1")]:
    sub = m03[m03.batch == eb]
    g += rows("gedi", panel, sub, f"__evalbatch{eb}__all_other_cells", f"all other evaluation-batch cells (batch {eb}); Scramble={int((sub.tf=='Scramble').sum())}")
pd.DataFrame(g).to_csv(f"{T}/r4_gedi_sources.tsv", sep="\t", index=False)
summ = m03.groupby("batch").agg(cells=("cell", "size"), in01=("in01", "sum"), in04=("in04", "sum"))
print(summ)
