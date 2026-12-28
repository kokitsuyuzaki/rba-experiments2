"""04: convert GEO GSE127202 CROP-seq cellranger matrices (GSM3630200/201 filtered, GSM3630202/203 gAmp raw) to npz.
Cell id = DE_TERA_<rep>_<barcode without -1>, matching the naming in 03's Zenodo extract."""
import sys, glob, numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
X = "/data/rba2/raw/p04/geo_GSE127202/x/nl/umw_rene_maehr/ngs_analysis/single_cell/human/perturb_redo_fastqs_2018AUG29/count"
OUT = "/data/rba2/processed/p04"
for rep in (1, 2):
    for kind, sub in (("expr", f"TERA_DE_rep{rep}_count/outs/filtered_gene_bc_matrices"), ("gamp", f"TERA_DE_rep{rep}_gAmp/outs/raw_gene_bc_matrices")):
        d = glob.glob(f"{X}/{sub}/*/")[0]
        genes = pd.read_csv(d + "genes.tsv", sep="\t", header=None)[1].values
        bc = pd.read_csv(d + "barcodes.tsv", header=None)[0].str.replace("-1", "", regex=False).values
        if kind == "gamp":   # raw matrix: keep only guide rows to save space
            m = scipy.io.mmread(d + "matrix.mtx").tocsr()
            keep = np.array(["_gRNA" in g for g in genes]); m = m[keep]; genes = genes[keep]
            nz = np.asarray(m.sum(0)).ravel() > 0; m = m[:, nz]; bc = bc[nz]
        else:
            m = scipy.io.mmread(d + "matrix.mtx").tocsr()
        cells = np.array([f"DE_TERA_{rep}_{b}" for b in bc])
        sp.save_npz(f"{OUT}/{kind}_rep{rep}.npz", m.tocsc())
        pd.Series(genes).to_csv(f"{OUT}/{kind}_rep{rep}_genes.tsv", index=False, header=False)
        pd.Series(cells).to_csv(f"{OUT}/{kind}_rep{rep}_cells.tsv", index=False, header=False)
        print(kind, rep, m.shape, flush=True)
