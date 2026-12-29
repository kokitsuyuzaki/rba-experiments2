"""nonhuman_celest additional condition, step 1: per-experiment raw count matrices from GEO-supplied files.

Mapping of CelEsT Table S2 control/treatment SRR runs -> count-table columns, decided from GSM titles (ENA runinfo)
and file headers only (no expression values inspected). Every S2 experiment gets a status row (used / excluded + reason).
Output: /data/rba2/runs/r4_nonhuman_v1/celest/counts/<Experiment>.tsv (gseq x samples, columns prefixed C_/T_)
        /data/rba2/runs/r4_nonhuman_v1/celest/experiment_status.tsv
Run: nice -n 10 /data/conda/envs/rba2-dcp/bin/python -I scripts/r4/nonhuman/celest_build_counts.py
"""
from __future__ import annotations
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path("/data/rba2/raw/r4/nonhuman")
GC = RAW / "celest_geo_counts"
OUT = Path("/data/rba2/runs/r4_nonhuman_v1/celest")
(OUT / "counts").mkdir(parents=True, exist_ok=True)

S2 = pd.read_excel(RAW / "celest_ms_github/S2.xlsx", sheet_name="Table S2 - benchmark studies")
RI = (pd.read_csv(GC / "runinfo.tsv", sep="\t", header=None, names=["srr", "gsm", "title", "exp", "reads", "bytes"])
      .drop_duplicates("srr").set_index("srr"))
BM = pd.read_csv(RAW / "celest_app_bm/CelEsT_BM.tsv", sep="\t")
WB2SEQ = dict(zip(BM.wbps_gene_id, BM.wormbase_gseq))
LOC2SEQ = {str(k): v for k, v in zip(BM.wormbase_locus, BM.wormbase_gseq) if isinstance(k, str)}
SEQS = set(BM.wormbase_gseq)


def to_gseq(ids):
    out = []
    for i in ids:
        i = str(i).strip().strip('"')
        m = re.match(r"(WBGene\d+)", i)
        if m:
            out.append(WB2SEQ.get(m.group(1)))
        elif i in SEQS:
            out.append(i)
        else:
            out.append(LOC2SEQ.get(i))
    return out


def read_table(path, sep="\t", comment=None, index_col=0):
    return pd.read_csv(path, sep=sep, comment=comment, index_col=index_col, low_memory=False)


def per_sample(gse, pattern="*"):
    """GSM-prefixed single-sample count files (gene \t count, optional featureCounts header)."""
    cols = {}
    for f in sorted((GC / gse).glob(pattern)):
        gsm = f.name.split("_")[0]
        with gzip.open(f, "rt") as fh:
            lines = [l.rstrip("\n").split("\t") for l in fh if not l.startswith("#")]
        if lines[0][0] == "Geneid":  # featureCounts per-sample
            lines = [[l[0], l[-1]] for l in lines[1:]]
        s = pd.Series({l[0]: l[1] for l in lines if len(l) >= 2 and not l[0].startswith("__")})
        cols[gsm] = pd.to_numeric(s, errors="coerce")
    return pd.DataFrame(cols)


def gsm_of(srrs):
    return [RI.gsm[s.strip()] for s in str(srrs).split(",")]


# ---------- configuration: experiment -> (loader, control columns, treatment columns, mapping note) ----------
def L(gse, fname, **kw):
    return lambda: read_table(GC / gse / fname, **kw)


def CONV(name):
    return lambda: read_table(GC / "converted" / name)


CFG = {
    "Experiment02": (L("GSE69262", "GSE69262_Read_Counts_L4RNAi.txt.gz"), ["Control_A", "Control_B", "Control_C"],
                     ["RNAi_A", "RNAi_B", "RNAi_C"], "titles Control_L4_X / elt-2 RNAi_L4_X -> Control_X / RNAi_X"),
    "Experiment03": (L("GSE69263", "GSE69263_Read_Counts_overex.txt.gz"), [f"controlL4_{x}" for x in "ABCDE"],
                     [f"elt-2o/eL4_{x}" for x in "ABCDE"], "titles Transgenic_Control_L4_X / elt-2_OE_L4_X"),
    "Experiment04": (L("GSE69263", "GSE69263_Read_Counts_overex.txt.gz"), [f"controlD13_{x}" for x in "ABCDE"],
                     [f"elt-2o/eD13_{x}" for x in "ABCDE"], "titles ..._Day13_X"),
    "Experiment06": (L("GSE112978", "GSE112978_gene_read_counts.txt.gz", comment="#"),
                     [f"N2_d1Ad_rep{i}" for i in (1, 2, 3)], [f"ok1485_d1Ad_rep{i}" for i in (1, 2, 3)],
                     "ceh-60 titles -> ok1485 columns (ceh-60 allele; inferred from file name)"),
    "Experiment09": (L("GSE112978", "GSE112978_gene_read_counts.txt.gz", comment="#"),
                     [f"N2_d4Ad_rep{i}" for i in (1, 2, 3)], [f"ok1485_d4Ad_rep{i}" for i in (1, 2, 3)],
                     "as Experiment06, day 4"),
    "Experiment11": (CONV("GSE110835_sample_counts.tsv"), [f"RL_FSU_RNA150427-{i}_all_RNAseq" for i in (31, 32, 33)],
                     [f"RL_FSU_RNA150427-{i}_all_RNAseq" for i in (34, 35, 36)], "titles = column names"),
    "Experiment12": (CONV("GSE110835_sample_counts.tsv"), [f"RL_FSU_RNA150427-{i}_all_RNAseq" for i in (40, 41, 42)],
                     [f"RL_FSU_RNA150427-{i}_all_RNAseq" for i in (43, 44, 45)], "titles = column names"),
    "Experiment13": (CONV("GSE110838_sample_counts.tsv"),
                     ["ZK_FSU_RNA150424-1_all_RNAseq", "ZK_FSU_RNA150424-6_all_RNAseq", "ZK_FSU_RNA150424-11_all_RNAseq",
                      "RM_FSU_RNA150424-16_all_RNAseq", "RM_FSU_RNA150424-26_all_RNAseq", "RM_FSU_RNA150424-21_all_RNAseq"],
                     ["RM_FSU_RNA150424-20_all_RNAseq", "RM_FSU_RNA150424-25_all_RNAseq", "RM_FSU_RNA150424-30_all_RNAseq"],
                     "titles = column names"),
    "Experiment15": (L("GSE156037", "GSE156037_raw_counts.csv.gz", sep=","), ["S01", "S02", "S03", "S04"],
                     ["S05", "S06", "S07", "S08"], "GSM4720924-31 = S1-S8 (filelist); wt S1-4, atf6 S5-8"),
    "Experiment19": (L("GSE113136", "GSE113136_counts.txt.gz", comment="#"),
                     [f"N2_vec_{i}Aligned.sortedByCoord.out.bam" for i in (1, 2, 3)],
                     [f"gk3164_vec_{i}Aligned.sortedByCoord.out.bam" for i in (1, 2, 3)],
                     "wildtype/zip-3(gk3164) fed control RNAi -> N2_vec / gk3164_vec"),
    "Experiment27": (L("GSE228784", "GSE228784_gene_count.txt.gz"), [f"Wt_{i}" for i in (1, 2, 3, 4)],
                     [f"hlh_{i}" for i in (1, 2, 3, 4)], "NGM (not glucose) wt / hlh-30 -> Wt_i / hlh_i"),
    "Experiment30": (L("GSE107799", "GSE107799_Rawcounts.txt.gz"), ["N21", "N23"], ["nhr1", "nhr3"],
                     "titles = column names"),
    "Experiment33": (L("GSE111338", "GSE111338_mapped_read_counts.txt.gz"),
                     [f"Sample_{i}" for i in (28357, 28364, 28343, 28350, 28371)],
                     [f"Sample_{i}" for i in (28345, 28352, 28359, 28366, 28373)], "title numbers = Sample_ numbers"),
    "Experiment34": (L("GSE111338", "GSE111338_mapped_read_counts.txt.gz"),
                     [f"Sample_{i}" for i in (28340, 28347, 28354, 28361, 28368)],
                     [f"Sample_{i}" for i in (28342, 28349, 28356, 28363, 28370)], "title numbers = Sample_ numbers"),
    "Experiment36": (L("GSE114951", "GSE114951_featureCounts.txt.gz"), [f"Sample_N2_{i}" for i in (1, 2, 3)],
                     [f"Sample_null_{i}" for i in (1, 2, 3)], "N2 repeat i / ATFS-1 (null) repeat i -> Sample_N2_i / Sample_null_i (inferred)"),
    "Experiment37": (L("GSE114951", "GSE114951_featureCounts.txt.gz"), [f"N2_{i}" for i in (1, 2, 3)],
                     [f"et18_{i}" for i in (1, 2, 3)], "batch2 N2-i / atfs-1(et18)-i -> N2_i / et18_i (inferred)"),
    "Experiment41": (lambda: per_sample("GSE118433"), None, None, "per-sample files by GSM"),
    "Experiment43": (lambda: per_sample("GSE122892"), None, None, "per-sample files by GSM"),
    "Experiment51": (L("GSE143904", "GSE143904_gene.count.matrix.txt.gz"), ["NE1", "NE2", "NE4"],
                     ["LE2", "LE3", "LE4"], "N2 EV / lin-40 EV -> NE* / LE* (inferred; replicate numbers not matched)"),
    "Experiment52": (CONV("GSE144118_counts.tsv"), ["L4440_Sample1", "L4440_Sample2"],
                     ["lin-32_RNAi_Sample1", "lin-32_RNAi_Sample2", "lin-32_RNAi_Sample3"], "titles = column names"),
    "Experiment53": (lambda: per_sample("GSE149742"), None, None, "per-sample files by GSM"),
    "Experiment54": (lambda: per_sample("GSE149862"), None, None, "per-sample files by GSM"),
    "Experiment59": (L("GSE158628", "GSE158628_Raw_gene_counts_matrix.txt.gz"),
                     [f"F{i} (GE) - Total counts" for i in range(1, 6)], [f"AF{i} (GE) - Total counts" for i in range(1, 6)],
                     "fndc-1 KO / double KO -> F* / AF* (inferred from names)"),
    "Experiment61": (lambda: pd.read_excel(GC / "GSE159077/GSE159077_201006_Celegans_N2_grh-1_48h_CountQC_raw_count.xlsx",
                                           index_col=0), None, None,
                     "N2 / grh-1 columns by name"),
    "Experiment63": (L("GSE166788", "GSE166788_Raw_gene_counts.csv.gz", sep=","), ["WT_05_1", "WT_05_2", "WT_05_3"],
                     ["hif1_05_1", "hif1_05_2", "hif1_05_3"], "titles = column names"),
    "Experiment64": (L("GSE166788", "GSE166788_Raw_gene_counts.csv.gz", sep=","), ["WT_05_1", "WT_05_2", "WT_05_3"],
                     ["nhr49_05_1", "nhr49_05_2", "nhr49_05_3"], "titles = column names"),
    "Experiment69": (L("GSE174408", "GSE174408_Raw_gene_counts_matrix.txt.gz", comment="#"),
                     [f"trimmed.WT_Rep{i}.bam" for i in (1, 2, 3)], [f"trimmed.Crh1KO_Rep{i}.bam" for i in (1, 2, 3)],
                     "titles WT_Rep i / Crh1KO_Rep i"),
    "Experiment70": (L("GSE179166", "GSE179166_GeneExpressionMatrix-RSEM-ExpectedCounts.txt.gz"),
                     ["control_rep1", "control_rep2", "control_rep3"],
                     ["daf-16(0)_rep1", "daf-16(0)_rep2", "daf-16(0)_rep3"], "RSEM expected counts rounded"),
    "Experiment74": (lambda: per_sample("GSE199192"), None, None, "per-sample files by GSM"),
    "Experiment75": (lambda: per_sample("GSE200383"), None, None, "per-sample files by GSM"),
    "Experiment81": (L("GSE220662", "GSE220662_genes.readcount.annot.xls.gz"), [f"A{i}_WT" for i in range(1, 7)],
                     [f"R{i}_nhr_1" for i in (4, 3, 2, 6, 5)],
                     "wildtype rep i -> Ai_WT; Nhr-1 mutant rep i -> Ri_nhr_1 (inferred; file is tab text)"),
    "Experiment84": (L("GSE55988", "GSE55988_htseq-count-table.txt.gz"), ["N2-1", "N2-2", "N2-3"],
                     ["Nhr62-1", "Nhr62-2", "Nhr62-3"], "titles N2 rep i / nhr-62 rep i"),
    "Experiment86": (L("GSE75160", "GSE75160_ce_mRNA_ets4RNAi_rawCounts.txt.gz", index_col=None), ["rrr13_mock_1", "rrr13_mock_2"],
                     ["rrr13_ets4RNAi_1", "rrr13_ets4RNAi_2"], "titles = column names (first data column = width)"),
}
EXCLUDE = {
    "Experiment07": "pqm-1 file lacks N2 controls (controls are in the other file, different featureCounts run)",
    "Experiment08": "pqm-1 file lacks N2 controls (controls are in the other file, different featureCounts run)",
    "Experiment17": "column names D17-178xxx not mappable to GSM titles",
    "Experiment21": "per-sample files use RefSeq NM_ transcript IDs (no offline mapping)",
    "Experiment31": "columns S1..S12 not mappable to GSM titles",
    "Experiment32": "columns S1..S12 not mappable to GSM titles",
    "Experiment35": "columns D5391.. not mappable to GSM titles",
    "Experiment73": "two KO genotypes (385, n3315) in file; crh-1_KO title ambiguous",
    "Experiment88": "count file holds log-scale values, not raw counts",
}


def main():
    status = []
    for _, r in S2.iterrows():
        e, gse = r.ExperimentNo, r.Accession
        base = dict(experiment=e, gse=gse, tf=r.TF_name, tf_gseq=r.TF_gseq, mode=r["mode"], method=r.method,
                    n_control_S2=len(str(r.control_samples).split(",")),
                    n_treat_S2=len(str(r.treatment_samples).split(",")))
        if e in EXCLUDE:
            status.append(dict(base, status="excluded", reason=EXCLUDE[e])); continue
        if e not in CFG:
            log = pd.read_csv(GC / "fetch_log.tsv", sep="\t", header=None)
            why = log[log[0] == gse][2].tolist()
            status.append(dict(base, status="excluded", reason="no GEO raw-count table: " + "; ".join(map(str, why))))
            continue
        loader, ccols, tcols, note = CFG[e]
        df = loader()
        if ccols is None and e == "Experiment61":
            ccols = [c for c in df.columns if "_N2_" in c]; tcols = [c for c in df.columns if "grh-1" in c]
        if ccols is None:  # per-sample by GSM
            ccols, tcols = gsm_of(r.control_samples), gsm_of(r.treatment_samples)
        miss = [c for c in ccols + tcols if c not in df.columns]
        if miss:
            status.append(dict(base, status="excluded", reason=f"columns not found: {miss}")); continue
        m = df[ccols + tcols].apply(pd.to_numeric, errors="coerce")
        m.columns = [f"C_{i}" for i in range(len(ccols))] + [f"T_{i}" for i in range(len(tcols))]
        m.index = to_gseq(df.index)
        n_raw = len(m)
        m = m[m.index.notna()].dropna(how="any")
        m = m.groupby(level=0).sum()
        nonint = float((np.abs(m.values - np.round(m.values)) > 1e-6).mean())
        m = np.round(m).astype(int)
        m.to_csv(OUT / "counts" / f"{e}.tsv", sep="\t")
        status.append(dict(base, status="used", reason=note, n_control=len(ccols), n_treat=len(tcols),
                           n_rows_file=n_raw, n_gseq=len(m), frac_nonint=round(nonint, 4),
                           tf_gene_in_table=r.TF_gseq in m.index))
    st = pd.DataFrame(status)
    st.to_csv(OUT / "experiment_status.tsv", sep="\t", index=False)
    print(st.status.value_counts()); print(st[st.status == "used"][["experiment", "gse", "tf", "method", "n_control",
                                                                     "n_treat", "n_gseq", "frac_nonint", "tf_gene_in_table"]].to_string())
    print(st[st.status == "excluded"][["experiment", "gse", "reason"]].to_string())


if __name__ == "__main__":
    main()
