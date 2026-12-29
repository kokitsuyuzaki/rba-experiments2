"""C015 (Alvarez et al. 2016, VIPER): own-mRNA baseline on the RNAi benchmark of Fig. 1e / Table 2 / Supp. Fig. 3a.

Pre-specification: docs/r4_prespec/c015.md (written before any own-mRNA rank was computed).

Steps
1. Load GEO series matrices (processed values as deposited) and GPL annotation (single-symbol probes only).
2. Per experiment: Student's t-test (equal variance) silenced vs control on log2 values (probe level).
   DEG count at p < 0.01 is compared with Table 2 to choose the design / normalisation (rule fixed in the pre-spec).
3. Probe -> gene: probe with the highest mean expression over the experiment's samples (label-free); sensitivity: probe mean.
4. Own score matrix (genes x experiments, t values) built without labels; label-permutation invariance checked.
5. Rank of the silenced gene among candidates (direction -1 primary, 0 sensitivity) for three candidate sets;
   relative rank converted to the original number of regulators N_orig.
Run: PYTHONPATH=scripts nice -n 10 /data/conda/envs/rba2-dcp/bin/python -I scripts/r4/c015/c015_ownmrna.py
(-I ignores PYTHONPATH, so the script inserts the repo scripts/ dir itself.)
"""
from __future__ import annotations
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "scripts"))
from rba2.selfmrna import own_score_matrix, rank_of_true, label_permutation_invariant  # noqa: E402

RAW = Path("/data/rba2/raw/r4/c015")
RUN = Path("/data/rba2/runs/r4_c015_v1")
RUN.mkdir(parents=True, exist_ok=True)


def read_series_matrix(path):
    meta, rows, cols = {}, [], None
    with gzip.open(path, "rt") as fh:
        in_table = False
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                parts = line.rstrip("\n").split("\t")
                if cols is None:
                    cols = [p.strip('"') for p in parts[1:]]
                else:
                    rows.append([parts[0].strip('"')] + parts[1:])
            elif line.startswith("!Sample_"):
                k = line.split("\t")[0]
                meta.setdefault(k, []).append([x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]])
    df = pd.DataFrame([r[1:] for r in rows], index=[r[0] for r in rows], columns=cols)
    df = df.apply(pd.to_numeric, errors="coerce")
    return df, meta


def read_annot(gpl):
    with gzip.open(RAW / "gpl_annot" / f"{gpl}.annot.gz", "rt") as fh:
        lines = [l for l in fh if not l.startswith(("!", "#", "^"))]
    from io import StringIO
    a = pd.read_csv(StringIO("".join(lines)), sep="\t", dtype=str, usecols=["ID", "Gene symbol"])
    a = a.dropna()
    multi = a["Gene symbol"].str.contains("///")
    return a.loc[~multi].set_index("ID")["Gene symbol"], int(multi.sum())


# ---------------------------------------------------------------- experiments (GSMs from GEO; see pre-spec table)
EXPS = {
    # id: (gse file, gpl, silenced, control GSMs, perturbed GSMs, N_orig, network)
    "FOXM1_ST486_MAS5": ("GSE17172", "GPL8300", "FOXM1", ["GSM429563", "GSM429564", "GSM429565"], ["GSM429557", "GSM429558", "GSM429559"]),
    "FOXM1_ST486_gcrma": ("GSE17172", "GPL8300", "FOXM1", ["GSM429572", "GSM429573", "GSM429574"], ["GSM429566", "GSM429567", "GSM429568"]),
    "MYB_ST486_MAS5": ("GSE17172", "GPL8300", "MYB", ["GSM429563", "GSM429564", "GSM429565"], ["GSM429560", "GSM429561", "GSM429562"]),
    "MYB_ST486_gcrma": ("GSE17172", "GPL8300", "MYB", ["GSM429572", "GSM429573", "GSM429574"], ["GSM429569", "GSM429570", "GSM429571"]),
    "BCL6_Ly7": ("GSE45838", "GPL570", "BCL6", ["GSM1116380", "GSM1116381", "GSM1116382"], ["GSM1116383", "GSM1116384", "GSM1116385"]),
    "BCL6_Pfeiffer": ("GSE45838", "GPL570", "BCL6", ["GSM1116386", "GSM1116387", "GSM1116388"], ["GSM1116389", "GSM1116390", "GSM1116391"]),
    "STAT3_SNB19_a": ("GSE19114", "GPL6947", "STAT3", ["GSM473824", "GSM473825", "GSM473826"], ["GSM473827", "GSM473828", "GSM473829"]),
    "STAT3_SNB19_b": ("GSE19114", "GPL6947", "STAT3", None, ["GSM473827", "GSM473828", "GSM473829"]),  # all SNB19 NT
    "STAT3_SNB19_c": ("GSE19114", "GPL6947", "STAT3", ["GSM473824", "GSM473825", "GSM473826"],
                      ["GSM473827", "GSM473828", "GSM473829", "GSM473833", "GSM473834", "GSM473835"]),
}
TABLE2_DEG = {"FOXM1": 276, "MYB": 469, "BCL6_Ly7": 646, "BCL6_Pfeiffer": 1311, "STAT3": 501}
N_ORIG = {"FOXM1": 633, "MYB": 633, "MEF2B": 633, "BCL6_Ly7": 1223, "BCL6_Pfeiffer": 1223, "STAT3": 835}
# msVIPER / VIPER ranks transcribed from Supplementary Tables 2 and 3 (NIHMS789775-supplement-1.pdf, p. 8)
REPORTED = pd.DataFrame(
    [  # unit, 3T/IC/PC msVIPER, 3T msVIPER, 3T/IC/PC VIPER(single-sample), FET1T, FET2T, GSEA1T, GSEA2T
        ("MEF2B", 3, 5, 22, 34, 11, 143, 16),
        ("FOXM1", 2, 1, 1, 240, 17, 241.5, 1),
        ("MYB", 1, 1, 2, 7, 2, 117, 3),
        ("BCL6_Ly7", 1, 1, 15, 3, 1, 97, 16),
        ("BCL6_Pfeiffer", 3, 9, 22, 1, 11, 78, 18),
        ("STAT3", 1, 1, 2, 774, 247, 702, 31),
    ],
    columns=["unit", "msVIPER_3T_IC_PC", "msVIPER_3T", "VIPER_ss_3T_IC_PC", "FET_1T", "FET_2T", "GSEA_1T", "GSEA_2T"],
).set_index("unit")


def unit_of(exp_id):
    tf = EXPS[exp_id][2]
    return {"BCL6_Ly7": "BCL6_Ly7", "BCL6_Pfeiffer": "BCL6_Pfeiffer"}.get(exp_id, tf)


def main():
    log = {}
    mats, annots = {}, {}
    for gse in ["GSE17172", "GSE45838", "GSE19114"]:
        mats[gse], meta = read_series_matrix(RAW / "geo_matrix" / f"{gse}_series_matrix.txt.gz")
        if gse == "GSE19114":
            acc = meta["!Sample_geo_accession"][0]
            ch = meta["!Sample_characteristics_ch1"]
            snb_nt = [a for i, a in enumerate(acc) if "SNB19" in ch[0][i] and "non-target" in ch[1][i]]
            EXPS["STAT3_SNB19_b"] = EXPS["STAT3_SNB19_b"][:3] + (snb_nt,) + EXPS["STAT3_SNB19_b"][4:]
            log["GSE19114_SNB19_NT"] = snb_nt
    for gpl in ["GPL8300", "GPL570", "GPL6947"]:
        annots[gpl], nmulti = read_annot(gpl)
        log[f"{gpl}_multi_symbol_probes_dropped"] = nmulti

    deg_rows, gene_t, gene_t_mean = [], {}, {}
    for eid, (gse, gpl, tf, ctrl, pert) in EXPS.items():
        X = mats[gse][ctrl + pert]
        # GEO processed values; all three series are log2 already (data_processing fields)
        t, p = stats.ttest_ind(X[pert], X[ctrl], axis=1, equal_var=True)
        probe = pd.DataFrame({"t": t, "p": p, "mean": X.mean(axis=1)}, index=X.index).dropna()
        sym = annots[gpl].reindex(probe.index)
        probe = probe.assign(gene=sym).dropna(subset=["gene"])
        # gene level: highest-mean probe (label-free)
        top = probe.sort_values("mean", ascending=False).groupby("gene", sort=False).head(1).set_index("gene")
        gene_t[eid] = top["t"]
        # sensitivity: average expression over probes of the same gene, then t-test
        Xg = X.loc[probe.index].groupby(probe["gene"]).mean()
        tm, _ = stats.ttest_ind(Xg[pert], Xg[ctrl], axis=1, equal_var=True)
        gene_t_mean[eid] = pd.Series(tm, index=Xg.index).dropna()
        u = unit_of(eid)
        orig = TABLE2_DEG.get(u, TABLE2_DEG.get(tf))
        n_deg_probe = int((probe.p < 0.01).sum())
        n_deg_gene = int((top.p < 0.01).sum())
        deg_rows.append(dict(exp_id=eid, unit=u, gse=gse, n_ctrl=len(ctrl), n_pert=len(pert),
                             deg_table2=orig, deg_probe=n_deg_probe, deg_gene=n_deg_gene,
                             reldev_probe=abs(n_deg_probe - orig) / orig, reldev_gene=abs(n_deg_gene - orig) / orig,
                             own_gene_t=float(top["t"].get(tf, np.nan)), own_gene_p=float(top["p"].get(tf, np.nan))))
    deg = pd.DataFrame(deg_rows)
    deg.to_csv(RUN / "deg_reproduction.tsv", sep="\t", index=False)

    # design choice by DEG-count rule (pre-spec): min relative deviation (gene-level and probe-level both shown; use min of the two)
    deg["reldev"] = deg[["reldev_probe", "reldev_gene"]].min(axis=1)
    chosen = deg.loc[deg.groupby("unit").reldev.idxmin(), "exp_id"].tolist()
    log["chosen_designs"] = chosen
    print(deg.to_string())
    print("chosen:", chosen)

    # ---------------------------------------------------------------- own score matrix (no labels)
    expr_all = pd.DataFrame(gene_t)  # genes x experiments (t)
    expr_all.to_csv(RUN / "own_gene_t.tsv", sep="\t")
    lambert = [l.strip() for l in open(RAW / "lambert_tfs" / "TF_names_v_1.01.txt") if l.strip()]
    bcv = [l.strip() for l in open(RUN / "bcellviper_regulators.txt") if l.strip()]
    truth = {e: EXPS[e][2] for e in EXPS}

    def build(expr, cands):
        return own_score_matrix(expr, cands)

    inv = label_permutation_invariant(build, expr_all, lambert, truth)
    log["label_permutation_invariant"] = bool(inv)

    rows = []
    for variant, src in [("probe_maxmean", gene_t), ("probe_average", gene_t_mean)]:
        for eid in EXPS:
            s = src[eid]
            tf = truth[eid]
            u = unit_of(eid)
            for cset_name, cset in [("lambert_TF", lambert), ("bcellViper621", bcv), ("all_measured", list(s.index))]:
                if cset_name == "bcellViper621" and EXPS[eid][0] == "GSE19114":
                    continue
                sc = own_score_matrix(s.to_frame(eid), cset)[eid]
                n_cand, n_meas = len(cset), int(sc.notna().sum())
                for direction in (-1, 0):
                    r = rank_of_true(sc, tf, direction)
                    rows.append(dict(exp_id=eid, unit=u, chosen=eid in chosen, probe_collapse=variant, candidate_set=cset_name,
                                     direction=direction, n_candidates=n_cand, n_measured=n_meas, n_unmeasured=n_cand - n_meas,
                                     true_in_set=tf in cset, own_t=float(s.get(tf, np.nan)), **r))
    ranks = pd.DataFrame(rows)
    ranks["N_orig"] = ranks.unit.map(N_ORIG)
    ranks["rank_eq_Norig"] = 1 + ranks.rel_rank * (ranks.N_orig - 1)
    ranks.to_csv(RUN / "own_ranks_all.tsv", sep="\t", index=False)
    (RUN / "log.json").write_text(json.dumps(log, indent=1))
    return deg, ranks, chosen, log


if __name__ == "__main__":
    main()
