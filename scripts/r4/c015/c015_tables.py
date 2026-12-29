"""C015: build result tables from the run directory (after c015_ownmrna.py and c015_msviper_bcellviper.R).

Writes results/tables/r4_c015_{selfmrna,repro,sources}.tsv and results/plot_data/r4_c015_sensitivity.tsv.
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "scripts" / "r4" / "c015"))
from c015_ownmrna import REPORTED, N_ORIG, EXPS  # noqa: E402

RUN = Path("/data/rba2/runs/r4_c015_v1")
TAB = REPO / "results" / "tables"
PLOT = REPO / "results" / "plot_data"
PAPER = "Alvarez2016_VIPER"
SRC = {"FOXM1": "GSE17172", "MYB": "GSE17172", "BCL6_Ly7": "GSE45838", "BCL6_Pfeiffer": "GSE45838", "STAT3": "GSE19114",
       "MEF2B": "Wang2009_PMID19741643_unpublished"}

ranks = pd.read_csv(RUN / "own_ranks_all.tsv", sep="\t")
prim = ranks[(ranks.chosen) & (ranks.probe_collapse == "probe_maxmean") & (ranks.candidate_set == "lambert_TF") & (ranks.direction == -1)]
prim = prim.set_index("unit")

rows = []
method_cols = [("msVIPER_3T_IC_PC", "main", "Fig1e/SuppFig3a/SuppTable2 (main-text ranks)"),
               ("msVIPER_3T", "supp", "SuppTable2 (Supplementary Note ranks)"),
               ("VIPER_ss_3T_IC_PC", "supp", "SuppTable3/SuppFig3b (single-sample VIPER; own-mRNA uses multi-sample t: input differs)"),
               ("FET_2T", "supp", "SuppTable2 (MRA 2-tail FET)"),
               ("GSEA_2T", "supp", "SuppTable2 (MARINa 2-tail GSEA)")]
for col, role, panel in method_cols:
    for u in REPORTED.index:
        m = float(REPORTED.loc[u, col])
        if u in prim.index:
            o = float(prim.loc[u, "rank_eq_Norig"])
            note = (f"own rank {prim.loc[u,'rank']:.0f}/{prim.loc[u,'k']:.0f} Lambert TFs measured -> rank-equivalent at N_orig; "
                    f"design {prim.loc[u,'exp_id']}")
            if u == "STAT3":
                note += "; Table2 DEG not reproduced (~2x), design chosen by DEG rule among 3"
        else:
            o, note = np.nan, "own-mRNA not recoverable: MEF2B P3HR1 expression data not public (no GEO/ArrayExpress record found)"
        rows.append(dict(candidate_id="C015", paper=PAPER, figure_panel=panel, panel_role=role,
                         task="TF identification (rank of silenced regulator among network regulators)",
                         metric=f"rank (1=best) at N_orig={N_ORIG[u]} regulators", eval_unit=u, n_units=1, method=col,
                         method_value=m, own_value=o, diff=(o - m) if np.isfinite(o) else np.nan, ci_lo=np.nan, ci_hi=np.nan,
                         resample_unit="none (<5 source studies)", n_resample_units=3,
                         comparison_class="direct_partial_panel", run_type="reported (method) + independent_reimpl (own-mRNA)",
                         repro_status="method values reported only (networks not distributed)",
                         n_original=6, n_pair_common=5, n_all_common=5, notes=note))

# approximate reproduction: msVIPER with public bcellViper regulon (621) vs own-mRNA on the pair-common candidate set
nes = pd.read_csv(RUN / "msviper_bcellviper_repro_nes.tsv", sep="\t", index_col=0)
own_bcv = ranks[(ranks.exp_id.isin(["FOXM1_ST486_MAS5", "MYB_ST486_MAS5"])) & (ranks.probe_collapse == "probe_maxmean")
                & (ranks.candidate_set == "bcellViper621") & (ranks.direction == -1)].set_index("unit")
# re-derive own t for the bcellViper regulators measured (pair-common set)
gt = pd.read_csv(RUN / "own_gene_t.tsv", sep="\t", index_col=0)
for tf, eid in [("FOXM1", "FOXM1_ST486_MAS5"), ("MYB", "MYB_ST486_MAS5")]:
    for var in ["3T_IC", "3T_IC_PC"]:
        v = nes[f"{tf}|{var}"].dropna()
        own = gt[eid].reindex(v.index).dropna()
        common = own.index
        r_m = rankdata(v.loc[common].values, method="average")[list(common).index(tf)]
        r_o = rankdata(own.values, method="average")[list(common).index(tf)]
        rows.append(dict(candidate_id="C015", paper=PAPER, figure_panel="approx. reproduction of SuppTable2 msVIPER with bcellViper regulon",
                         panel_role="supp", task="TF identification (rank of silenced regulator)",
                         metric=f"rank (1=best) among {len(common)} pair-common regulators", eval_unit=tf, n_units=1,
                         method=f"msVIPER_{var}_bcellViper621", method_value=float(r_m), own_value=float(r_o), diff=float(r_o - r_m),
                         ci_lo=np.nan, ci_hi=np.nan, resample_unit="none", n_resample_units=1, comparison_class="direct_partial_panel",
                         run_type="independent_reimpl", repro_status="approximate (different network: bcellViper 621 vs original 633)",
                         n_original=621, n_pair_common=len(common), n_all_common=len(common),
                         notes="same candidate set for both; NES ascending (most inactivated first); analytic null"))
sm = pd.DataFrame(rows)
sm.to_csv(TAB / "r4_c015_selfmrna.tsv", sep="\t", index=False)

# reproduction table
deg = pd.read_csv(RUN / "deg_reproduction.tsv", sep="\t")
rep = pd.read_csv(RUN / "msviper_bcellviper_repro.tsv", sep="\t")
rr = []
for _, d in deg.iterrows():
    for lvl in ["probe", "gene"]:
        val = d[f"deg_{lvl}"]
        rr.append(dict(candidate_id="C015", item=f"Table2 DEG p<0.01 ({lvl}-level)", unit=d.exp_id, original=d.deg_table2, reproduced=val,
                       tolerance="+-15%", within_tolerance=abs(val - d.deg_table2) / d.deg_table2 <= 0.15, run_type="independent_reimpl",
                       notes="Student t equal variance on GEO-processed log2 values"))
orig_rank = {("FOXM1", "3T_IC_PC"): 2, ("MYB", "3T_IC_PC"): 1, ("FOXM1", "3T_IC"): 2, ("MYB", "3T_IC"): 1}
orig_rank_note = {"3T_IC": "SuppTable2 3T/IC column", "3T_IC_PC": "SuppTable2 3T/IC/PC column"}
for _, r in rep.iterrows():
    rr.append(dict(candidate_id="C015", item=f"msVIPER {r.variant} rank of silenced TF", unit=r.tf, original=orig_rank[(r.tf, r.variant)],
                   reproduced=r["rank"], tolerance="exact rank not expected (different network)", within_tolerance=np.nan,
                   run_type="independent_reimpl", notes=f"bcellViper 621 regulators vs original 633; {orig_rank_note[r.variant]}"))
pd.DataFrame(rr).to_csv(TAB / "r4_c015_repro.tsv", sep="\t", index=False)

# sources / overlap map
S = []
def add(panel, src, acc, samples, control, tf, ptype, tp, contrast, cell, notes=""):
    S.append(dict(candidate_id="C015", figure_panel=panel, source_study=src, accession=acc, samples_or_cells=samples, control=control,
                  tf=tf, perturbation_type=ptype, timepoint=tp, contrast_id=contrast, cell_line=cell, notes=notes))
P = "Fig1e/Table2/SuppFig3a"
add(P, "PMID19741643 (Wang 2009)", "none found", "5 MEF2B shRNA (HG-U95Av2)", "5 NT shRNA", "MEF2B", "shRNA", "NA", "MEF2B.P3HR1", "P3HR1",
    "not in GEO/ArrayExpress (searched); own-mRNA not recoverable")
add(P, "GSE17172 (PMID20531406)", "GSE17172", "GSM429557-59 (MAS5); gcrma GSM429566-68", "GSM429563-65 NT (shared with MYB)", "FOXM1", "shRNA", "24h",
    "FOXM1.GSE17172", "ST486", "also 07 B1 FOXM1.GSE17172, C012, RegEnrich Table1")
add(P, "GSE17172 (PMID20531406)", "GSE17172", "GSM429560-62 (MAS5)", "GSM429563-65 NT (shared with FOXM1)", "MYB", "shRNA", "24h",
    "MYB.GSE17172", "ST486", "also 07 B1 MYB.GSE17172, C012; excluded from RegEnrich Table1")
add(P, "GSE45838 (PMID27322546)", "GSE45838", "GSM1116383-85", "GSM1116380-82", "BCL6", "siRNA", "48h", "BCL6.GSE45838.Ly7", "OCI-Ly7",
    "also 02 DataSet_03_025, 04 KnockTF2, 06 CREEDS gene:1815, 07 B1 BCL6.GSE45838-2 (design file: OCI-Ly7, GSM1116383-85 vs 80-82), 08 gene:1815, C012")
add(P, "GSE45838 (PMID27322546)", "GSE45838", "GSM1116389-91", "GSM1116386-88", "BCL6", "siRNA", "48h", "BCL6.GSE45838.Pfeiffer", "Pfeiffer",
    "also 02 DataSet_03_026, 04 KnockTF2, 06 CREEDS gene:1816, 07 B1 BCL6.GSE45838-1 (design file: Pfeiffer, GSM1116389-91 vs 86-88), 08 gene:1816, C012")
add(P, "GSE19114 (PMID20032975)", "GSE19114", "GSM473827-29 (STAT3 shRNA)", "all 10 SNB19 NT (primary, DEG rule); same-chip GSM473824-26 (sens.)",
    "STAT3", "shRNA (Table2 says siRNA, 6 replicates)", "72h", "STAT3.GSE19114.SNB19", "SNB19",
    "RegEnrich Table1 uses the same 12-sample SNB19 batch (GSM473824-35); C012 uses GSE19114 FOSL2 (different contrast)")
pd.DataFrame(S).to_csv(TAB / "r4_c015_sources.tsv", sep="\t", index=False)

# sensitivity / plot data
sens = ranks.copy()
sens = sens.merge(REPORTED["msVIPER_3T_IC_PC"].rename("viper_rank"), left_on="unit", right_index=True, how="left")
sens["diff_rank_eq"] = sens.rank_eq_Norig - sens.viper_rank
sens.to_csv(PLOT / "r4_c015_sensitivity.tsv", sep="\t", index=False)
print(sm[["eval_unit", "method", "method_value", "own_value", "diff"]].to_string())
