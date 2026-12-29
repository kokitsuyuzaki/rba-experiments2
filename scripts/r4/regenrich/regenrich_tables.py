"""RegEnrich (Tao et al. 2022, Table 1 / Eq. 6): decomposition and own-DE tables.

Inputs (run dir /data/rba2/runs/r4_regenrich_v1):
- <GSE>_<contrast>_{FET,GSEA}.tsv: results_score() of the recomputation (regenrich_u95.R) -> exact 3-variant ranks on the
  original candidate set (regulators in the ranking table).
- ownDE_<exp>.tsv: limma output of regenrich_diffExpr for all 9 experiments (regenrich_ownde_all.R) -> own-DE-only rank among
  default regulators measured (approximate candidate set).
Writes results/tables/r4_regenrich_{selfmrna,repro,sources}.tsv and results/plot_data/r4_regenrich_variants.tsv.
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "scripts"))
from rba2.selfmrna import label_permutation_invariant, own_score_matrix  # noqa: E402

RUN = Path("/data/rba2/runs/r4_regenrich_v1")
TAB, PLOT = REPO / "results" / "tables", REPO / "results" / "plot_data"
PAPER = "Tao2022_RegEnrich"

# Table 1 (reported ranks). unit -> (exp file tag, truth, FET, GSEA, ARACNE+VIPER, VIPER public regulon (Supp Table 2), GEO)
T1 = [
    ("BTIC_STAT3", "GSE19114_BTIC_STAT3", "STAT3", 2, 1, 7, 54, "GSE19114", True),
    ("ST486_FOXM1", "GSE17172_ST486_FOXM1", "FOXM1", 2, 1, np.nan, 13, "GSE17172", True),
    ("SNB19_STAT3", "GSE19114_SNB19_third_STAT3", "STAT3", 14, 5, np.nan, 63, "GSE19114", True),
    ("Ramos_BCL6", "GSE2350_Ramos_BCL6", "BCL6", 32, 11, np.nan, 603, "GSE2350", True),
    ("SNB19_CEBPB", "GSE19114_SNB19_third_CEBPB", "CEBPB", 50, 24, np.nan, 1133, "GSE19114", True),
    ("BTIC_STAT3&CEBPB:STAT3", "GSE19114_BTIC_STAT3_CEBPB", "STAT3", 2, 1, 6, 18, "GSE19114", True),
    ("BTIC_STAT3&CEBPB:CEBPB", "GSE19114_BTIC_STAT3_CEBPB", "CEBPB", 285, 957, np.nan, 451, "GSE19114", False),
    ("SNB19_STAT3&CEBPB:STAT3", "GSE19114_SNB19_third_STAT3_CEBPB", "STAT3", 365, 38, np.nan, 33, "GSE19114", False),
    ("SNB19_STAT3&CEBPB:CEBPB", "GSE19114_SNB19_third_STAT3_CEBPB", "CEBPB", 6, 11, np.nan, 762, "GSE19114", True),
    ("IMR32_CHAF1A_day5", "GSE51978_IMR32_CHAF1A_day5", "CHAF1A", 10, 15, np.nan, 1319, "GSE51978", True),
    ("IMR32_CHAF1A_day10", "GSE51978_IMR32_CHAF1A_day10", "CHAF1A", 29, 46, np.nan, 760, "GSE51978", True),
    ("BTIC_CEBPB", "GSE19114_BTIC_CEBPB", "CEBPB", 913, 793, np.nan, 454, "GSE19114", False),
]
T1 = pd.DataFrame(T1, columns=["unit", "tag", "truth", "FET", "GSEA", "ARACNE_VIPER", "VIPER_public", "gse", "author_expected"])
RECOMP = {"ST486_FOXM1": "GSE17172_FOXM1", "Ramos_BCL6": "GSE2350_BCL6", "ST486_MYB_additional": "GSE17172_MYB_additional"}


def rank_desc(values, idx):
    """Descending rank (1 = best, ties averaged). NaN (no enrichment result) ranks last, as in RegEnrich's arrange(desc(score))."""
    v = np.asarray(values, float)
    v = np.where(np.isnan(v), -np.inf, v)
    return float(rankdata(-v, method="average")[idx])


def variants(tab: pd.DataFrame, truth: str):
    tab = tab.reset_index(drop=True)
    i = tab.index[tab.reg == truth]
    if len(i) == 0:
        return dict(k=len(tab), sum=np.nan, ownDE=np.nan, enrich=np.nan, ownDE_onesided=np.nan, orig_row=np.nan)
    i = int(i[0])
    p = 10 ** (-tab.negLogPDEA.values)
    p1 = np.where(tab.logFC.values < 0, p / 2, 1 - p / 2)
    return dict(k=len(tab), sum=rank_desc(tab.score, i), ownDE=rank_desc(tab.negLogPDEA, i), enrich=rank_desc(tab.negLogPEnrich, i),
                ownDE_onesided=rank_desc(-np.log10(p1), i), orig_row=i + 1,
                n_negLogPDEA_zero=int((tab.negLogPDEA == 0).sum()), n_enrich_nan=int(tab.negLogPEnrich.isna().sum()),
                n_enrich_at_floor=int((tab.negLogPEnrich >= tab.negLogPEnrich.max() - 1e-3).sum()))


def main():
    regs = pd.read_csv(RUN / "default_regulators.txt", header=None)[0].tolist()
    rows, var_rows = [], []
    # --- exact decomposition on recomputed experiments
    for unit, tag in RECOMP.items():
        truth = "MYB" if "MYB" in unit else unit.split("_")[1]
        for test in ["GSEA", "FET"]:
            f = RUN / f"{tag}_{test}.tsv"
            if not f.exists():
                continue
            tab = pd.read_csv(f, sep="\t")
            v = variants(tab, truth)
            var_rows.append(dict(unit=unit, test=test, truth=truth, **v))
            t1 = T1.set_index("unit")
            orig = float(t1.loc[unit, test]) if unit in t1.index else np.nan
            for comp, mcol in [("RegEnrich_sum(Eq6)", "sum"), ("enrichment_term_only", "enrich")]:
                rows.append(dict(candidate_id="regenrich", paper=PAPER, figure_panel="Table1 (recomputed)" if unit in t1.index else "GSE17172 MYB (excluded from Table1; additional)",
                                 panel_role="main" if unit in t1.index else "supp", task="TF identification (rank of silenced regulator)",
                                 metric=f"rank (1=best) among {v['k']} regulators in RegEnrich ranking", eval_unit=unit, n_units=1,
                                 method=f"COEN+{test}:{comp}", method_value=v[mcol], own_value=v["ownDE"],
                                 diff=v["ownDE"] - v[mcol], ci_lo=np.nan, ci_hi=np.nan, resample_unit="none (<5 GEO series)",
                                 n_resample_units=4, comparison_class="direct_partial_panel",
                                 run_type="patched_official_rerun" if unit in t1.index else "additional_condition",
                                 repro_status=(f"sum rank {v['sum']:.0f} vs Table1 {orig:.0f}" if np.isfinite(orig) else "not in original"),
                                 n_original=9, n_pair_common=v["k"], n_all_common=v["k"],
                                 notes="own = own-DE term only f(-log10 PD) (two-sided limma p, the original's rule); same candidates; "
                                       f"one-sided own-DE rank {v['ownDE_onesided']:.1f}; env patch: RegEnrich 1.0.1 for 0.99.14, local GEO files"))
    # --- approximate own-DE rank for all Table 1 units (default regulators measured)
    de_mats = {}
    for _, r in T1.iterrows():
        f = RUN / f"ownDE_{r.tag}.tsv"
        d = pd.read_csv(f, sep="\t")
        gcol = d.columns[0]
        d = d.drop_duplicates(gcol).set_index(gcol)
        de_mats[r.tag] = d
    own = {}
    for tag, d in de_mats.items():
        p = d["p"] if "p" in d.columns else d.iloc[:, 0]
        own[tag] = -np.log10(p.astype(float))
    own = pd.DataFrame(own)
    truth = dict(zip(T1.tag, T1.truth))
    assert label_permutation_invariant(lambda e, c: own_score_matrix(e, c), own, regs, {k: v for k, v in truth.items()})
    S = own_score_matrix(own, regs)
    for _, r in T1.iterrows():
        s = S[r.tag].dropna()
        k = len(s)
        own_rank = rank_desc(s.values, list(s.index).index(r.truth)) if r.truth in s.index else np.nan
        d = de_mats[r.tag]
        lfc = float(d.loc[r.truth].iloc[1]) if r.truth in d.index else np.nan
        for mcol, label in [("GSEA", "RegEnrich COEN+GSEA (Table1)"), ("FET", "RegEnrich COEN+FET (Table1)"),
                            ("ARACNE_VIPER", "ARACNE+VIPER (Table1)"), ("VIPER_public", "VIPER public regulon (SuppTable2)")]:
            m = float(r[mcol])
            rows.append(dict(candidate_id="regenrich", paper=PAPER, figure_panel="Table1" if mcol != "VIPER_public" else "SuppTable2",
                             panel_role="main" if mcol != "VIPER_public" else "supp", task="TF identification (rank of silenced regulator)",
                             metric="rank (1=best); method among regulators in its ranking (~1712 max), own among default regulators measured",
                             eval_unit=r.unit, n_units=1, method=label, method_value=m, own_value=own_rank,
                             diff=(own_rank - m) if np.isfinite(m) and np.isfinite(own_rank) else np.nan, ci_lo=np.nan, ci_hi=np.nan,
                             resample_unit="none (<5 GEO series)", n_resample_units=4, comparison_class="direct_partial_panel",
                             run_type="reported (method) + independent_reimpl (own-DE, approximate candidate set)",
                             repro_status="reported", n_original=9, n_pair_common=k, n_all_common=np.nan,
                             notes=f"own-DE two-sided limma p; k={k} default regulators measured (superset of original candidates -> conservative for own); "
                                   f"own logFC {lfc:.3f}; author-expected truth={r.author_expected}; '-'/'n/a' in Table1 kept as NaN"))
        var_rows.append(dict(unit=r.unit, test="approx_ownDE_all_default_regs", truth=r.truth, k=k, ownDE=own_rank, own_logFC=lfc))
    sm = pd.DataFrame(rows)
    sm.to_csv(TAB / "r4_regenrich_selfmrna.tsv", sep="\t", index=False)
    pd.DataFrame(var_rows).to_csv(PLOT / "r4_regenrich_variants.tsv", sep="\t", index=False)

    rep = []
    for v in var_rows:
        if v["unit"] in ("ST486_FOXM1", "Ramos_BCL6") and v["test"] in ("GSEA", "FET"):
            orig = float(T1.set_index("unit").loc[v["unit"], v["test"]])
            rep.append(dict(candidate_id="regenrich", item=f"Table1 RegEnrich COEN+{v['test']} rank", unit=v["unit"], original=orig,
                            reproduced=v["sum"], tolerance="exact", within_tolerance=v["sum"] == orig, run_type="patched_official_rerun",
                            notes="RegEnrich 1.0.1 (paper: 0.99.14); GSEA permutation seed 1234 as in the original"))
    pd.DataFrame(rep).to_csv(TAB / "r4_regenrich_repro.tsv", sep="\t", index=False)

    src = []
    def add(panel, srcs, acc, samples, control, tf, ptype, tp, contrast, cell, notes=""):
        src.append(dict(candidate_id="regenrich", figure_panel=panel, source_study=srcs, accession=acc, samples_or_cells=samples, control=control,
                        tf=tf, perturbation_type=ptype, timepoint=tp, contrast_id=contrast, cell_line=cell, notes=notes))
    add("Table1", "GSE19114 (PMID20032975)", "GSE19114", "BTIC 11 STAT3 / 11 CEBPB / 11 STAT3+CEBPB shRNA (44 samples incl. NT)", "11 BTIC NT",
        "STAT3;CEBPB", "shRNA", "72h", "GSE19114.BTIC.{STAT3,CEBPB,STAT3_CEBPB}", "BTIC", "C012 uses GSE19114 FOSL2 (SNB19, different contrast)")
    add("Table1", "GSE19114 (PMID20032975)", "GSE19114", "GSM473827-29 STAT3, GSM473830-32 CEBPB, GSM473833-35 double", "GSM473824-26 NT (same chip)",
        "STAT3;CEBPB", "shRNA", "72h", "GSE19114.SNB19.third.{STAT3,CEBPB,STAT3_CEBPB}", "SNB19", "overlaps C015 STAT3 (same STAT3 samples)")
    add("Table1", "GSE17172 (PMID20531406)", "GSE17172", "GSM429557-59 FOXM1 (MAS5); network on all 9 incl. MYB", "GSM429563-65 NT", "FOXM1", "shRNA", "24h",
        "FOXM1.GSE17172", "ST486", "C015, 07 B1, C012; MYB contrast excluded from Table1")
    add("Table1", "GSE2350 (PMID15778709 series)", "GSE2350", "GSM476225-28 siBCL6", "GSM476221-24 siCTR", "BCL6", "siRNA (lentiviral)", "NA",
        "BCL6.GSE2350.Ramos", "Ramos", "different cell line/experiment from GSE45838")
    add("Table1", "GSE51978 (PMID24335960)", "GSE51978", "GSM1256618-20 day5, GSM1256621-23 day10 (inducible shRNA)", "GSM1256615-17 uninduced",
        "CHAF1A", "inducible shRNA", "day5;day10", "CHAF1A.GSE51978.{d5,d10}", "IMR32", "CHAF1A is a chromatin assembly factor (non-TF regulator)")
    pd.DataFrame(src).to_csv(TAB / "r4_regenrich_sources.tsv", sep="\t", index=False)
    print(pd.DataFrame(var_rows).to_string())


if __name__ == "__main__":
    main()
