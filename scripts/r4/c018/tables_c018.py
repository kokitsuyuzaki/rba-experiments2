"""Build results tables for C018 from /data/rba2/runs/r4_c018_v1 (run selfmrna_c018.py first)."""
from __future__ import annotations
import json, sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from selfmrna_c018 import S6A, S6B, TEXT, TFS9, RUN

TAB = REPO / "results/tables"
PLOT = REPO / "results/plot_data"
CID, PAPER = "C018", "Zandigohar 2025 Bioinformatics (scRegulate)"
COLS = ["candidate_id", "paper", "figure_panel", "panel_role", "task", "metric", "eval_unit", "n_units", "method",
        "method_value", "own_value", "diff", "ci_lo", "ci_hi", "resample_unit", "n_resample_units", "comparison_class",
        "run_type", "repro_status", "n_original", "n_pair_common", "n_all_common", "notes"]


def main():
    log = json.load(open(RUN / "log.json"))
    own = pd.read_csv(RUN / "own_mrna_per_tf.tsv", sep="\t")
    om = own[own.control_set == "main"].set_index("tf")
    dres = pd.read_csv(RUN / "s5_decoupler_ulm.tsv", sep="\t").set_index("tf")
    s4 = pd.read_csv(RUN / "s4_own_rank.tsv", sep="\t")
    ph = pd.read_csv(RUN / "posthoc_s1_decoupler_vs_own.tsv", sep="\t").set_index("tf")
    rows = []
    base = dict(candidate_id=CID, paper=PAPER, task="cell discrimination (double-KD vs control cells, per TF)",
                ci_lo=np.nan, ci_hi=np.nan, resample_unit="source_study", n_resample_units=1)
    # 1) primary, descriptive: reported per-TF changes alongside own-mRNA on the same 9,439 cells
    for metric, rep, owncol in [("delta_mean_KD_minus_control", S6A, "delta"), ("LFC_log2_meanKD_over_meanCtrl", S6B, "lfc")]:
        for m, d in rep.items():
            for tf, v in d.items():
                r = om.loc[tf]
                rows.append({**base, "figure_panel": "Fig3B/FigS6A" if owncol == "delta" else "Fig3B/FigS6B", "panel_role": "supp",
                             "metric": metric, "eval_unit": "cells", "n_units": int(r.n_kd + r.n_ctrl), "method": m,
                             "method_value": v, "own_value": r[owncol], "diff": np.nan,
                             "comparison_class": "aggregate_only", "run_type": "reported",
                             "repro_status": ("reproduced" if m == "decoupleR" else "not_checked_no_author_output"),
                             "n_original": 9, "n_pair_common": len(d), "n_all_common": 1,
                             "notes": f"TF={tf}; not a direct comparison (activity vs expression scales differ; no win decided); "
                                      f"own: n_kd={int(r.n_kd)}, n_ctrl={int(r.n_ctrl)}, own P(rank-sum)={r.p_wilcoxon:.3g}, own AUROC={r.auroc:.3f}"})
    for (m, tf), (lfc, p) in TEXT.items():
        r = om.loc[tf]
        rows.append({**base, "figure_panel": "Sec3.3 text", "panel_role": "supp", "metric": "wilcoxon_P", "eval_unit": "cells",
                     "n_units": int(r.n_kd + r.n_ctrl), "method": m, "method_value": p, "own_value": r.p_wilcoxon, "diff": np.nan,
                     "comparison_class": "aggregate_only", "run_type": "reported", "repro_status": "not_checked_no_author_output",
                     "n_original": 9, "n_pair_common": 1, "n_all_common": 1,
                     "notes": f"TF={tf}; text LFC={lfc}; P sizes not used to decide wins"
                              + ("; text BITFAM ELK1 not shown in Fig.S6 (BITFAM has EGR1 only)" if m == "BITFAM" else "")
                              + ("; Fig.S6B gives CREB1 LFC -16.55 vs text -0.28" if tf == "CREB1" else "")})
    n_own_01 = int(((om.loc[TFS9, "delta"] < 0) & (om.loc[TFS9, "p_wilcoxon"] < 0.01)).sum())
    n_own_05 = int(((om.loc[TFS9, "delta"] < 0) & (om.loc[TFS9, "p_wilcoxon"] < 0.05)).sum())
    rows.append({**base, "figure_panel": "Fig3B + Sec3.3", "panel_role": "supp", "metric": "n_TFs_decrease_and_P<0.01",
                 "eval_unit": "TF", "n_units": 9, "method": "scRegulate", "method_value": 9, "own_value": n_own_01, "diff": np.nan,
                 "comparison_class": "aggregate_only", "run_type": "reported", "repro_status": "not_checked_no_author_output",
                 "n_original": 9, "n_pair_common": 9, "n_all_common": 9,
                 "notes": f"method value = text claim 'all tested perturbations P<.01' (text also gives CREB1 P=.011; Fig.S6A IRF1/ETS1 delta -0.00); "
                          f"own at P<0.05: {n_own_05}/9; descriptive only, not a decision rule"})
    # 2) S5 secondary: decoupleR ULM (reproduced) vs own on same cells, AUROC (lower=perturbed)
    diffs = []
    for tf in TFS9:
        r, d = om.loc[tf], dres.loc[tf]
        diffs.append(d.auroc - r.auroc)
        rows.append({**base, "figure_panel": "FigS6A (decoupleR column)", "panel_role": "supp", "metric": "cell_AUROC",
                     "eval_unit": "cells", "n_units": int(r.n_kd + r.n_ctrl), "method": "decoupleR_ULM_CollecTRI",
                     "method_value": d.auroc, "own_value": r.auroc, "diff": d.auroc - r.auroc,
                     "comparison_class": "direct_partial_panel", "run_type": "independent_reimpl", "repro_status": "reproduced",
                     "n_original": 9, "n_pair_common": 9, "n_all_common": 9,
                     "notes": f"TF={tf}; secondary (comparator, not the promoted method; AUROC added by audit, not an original metric); "
                              f"controls span 3 screens (confounded)"})
    rows.append({**base, "figure_panel": "FigS6A (decoupleR column)", "panel_role": "supp", "metric": "cell_AUROC_mean_over_TFs",
                 "eval_unit": "TF", "n_units": 9, "method": "decoupleR_ULM_CollecTRI", "method_value": dres.loc[TFS9, "auroc"].mean(),
                 "own_value": om.loc[TFS9, "auroc"].mean(), "diff": float(np.mean(diffs)),
                 "comparison_class": "direct_partial_panel", "run_type": "independent_reimpl", "repro_status": "reproduced",
                 "n_original": 9, "n_pair_common": 9, "n_all_common": 9,
                 "notes": f"1 source study (<5): no CI; decoupleR higher in {int(np.sum(np.array(diffs) > 0))}/9 TFs"})
    for tf in TFS9:
        p = ph.loc[tf]
        rows.append({**base, "figure_panel": "FigS6A (decoupleR column)", "panel_role": "supp", "metric": "cell_AUROC",
                     "eval_unit": "cells", "n_units": int(p.n_kd + p.n_ctrl), "method": "decoupleR_ULM_CollecTRI",
                     "method_value": p.decoupler_auroc, "own_value": p.own_auroc, "diff": p.decoupler_auroc - p.own_auroc,
                     "comparison_class": "direct_partial_panel", "run_type": "additional_condition", "repro_status": "NA",
                     "n_original": 9, "n_pair_common": 9, "n_all_common": 9,
                     "notes": f"TF={tf}; POST-HOC sensitivity: controls = High-MOI guide-less cells (n={int(p.n_ctrl)})"})
    # 3) S4 own-only TF identification rank
    k = log["s4_candidates"]
    for _, r in s4.iterrows():
        rows.append({**base, "figure_panel": "FigS6C analogue", "panel_role": "supp", "task": "TF identification within KD group",
                     "metric": "scaled_rank_of_perturbed_TF (1=best)", "eval_unit": "candidate TFs", "n_units": int(r.k),
                     "method": "NA (method ranks not recoverable)", "method_value": np.nan, "own_value": r.scaled, "diff": np.nan,
                     "comparison_class": "not_recoverable", "run_type": "additional_condition", "repro_status": "NA",
                     "n_original": k["total"], "n_pair_common": k["measured"], "n_all_common": np.nan,
                     "notes": f"unit={r.unit}; own rank {r['rank']}/{int(r.k)}; candidates = CollecTRI TFs passing scRegulate rule here "
                              f"({k['total']}, Table S2 reports 241); {k['dropped_unmeasured']} unmeasured dropped"})
    out = pd.DataFrame(rows)[COLS]
    out.to_csv(TAB / "r4_c018_selfmrna.tsv", sep="\t", index=False, float_format="%.6g")

    # repro table
    rp = []
    for tf in TFS9:
        d = dres.loc[tf]
        rp.append(dict(item=f"decoupleR delta {tf} (Fig.S6A)", original=S6A["decoupleR"][tf], reproduced=round(d.delta, 4),
                       tolerance="abs<=0.02 (2-dec print)", status="reproduced" if abs(d.delta - S6A["decoupleR"][tf]) <= 0.02 else "not_reproduced",
                       run_type="independent_reimpl", notes="ULM, CollecTRI (repo prior), tmin=5, decoupler 2.1.1, X of pertpy dixit_2016"))
    for tf in TFS9:
        d = dres.loc[tf]
        lfc = np.log2(d.mean_kd / d.mean_ctrl) if d.mean_kd / d.mean_ctrl > 0 else np.nan
        rp.append(dict(item=f"decoupleR LFC {tf} (Fig.S6B)", original=S6B["decoupleR"][tf], reproduced=round(lfc, 4),
                       tolerance="abs<=0.02", status="reproduced" if abs(lfc - S6B["decoupleR"][tf]) <= 0.02 else "not_reproduced",
                       run_type="independent_reimpl", notes="LFC = log2(mean_KD/mean_ctrl) of activity (ratio of two negative means for IRF1, ELF1)"))
    rp += [
        dict(item="cells post-QC (Table S2)", original=9439, reproduced=log["n_pipeline_cells"], tolerance="exact",
             status="reproduced" if log["n_pipeline_cells"] == 9439 else "not_reproduced", run_type="official_rerun",
             notes="notebook Data_Preparation cells 20-22 logic; 561 double-KD + 8,878 'control'"),
        dict(item="genes post-QC (Table S2)", original=18531, reproduced=log["shape_file"][1], tolerance="exact",
             status="reproduced" if log["shape_file"][1] == 18531 else "not_reproduced", run_type="official_rerun",
             notes=f"filters are no-ops (min n_genes {log['min_n_genes_obs']}, min n_cells {log['min_n_cells_var']})"),
        dict(item="TFs retained (Table S2)", original=241, reproduced=log["prior_tfs"], tolerance="exact",
             status="not_reproduced", run_type="independent_reimpl", notes="adapt_prior_and_data rule (min_targets=10 on weight sums) with repo CollecTRI; prior version used in paper unconfirmed"),
        dict(item="targets retained (Table S2)", original=4213, reproduced=log["prior_targets"], tolerance="exact",
             status="not_reproduced", run_type="independent_reimpl", notes="as above"),
        dict(item="TFs in Fig.3B", original="10 in text / 9 in figure", reproduced=len(log["pipeline_groups"]), tolerance="exact",
             status="reconciled", run_type="official_rerun", notes="YY1 lost: guide sgYY1_10 parsed as 'YY10' -> 'YY10+YY1' labelled mixed (18 cells)"),
    ]
    pd.DataFrame(rp).to_csv(TAB / "r4_c018_repro.tsv", sep="\t", index=False)

    # sources / overlap map
    cnt = pd.read_csv(RUN / "pipeline_group_counts.tsv", sep="\t", index_col=0)
    src = []
    for g in cnt.index:
        for exp, n in cnt.loc[g].items():
            if n == 0:
                continue
            gsm = {"p7d": "GSM2396858", "pt214d": "GSM2396859", "ph14d": "GSM2396860"}[exp]
            tp = {"p7d": "7 d", "pt214d": "13 d", "ph14d": "13 d high MOI (ID prefix ph14d)"}[exp]
            ov = {"p7d": "same GSM as 03 (day7) and 01 (k562_tfs_7); 2,389 of these C018 control cells are in 03's day7 matrix "
                         "(03 guide matrix assigns a TF guide to 1,781); 0 cells shared with 01's evaluated cells",
                  "pt214d": "same GSM as 03 (day13); 1,771 of these C018 control cells are in 03's day13 matrix (TF guide in 03: 1,443)",
                  "ph14d": "High-MOI screen: not used by 03 or 01"}[exp]
            src.append(dict(candidate_id=CID, figure_panel="Fig3B/FigS6", source_study="GSE90063 (PMID 27984732)", accession=gsm,
                            samples_or_cells=int(n), control="guide-less cells (pertpy 'control') from 3 screens" if g == "control" else "control group of this table",
                            tf="control" if g == "control" else g.split("+")[0],
                            perturbation_type="none" if g == "control" else "CRISPR-Cas9 KO, 2 distinct sgRNAs (paper: CRISPRi)",
                            timepoint=tp, contrast_id=f"C018_{g}_vs_control", cell_line="K562",
                            notes=ov + "; NeighbourNet (Deng 2026) overlap unconfirmed (data not obtained)"))
    pd.DataFrame(src).to_csv(TAB / "r4_c018_sources.tsv", sep="\t", index=False)

    # plot data: per-TF reported vs own
    pdl = []
    for tf in TFS9:
        r = om.loc[tf]
        pdl.append(dict(tf=tf, own_delta=r.delta, own_lfc=r.lfc, own_p=r.p_wilcoxon, own_auroc=r.auroc,
                        scRegulate_delta_reported=S6A["scRegulate"][tf], scRegulate_lfc_reported=S6B["scRegulate"][tf],
                        decoupleR_delta_reported=S6A["decoupleR"][tf], decoupleR_auroc_reimpl=dres.loc[tf, "auroc"],
                        decoupleR_p_reimpl=dres.loc[tf, "p_wilcoxon"]))
    pd.DataFrame(pdl).to_csv(PLOT / "r4_c018_per_tf.tsv", sep="\t", index=False, float_format="%.6g")
    print(out.shape, len(rp), len(src))


if __name__ == "__main__":
    main()
