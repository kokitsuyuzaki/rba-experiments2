"""Write results tables for nonhuman_mabrent from /data/rba2/runs/r4_nonhuman_v1/mabrent (run mabrent.py first)."""
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
RUN = Path("/data/rba2/runs/r4_nonhuman_v1/mabrent")
T = REPO / "results/tables"
PD = REPO / "results/plot_data"
PAPER = "Ma & Brent 2021 Bioinformatics (yeast)"
SRC_STUDY = {"TFKO": "Kemmeren2014_TFKO", "ZEV": "Hackett2020_ZEV15min"}
REPORTED = {("ChIP-CC", "median_rank_pct"): 76.5, ("ChIP-CC", "direction"): 0.66,
            ("ChIP-PC", "median_rank_pct"): 92.0, ("DE-PC", "median_rank_pct"): 96.0}
README_EXPECTED = {("S5", "median_rank_pct"): 86.0, ("S5", "direction"): 0.66}

pu = pd.read_csv(RUN / "per_unit.tsv", sep="\t")
sm = pd.read_csv(RUN / "summary_by_direction.tsv", sep="\t")

rows, rep = [], []
note_common = ("author TFA output (Paper_Inputs) re-evaluated with evaluateTFA.py logic; own = same log2FC input matrix, "
               "z-scored across 180 samples like TFA, ranked among the same 50 network TFs; 1 source study per eval set "
               "-> no CI (n<5)")
for _, s in sm.iterrows():
    u = pu[pu.supp_file == s.supp_file]
    wins = int((u.method_rank_pct > u.own_rank_pct).sum()); ties = int((u.method_rank_pct == u.own_rank_pct).sum())
    losses = int((u.method_rank_pct < u.own_rank_pct).sum())
    role = "main"
    for metric, mv, ov in [("median_rank_pct", s.method_median_rank_pct, s.own_median_rank_pct),
                           ("direction_fraction", s.method_direction, s.own_direction)]:
        rows.append(dict(candidate_id="nonhuman_mabrent", paper=PAPER, figure_panel=f"Fig2A ({s.supp_file})",
                         panel_role=role, task="TF identification (rank of perturbed TF among 50 network TFs)"
                         if metric.startswith("median") else "direction of perturbation",
                         metric=metric, eval_unit=f"perturbed-TF sample in {s['eval']}", n_units=int(s.n_units),
                         method=f"{s.network} (trained {s.train})", method_value=mv, own_value=ov, diff=mv - ov,
                         ci_lo=np.nan, ci_hi=np.nan, resample_unit="source study", n_resample_units=1,
                         comparison_class="direct_full", run_type="reaggregated_author_output",
                         repro_status="matches README for S5; see repro table",
                         n_original=int(s.n_tf), n_pair_common=int(s.n_units), n_all_common=int(s.n_units),
                         notes=note_common + (f"; per-TF method>own {wins}, tie {ties}, own>method {losses}"
                                              if metric.startswith("median") else "")))
# two-direction averages as in Fig. 2A text
for net, g in sm.groupby("network", sort=False):
    for metric, mc, oc in [("median_rank_pct", "method_median_rank_pct", "own_median_rank_pct"),
                           ("direction_fraction", "method_direction", "own_direction")]:
        mv, ov = g[mc].mean(), g[oc].mean()
        rows.append(dict(candidate_id="nonhuman_mabrent", paper=PAPER, figure_panel="Fig2A (avg of 2 directions)",
                         panel_role="main", task="TF identification" if metric.startswith("median") else "direction",
                         metric=metric + "_mean2dir", eval_unit="perturbed-TF sample (TFKO and ZEV)",
                         n_units=int(g.n_units.sum()), method=net, method_value=mv, own_value=ov, diff=mv - ov,
                         ci_lo=np.nan, ci_hi=np.nan, resample_unit="source study", n_resample_units=2,
                         comparison_class="direct_full", run_type="reaggregated_author_output",
                         repro_status=("reported " + str(REPORTED[(net, metric.replace('_fraction', ''))])
                                       if (net, metric.replace('_fraction', '')) in REPORTED else "no text value"),
                         n_original=100, n_pair_common=int(g.n_units.sum()), n_all_common=int(g.n_units.sum()),
                         notes="mean of the two train/test directions, as the paper reports Fig. 2A"))
        key = (net, metric.replace("_fraction", ""))
        if key in REPORTED:
            tol = 0.5 if metric.startswith("median") else 0.01
            rep.append(dict(candidate_id="nonhuman_mabrent", figure_panel="Fig2A text", method=net,
                            metric=metric + "_mean2dir", original_value=REPORTED[key], reproduced_value=mv,
                            abs_diff=abs(mv - REPORTED[key]), tolerance=tol,
                            within_tolerance=bool(abs(mv - REPORTED[key]) <= tol),
                            run_type="reaggregated_author_output",
                            notes="Supplementary TFA files may come from a different random start / stopping rule "
                                  "than the figure (unconfirmed; Zenodo record not reachable, HTTP 403)"))
for (sid, metric), val in README_EXPECTED.items():
    s = sm[sm.supp_file == sid].iloc[0]
    got = s.method_median_rank_pct if metric.startswith("median") else s.method_direction
    rep.append(dict(candidate_id="nonhuman_mabrent", figure_panel=f"Paper_Inputs README ({sid})", method="ChIP-CC",
                    metric=metric, original_value=val, reproduced_value=got, abs_diff=abs(got - val), tolerance=0.0,
                    within_tolerance=bool(abs(got - val) < 1e-9), run_type="reaggregated_author_output",
                    notes="expected output printed in the authors' README"))
pd.DataFrame(rows).to_csv(T / "r4_nonhuman_mabrent_selfmrna.tsv", sep="\t", index=False)
pd.DataFrame(rep).to_csv(T / "r4_nonhuman_mabrent_repro.tsv", sep="\t", index=False)

# sources: one row per perturbed-TF sample used in any network
src = []
for ev in ("TFKO", "ZEV"):
    for tf in sorted(pu[pu["eval"] == ev].tf.unique()):
        src.append(dict(candidate_id="nonhuman_mabrent", figure_panel="Fig2A", source_study=SRC_STUDY[ev],
                        accession=("deleteome_all_mutants_controls.txt (Holstege lab; doi 10.1016/j.cell.2014.02.054)"
                                   if ev == "TFKO" else
                                   "pin_tall_expression_data.zip (Calico; doi 10.15252/msb.20199174)"),
                        samples_or_cells=f"{tf} sample (log2FC vs reference)",
                        control="WT reference (all-zero column added by authors)" if ev == "TFKO"
                        else "WT reference (all-zero column; ZEV log2FC vs 0 min)",
                        tf=tf, perturbation_type="deletion (KO)" if ev == "TFKO" else "induced overexpression (ZEV)",
                        timepoint="steady state" if ev == "TFKO" else "15 min", contrast_id=f"{ev}:{tf}",
                        cell_line="S. cerevisiae BY4742-derived" if ev == "TFKO" else "S. cerevisiae ZEV strains",
                        notes="yeast; no overlap with human/mouse benchmarks 01-08 (strain backgrounds as "
                              "stated by the original data papers, not re-checked)"))
pd.DataFrame(src).to_csv(T / "r4_nonhuman_mabrent_sources.tsv", sep="\t", index=False)
cols = ["supp_file", "network", "train", "eval", "tf", "method_rank_pct", "own_rank_pct", "own_rank_pct_rawlfc",
        "method_dir_correct", "own_dir_correct", "own_log2fc"]
pu[cols].assign(diff_rank_pct=pu.method_rank_pct - pu.own_rank_pct).to_csv(
    PD / "r4_nonhuman_mabrent_per_tf.tsv", sep="\t", index=False)
print(pd.DataFrame(rows)[["figure_panel", "metric", "method", "method_value", "own_value", "diff"]].to_string())
print(pd.DataFrame(rep).to_string())
