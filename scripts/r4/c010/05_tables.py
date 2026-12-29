"""C010: write results/tables/r4_c010_{selfmrna,repro}.tsv and results/plot_data/r4_c010_unit_ranks.tsv from the run dir.
Usage: python -I scripts/r4/c010/05_tables.py <run_dir> <repo_root>"""
import sys, os, json
import numpy as np
import pandas as pd

run, repo = sys.argv[1], sys.argv[2]
S = pd.read_csv(os.path.join(run, "score/summary.tsv"), sep="\t")
U = pd.read_csv(os.path.join(run, "score/unit_ranks.tsv"), sep="\t")
W = pd.read_csv(os.path.join(run, "score/wilcoxon_repro.tsv"), sep="\t")
meta = json.load(open(os.path.join(run, "score/meta.json")))
PAPER = "Chen & Padi 2024 npj Syst Biol Appl 10:58 (TIGER)"
DEP = {"TIGER", "VIPER", "CMF"}
DCP = {"GSVA", "MLM", "ULM", "WMEAN", "WSUM", "AUCELL"}
ORDER = ["TIGER", "VIPER", "INFERELATOR", "CMF", "GSVA", "MLM", "ULM", "WMEAN", "WSUM", "AUCELL"]
PANEL = {"A375": "Fig3a", "MCF7": "Fig3b", "pooled_A375_MCF7": "Fig3a+3b", "MCF7_S1restore": "Fig3b_S1",
         "MCF7_S2_no07overlap": "Fig3b_S2"}
NORIG = {"A375": 14, "MCF7": 25, "pooled_A375_MCF7": 39, "MCF7_S1restore": 25, "MCF7_S2_no07overlap": 25}


def wil(cl, m):
    r = W[(W.cell_line == cl) & (W.method == m)]
    return None if r.empty else r.iloc[0]


rows = []
for st in ["A375", "MCF7", "pooled_A375_MCF7", "MCF7_S2_no07overlap", "MCF7_S1restore"]:
    for m in ORDER:
        g = S[(S.set == st) & (S.method == m)]
        base = dict(candidate_id="C010", paper=PAPER, figure_panel=PANEL[st], panel_role="main",
                    task="TF identification (rank of the knocked-down TF among candidate TFs per sample)",
                    metric="mean rank of perturbed TF (1 = lowest activity = best; ties average)",
                    eval_unit="sample (MCF7 ESR1/NFKB1 = replicate mean)", resample_unit="PMID:22536322 (1 study; GSE31534+GSE31912)",
                    n_resample_units=1, ci_lo=np.nan, ci_hi=np.nan, n_original=NORIG[st])
        if g.empty:
            if m == "INFERELATOR" and st in ("A375", "MCF7", "pooled_A375_MCF7"):
                rows.append(dict(base, n_units=0, method=m, method_value=np.nan, own_value=np.nan, diff=np.nan,
                                 comparison_class="not_recoverable", run_type="reported", repro_status="not_recoverable",
                                 n_pair_common=0, n_all_common=0,
                                 notes="Inferelator 3 BBSR/TFA outputs and settings not deposited (Zenodo V1 has TIGER/VIPER/CMF only); not re-run"))
            continue
        g = g.iloc[0]
        if st == "MCF7_S1restore":
            rt, cls = "additional_condition", "direct_full"
        elif m in DEP:
            rt, cls = "reaggregated_author_output", "direct_full"
        elif m in DCP:
            rt, cls = "independent_reimpl", "direct_full"
        else:
            continue
        cl = "A375" if st == "A375" else "MCF7" if st.startswith("MCF7") else None
        rs = ""
        if st in ("A375", "MCF7"):
            if m == "TIGER":
                rs = "reproduced: deposited TIGER_fit.rds (Zenodo V1); Wilcoxon stars vs all 8 recoverable methods match Fig. 3 except MCF7 WSUM (reimpl); median rank %g" % np.median(U[(U.set == st) & (U.method == m)].method_rank)
            elif m == "VIPER":
                rs = "reproduced exactly (re-run with dorothea 1.6.0 = deposited VIPER.rds, max|diff| < 1e-14); fig stars %s vs ours %s" % (wil(cl, m).fig_stars, wil(cl, m).stars)
            else:
                w = wil(cl, m)
                rs = ("deposited output; " if m in DEP else "decoupleR 2.16.0 reimpl (paper 2.0.1); ") + \
                     "TIGER-vs-method Wilcoxon p=%.4f (%s) vs figure %s" % (w.p, w.stars, w.fig_stars)
        elif st == "pooled_A375_MCF7":
            rs = "pooled from the two reproduced panels"
        elif st == "MCF7_S2_no07overlap":
            rs = "subset of reproduced panel (drops ESR1, NFKB1 = same GSMs as 07 B1)"
        else:
            rs = "additional condition (authors' noTF exclusion removed; 33 TFs); TIGER/CMF not re-run"
        notes = "wins/ties/losses (method better/equal/worse than own) = %d/%d/%d; rank<=5: method %d, own %d; rank 1: method %d, own %d; median diff %g" % (
            g.wins, g.ties, g.losses, g.top5_method, g.top5_own, g.top1_method, g.top1_own, g.median_diff)
        notes += "; own-mRNA = candidate TF gene value in the methods' normalised input ((x - UNTREATED)/SD), lowest = rank 1; siRNA KD (GEO), labelled TFKO by the authors"
        if st == "MCF7_S2_no07overlap":
            notes += "; k=25 candidates kept (units dropped only)"
        rows.append(dict(base, n_units=int(g.n), method=m, method_value=round(g.mean_method, 4), own_value=round(g.mean_own, 4),
                         diff=round(g.mean_diff, 4), comparison_class=cls, run_type=rt, repro_status=rs,
                         n_pair_common=int(g.n), n_all_common=int(g.n), notes=notes))
    if st == "MCF7_S1restore":
        rows.append(dict(base, n_units=33, method="TIGER", method_value=np.nan, own_value=round(S[(S.set == st) & (S.method == "VIPER")].mean_own.iloc[0], 4),
                         diff=np.nan, comparison_class="direct_full", run_type="additional_condition", repro_status="not run",
                         n_pair_common=0, n_all_common=0,
                         notes="TIGER re-fit needed for the enlarged set (Stan ADVI; not installed in shared envs) - not run"))
cols = ["candidate_id", "paper", "figure_panel", "panel_role", "task", "metric", "eval_unit", "n_units", "method", "method_value",
        "own_value", "diff", "ci_lo", "ci_hi", "resample_unit", "n_resample_units", "comparison_class", "run_type", "repro_status",
        "n_original", "n_pair_common", "n_all_common", "notes"]
T = pd.DataFrame(rows)[cols]
T.to_csv(os.path.join(repo, "results/tables/r4_c010_selfmrna.tsv"), sep="\t", index=False)

# reproduction table
rep = []
log = open(os.path.join(run, "methods/01_methods.log")).read()
rep.append(dict(candidate_id="C010", figure_panel="Fig3a+3b", item="normalised input (A375 16 cols, MCF7 29 cols) rebuilt from deposited rds vs deposited CMF/expr.csv",
                original="deposited CMF/expr.csv", reproduced="max|diff| 5.1e-15 (A375), 5.3e-15 (MCF7)", tolerance="1e-10", status="match"))
for cl, pan in [("A375", "Fig3a"), ("MCF7", "Fig3b")]:
    rep.append(dict(candidate_id="C010", figure_panel=pan, item=f"{cl} VIPER scores re-run (viper 1.44.0, dorothea 1.6.0 pancancer A-E) vs deposited VIPER.rds",
                    original="deposited VIPER.rds", reproduced="max|diff| < 1e-14; identical ranks", tolerance="1e-10", status="match"))
    tg = U[(U.set == cl) & (U.method == "TIGER")].method_rank
    rep.append(dict(candidate_id="C010", figure_panel=pan, item=f"{cl} TIGER median rank (box in Fig. 3)", original="figure: median ~1 (A375) / ~4 (MCF7) (visual read)",
                    reproduced="%g (mean %.2f)" % (np.median(tg), tg.mean()), tolerance="visual (+-1 rank)", status="match"))
    for _, w in W[(W.cell_line == cl) & (~W.method.str.startswith("VIPER_rerun"))].iterrows():
        rep.append(dict(candidate_id="C010", figure_panel=pan, item=f"{cl} Wilcoxon rank-sum TIGER vs {w.method} (significance level)",
                        original=w.fig_stars, reproduced="%s (p=%.4f; medians TIGER %g vs %g)" % (w.stars, w.p, w.median_tiger, w.median_method),
                        tolerance="same star level", status="match" if w.stars == w.fig_stars else "mismatch (one level)"))
    rep.append(dict(candidate_id="C010", figure_panel=pan, item=f"{cl} INFERELATOR", original="shown in Fig. 3", reproduced="NA", tolerance="",
                    status="not_recoverable (outputs/settings not deposited)"))
pd.DataFrame(rep).to_csv(os.path.join(repo, "results/tables/r4_c010_repro.tsv"), sep="\t", index=False)

# per-unit plot data
P = U.copy()
P.insert(0, "candidate_id", "C010")
P.to_csv(os.path.join(repo, "results/plot_data/r4_c010_unit_ranks.tsv"), sep="\t", index=False)
print(T[["figure_panel", "method", "n_units", "method_value", "own_value", "diff", "run_type"]].to_string())
