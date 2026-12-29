"""Round 4: merge per-candidate own-mRNA tables, overlap maps and a per-paper summary.

Inputs : results/tables/r4_<ID>_selfmrna.tsv, r4_<ID>_sources.tsv (written by each candidate's scripts)
Outputs: results/tables/r4_selfmrna_all.tsv, r4_overlap_map.tsv, r4_summary.tsv
Rows of the first round (01,02,03,05,07,08) are kept apart: they come from selfmrna_summary.tsv and
are not re-scored here.
"""
import glob
import pathlib
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
T = ROOT / "results/tables"
COLS = ["candidate_id", "paper", "figure_panel", "panel_role", "task", "metric", "eval_unit", "n_units", "method",
        "method_value", "own_value", "diff", "ci_lo", "ci_hi", "resample_unit", "n_resample_units", "comparison_class",
        "run_type", "repro_status", "n_original", "n_pair_common", "n_all_common", "notes"]


def read_all(pattern):
    out = []
    for f in sorted(glob.glob(str(T / pattern))):
        d = pd.read_csv(f, sep="\t")
        d["source_file"] = pathlib.Path(f).name
        out.append(d)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


S = read_all("r4_*_selfmrna.tsv")
S = S[[c for c in COLS if c in S.columns] + [c for c in S.columns if c not in COLS]]
S.to_csv(T / "r4_selfmrna_all.tsv", sep="\t", index=False)

O = read_all("r4_*_sources.tsv")
if len(O):
    key = [c for c in ["source_study", "accession", "tf", "perturbation_type", "contrast_id", "cell_line"] if c in O.columns]
    O["overlap_key"] = O[key].astype(str).agg("|".join, axis=1)
    O["n_candidates_sharing"] = O.groupby("overlap_key").candidate_id.transform("nunique")
    O.to_csv(T / "r4_overlap_map.tsv", sep="\t", index=False)


def verdict(r):
    if pd.isna(r["diff"]):
        return "NA"
    if pd.notna(r.get("ci_lo")) and pd.notna(r.get("ci_hi")):
        if r.ci_lo > 0:
            return "method ahead"
        if r.ci_hi < 0:
            return "baseline ahead"
        return "not resolved"
    return "method higher (no interval)" if r["diff"] > 0 else ("baseline higher (no interval)" if r["diff"] < 0 else "equal")


if len(S):
    S["verdict"] = S.apply(verdict, axis=1)
    S.to_csv(T / "r4_selfmrna_all.tsv", sep="\t", index=False)
    print(S.groupby(["candidate_id", "comparison_class"]).size().to_string())
