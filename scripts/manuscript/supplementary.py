"""Write Additional file 1 (Supplementary Tables S1-S6) as one XLSX workbook.

    /data/conda/envs/rba2-dcp/bin/python scripts/manuscript/supplementary.py
Each sheet is a copy of a result table in results/tables/, with a title row and the column dictionary note.
"""
import csv, pathlib
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"
DOCS = ROOT / "docs"
SHEETS = [("S1", T / "reproduction.tsv", "Reproduced values against reported values, and how each was obtained"),
          ("S1b", T / "p04_tableS1_repro.tsv", "metaTF study: reproduction of the guide-selection table"),
          ("S1c", T / "p04_cellset_summary.tsv", "metaTF study: evaluation cell sets reconstructed against the reported set"),
          ("S2", DOCS / "search_round3_selfmrna.tsv", "Previous use of the TF's own mRNA in the eight audited studies and in the further studies screened"),
          ("S3a", T / "selfmrna_summary.tsv", "Own-mRNA baseline for every study, panel and method under the original conditions, with selection removed and without self-edges"),
          ("S3b", T / "p02_selfmrna_boot.tsv", "CollecTRI study: pooled metrics and study-resampling intervals for method minus own-mRNA baseline"),
          ("S3c", T / "p06_selfmrna_feasibility.tsv", "ChEA3 study: which panels allow an own-mRNA baseline, and why"),
          ("S3d", T / "selfmrna_candidates_removed.tsv", "Candidates removed because their own gene was not measured, by study"),
          ("S3e", T / "p04_own_mrna_vs_methods.tsv", "metaTF study: own-mRNA baseline against published metaTF and SCENIC values and recomputed DoRothEA, with and without guide selection"),
          ("S3f", T / "p04_per_tf_auroc.tsv", "metaTF study: per-TF AUROC of the own-mRNA baseline and recomputed DoRothEA"),
          ("S4a", T / "p01_participation.tsv", "Zhu benchmark: participation of evaluated cells in network fitting, by method"),
          ("S4b", T / "p01_composition_v2.tsv", "Zhu benchmark: perturbed-cell composition against performance and gains, with three resampling schemes"),
          ("S4c", T / "p01_overlap_swap.tsv", "TP53 knockdown (doxorubicin): AUROC on cells used and not used in fitting"),
          ("S5a", ROOT / "docs/search_round4_selfmrna.tsv", "Further published benchmarks: search record (dates, sources, queries, decisions and reasons)"),
          ("S5b", T / "r4_primary.tsv", "Further published benchmarks: pre-specified primary comparisons"),
          ("S5c", T / "r4_selfmrna_all.tsv", "Further published benchmarks: all comparisons, with class, reproduction status and denominators"),
          ("S5d", T / "r4_overlap_summary.tsv", "Further published benchmarks: TF-series pairs shared with or new to the first eight studies"),
          ("S5e", T / "r4_overlap_map.tsv", "Further published benchmarks: evaluation units and their sources"),
          ("S6", T / "manuscript_values.tsv", "Every number quoted in the manuscript, with its source table")]
wb = Workbook(); wb.remove(wb.active)
readme = wb.create_sheet("README")
readme.append(["Additional file 1. Supplementary Tables S1-S6 for 'Does Inferred Transcription Factor Activity Beat the Transcription Factor's Own mRNA?'."]); readme["A1"].font = Font(bold=True)
readme.append(["Column definitions: results/tables/README.md in https://github.com/kokitsuyuzaki/rba-experiments2. Unknown values are left as recorded (never set to zero); NA means not estimable. Differences are method minus own-mRNA baseline."])
readme.append([])
for s, f, d in SHEETS: readme.append([f"Table {s}", d])
readme.append([]); readme.append(["Study codes used in the tables", "Study as named in the manuscript"])
for k, v in [("01", "Zhu benchmark"), ("02", "CollecTRI study"), ("03", "Holland comparison"), ("04", "metaTF study"), ("05", "TFActProfiler study"), ("06", "ChEA3 study"), ("07", "DoRothEA study"), ("08", "decoupleR study")]: readme.append([k, v])
for s, f, d in SHEETS:
    ws = wb.create_sheet(f"Table {s}")
    if not f.exists(): print("missing", f); continue
    rows = list(csv.reader(open(f), delimiter="\t"))
    ws.append([f"Supplementary Table {s} | {d}."]); ws["A1"].font = Font(bold=True)
    for i, r in enumerate(rows):
        ws.append([int(x) if x.lstrip("-").isdigit() and len(x) < 12 else x for x in r])
        if i == 0:
            for c in ws[ws.max_row]: c.font = Font(bold=True)
    ws.freeze_panes = "A3"
    for col in ws.columns:
        w = max(len(str(c.value or "")) for c in list(col)[1:200]); ws.column_dimensions[col[0].column_letter].width = min(max(8, w + 1), 60)
    print(s, f.name, len(rows) - 1, "rows")
out = ROOT / "manuscript/review/RBA2_supplementary_tables.xlsx"; wb.save(out); print(out)
