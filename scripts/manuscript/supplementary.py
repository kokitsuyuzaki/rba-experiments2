"""Write Additional file 1 (Supplementary Tables S1-S6) as one XLSX workbook.

    /data/conda/envs/rba2-dcp/bin/python scripts/manuscript/supplementary.py
Each sheet is a copy of a result table in results/tables/, with a title row and the column dictionary note.
"""
import csv, pathlib
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"
SHEETS = [("S1", "exposure.tsv", "Exposure to evaluation information for every study, method and way of entry, with evidence"),
          ("S2", "exposure_performance_tests.tsv", "Comparisons of exposure and performance, and why each could or could not be estimated"),
          ("S3", "claims.tsv", "Audited original claims and the evidence for each outcome"),
          ("S4", "reproduction.tsv", "Reproduced values and how each was obtained"),
          ("S5", "paired.tsv", "Paired results of every change of information source on fixed evaluation units"),
          ("S6", "manuscript_values.tsv", "Every number quoted in the manuscript, with its source table")]
wb = Workbook(); wb.remove(wb.active)
readme = wb.create_sheet("README")
readme.append(["Additional file 1. Supplementary Tables S1-S6 for 'A Retrospective Benchmark Audit of Transcription Factor Activity Inference'."]); readme["A1"].font = Font(bold=True)
readme.append(["Column definitions: results/tables/README.md in https://github.com/kokitsuyuzaki/rba-experiments2. Unknown values are left as recorded (never set to zero); NA means not estimable."])
readme.append([])
for s, f, d in SHEETS: readme.append([f"Table {s}", d])
readme.append([]); readme.append(["Study codes used in the tables", "Study as named in the manuscript"])
for k, v in [("01", "Zhu benchmark"), ("02", "CollecTRI study"), ("03", "Holland comparison"), ("04", "metaTF study"), ("05", "TFActProfiler study"), ("06", "ChEA3 study"), ("07", "DoRothEA study"), ("08", "decoupleR study")]: readme.append([k, v])
readme.append([]); readme.append(["Way-of-entry codes", "Meaning"])
for k, v in [("A", "same-experiment reuse"), ("B", "same-TF knowledge from other experiments"), ("C", "fitting on evaluation data")]: readme.append([k, v])
for s, f, d in SHEETS:
    ws = wb.create_sheet(f"Table {s}")
    rows = list(csv.reader(open(T / f), delimiter="\t"))
    ws.append([f"Supplementary Table {s} | {d}."]); ws["A1"].font = Font(bold=True)
    for i, r in enumerate(rows):
        ws.append([int(x) if x.lstrip("-").isdigit() and len(x) < 12 else x for x in r])
        if i == 0:
            for c in ws[ws.max_row]: c.font = Font(bold=True)
    ws.freeze_panes = "A3"
    for col in ws.columns:
        w = max(len(str(c.value or "")) for c in list(col)[1:200]); ws.column_dimensions[col[0].column_letter].width = min(max(8, w + 1), 60)
    print(s, f, len(rows) - 1, "rows")
out = ROOT / "manuscript/review/RBA2_supplementary_tables.xlsx"; wb.save(out); print(out)
