"""Build results/tables/exposure.tsv from docs/exposure_registry.tsv (manually curated from docs/audits, one row per paper x method x route).
Bounds per CLAUDE.md: lower c/N, upper (c+u)/N, tracked (N-u)/N; N excludes not_applicable; N=0 -> NA.
structural_zero counts are kept in N (proven zero) and add to neither c nor u."""
import pathlib, sys, pandas as pd, numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
R = pd.read_csv(ROOT / "docs/exposure_registry.tsv", sep="\t", dtype={"paper_id": str})
chk = R.confirmed + R.unknown + R.refuted + R.structural_zero
assert (chk == R.N).all(), R[chk != R.N]
R["lower"] = np.where(R.N > 0, R.confirmed / R.N, np.nan)
R["upper"] = np.where(R.N > 0, (R.confirmed + R.unknown) / R.N, np.nan)
R["tracked"] = np.where(R.N > 0, (R.N - R.unknown) / R.N, np.nan)
R.to_csv(ROOT / "results/tables/exposure.tsv", sep="\t", index=False)
print(R[["paper_id", "method_or_resource", "route", "N", "lower", "upper", "tracked"]].round(3).to_string())
