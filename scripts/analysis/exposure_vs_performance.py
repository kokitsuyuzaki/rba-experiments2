"""Main analysis: is higher re-use of evaluation information associated with higher reported performance on the same task?
Unit of analysis = one method/resource within one paper x panel x task x metric x evaluation set. Exposure is taken per route from
results/tables/exposure.tsv as an identification interval [c/N, (c+u)/N]; never collapsed to a midpoint, never back-calculated.
A route with no registry row for a method is 'not assessed' (NA), not zero.
Association statistic: Spearman rho (scipy, average ranks for ties) of exposure vs performance, computed ONLY when exposure is a point
value for every method (lower == upper) and at least 2 methods are in each exposure level / >= 4 distinct points; otherwise
the reason is recorded. A binary exposure with one method in a group gives a descriptive rho only (flagged, not interpretable).
Different metrics/tasks are never pooled into one correlation.
Outputs: results/tables/exposure_performance.tsv (points), results/tables/exposure_performance_tests.tsv (per stratum)."""
import pathlib, numpy as np, pandas as pd
from scipy.stats import spearmanr
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"
E = pd.read_csv(T / "exposure.tsv", sep="\t", dtype={"paper_id": str})
def expo(pid, m, route):
    r = E[(E.paper_id == pid) & (E.method_or_resource == m) & (E.route == route)]
    if not len(r): return dict(x_lower=np.nan, x_upper=np.nan, x_status="not assessed", N=np.nan, c=np.nan, u=np.nan)
    r = r.iloc[0]
    if r.N == 0: return dict(x_lower=np.nan, x_upper=np.nan, x_status="N=0 (not estimable)", N=0, c=0, u=0)
    st = "structural zero" if r.structural_zero == r.N else ("point" if r.unknown == 0 else "interval")
    return dict(x_lower=r.lower, x_upper=r.upper, x_status=st, N=int(r.N), c=int(r.confirmed), u=int(r.unknown))
P = []
# 01: mean cell AUROC per method, own scorable set and 8-method common set (re-aggregated author output, Zhu b904196)
C1 = pd.read_csv(T / "p01_common_set_claims.tsv", sep="\t").query("metric == 'auroc_mean'")
for r in C1.itertuples():
    for route in ["A", "B", "C"]:
        P.append(dict(paper_id="01", panel="Fig 2 / text (cell AUROC)", task="perturbed-TF recovery, single cells", metric="mean cell AUROC",
                      eval_set="own scorable set" if r.set == "own_coverage" else "8-method common set (43 perturbations)",
                      method=r.method, route=route, y=r.value, n_units=int(r.n), unit="perturbation", value_source="re-aggregated author output",
                      independent_sources=np.nan, **expo("01", r.method, route)))
# 03: Fig 3a AUROC per dataset (recomputed from distributed scores; equal to reported)
C3 = pd.read_csv(T / "p03_fig3a_reaggregate.tsv", sep="\t")
for r in C3.itertuples():
    for route in ["A", "C"]:
        P.append(dict(paper_id="03", panel="Fig 3a", task=f"perturbed-TF recovery, {r._2}", metric="pooled AUROC", eval_set=f"shared TFs (coverage {r.coverage})",
                      method=r.method, route=route, y=r.auroc_recomputed, n_units=int(r.n_pos), unit="perturbation experiment",
                      value_source="recomputed from distributed scores", independent_sources=np.nan, **expo("03", r.method, route)))
P = pd.DataFrame(P); P.to_csv(T / "exposure_performance.tsv", sep="\t", index=False)
rows = []
for k, g in P.groupby(["paper_id", "panel", "task", "metric", "eval_set", "route"]):
    rec = dict(zip(["paper_id", "panel", "task", "metric", "eval_set", "route"], k), n_methods=len(g),
               n_not_assessed=int((g.x_status == "not assessed").sum()), n_interval=int((g.x_status == "interval").sum()))
    ok = g[g.x_status.isin(["point", "structural zero"])]
    if rec["n_not_assessed"] or rec["n_interval"]:
        rec.update(rho=np.nan, status="not estimable", reason="exposure is an interval or not assessed for some methods")
    elif ok.x_lower.nunique() < 2:
        rec.update(rho=np.nan, status="not estimable", reason=f"exposure constant ({ok.x_lower.iloc[0]:g}) across methods")
    else:
        rho = spearmanr(ok.x_lower, ok.y).statistic; lv = ok.x_lower.value_counts()
        binary = ok.x_lower.nunique() == 2
        if binary and lv.min() < 2:
            rec.update(rho=rho, status="descriptive only", reason=f"binary exposure; smallest group has {lv.min()} method(s)")
        elif len(ok) < 4:
            rec.update(rho=rho, status="descriptive only", reason="fewer than 4 points")
        else:
            rec.update(rho=rho, status="estimated", reason="")
        rec.update(levels="; ".join(f"x={x:g}: n={n}" for x, n in lv.sort_index().items()),
                   mean_y_exposed=ok.y[ok.x_lower > 0].mean(), mean_y_unexposed=ok.y[ok.x_lower == 0].mean())
    rows.append(rec)
# strata where no per-method performance can be paired with a measured exposure
for pid, why in [("02", "only CollecTRI has an exposure row (A: N=388, all unknown); comparators not assessed"),
                 ("05", "TFActProfiler A unknown for all 1423 experiments (training sample lists unpublished); comparators not assessed"),
                 ("06", "only ARCHS4 has an exposure row (A interval [0, 0.17]); other libraries not assessed"),
                 ("07", "single resource; exposure measured for the whole benchmark, not per confidence level"),
                 ("08", "C structural zero for every method (constant)")]:
    rows.append(dict(paper_id=pid, status="not estimable", reason=why))
R = pd.DataFrame(rows); R.to_csv(T / "exposure_performance_tests.tsv", sep="\t", index=False)
print(R[["paper_id", "task", "eval_set", "route", "n_methods", "rho", "status", "reason"]].to_string())
