"""Figure 5: mechanisms behind reported performance.
a: 01, each method minus the perturbed TF's own mRNA (cell AUROC), study bootstrap 95% CI (01 author outputs + added ULM arms).
b: self-edge removal: AUROC(with self-edges) - AUROC(without), 01 data (dataset bootstrap) and 05 KD benchmark (TF-cluster bootstrap).
c: 01 metaTF Merge, Dox TP53: GRN fit on all cells / control cells only / size-matched random cells (single run each).
Writes results/figures/fig5_mechanisms.{pdf,png} and results/plot_data/fig5_*.tsv"""
import pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"; PD = ROOT / "results/plot_data"
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"; C01, C05 = "#257de0", "#ee7fac"
B = pd.read_csv(T / "p01_own_mrna_baseline.tsv", sep="\t")[["method", "n", "diff", "ci_lo", "ci_hi"]].assign(source="01 author output")
P5 = pd.read_csv(T / "p05_on_p01.tsv", sep="\t")
add = P5[P5.comparator == "tf_own_mrna"].assign(method=lambda d: d.arm.map({"ulm_tfactprofiler_all": "ULM + TFActProfiler (05)", "ulm_collectri": "ULM + CollecTRI"}))
A = pd.concat([B, add[["method", "n", "diff", "ci_lo", "ci_hi"]].assign(source="added (this audit)")]).sort_values("diff").reset_index(drop=True)
A.to_csv(PD / "fig5a_own_mrna.tsv", sep="\t", index=False)
rows = []
for r in P5[P5.comparator == "ulm_tfactprofiler_all_no_self"].itertuples():
    rows.append(dict(label="01 sc data: TFActProfiler", diff=r.diff, ci_lo=r.ci_lo, ci_hi=r.ci_hi, paper="05", eval_data_source="01 (single-cell)", network_source="05 TFActProfiler", metric="mean cell AUROC"))
S = pd.read_csv(T / "p01_selfexpr.tsv", sep="\t").pivot_table(index=["perturbation", "dataset"], columns="condition", values="p01_auroc").dropna(subset=["ulm_collectri", "ulm_collectri_no_self"]).reset_index()
S["x"] = S.ulm_collectri - S.ulm_collectri_no_self; g = {u: S.x[S.dataset == u].values for u in S.dataset.unique()}; rng = np.random.default_rng(5)
bs = [np.concatenate([g[u] for u in rng.choice(list(g), len(g))]).mean() for _ in range(2000)]
rows.append(dict(label="01 sc data: CollecTRI", diff=S.x.mean(), ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5), paper="01", eval_data_source="01 (single-cell)", network_source="02 CollecTRI", metric="mean cell AUROC"))
kb = T / "p05_kd_bench_bootstrap.tsv"
if kb.exists():
    K = pd.read_csv(kb, sep="\t")
    for r in K[(K.arm.isin(["TFActProfiler", "CollecTRI"])) & K.comparator.str.endswith("_noself")].itertuples():
        rows.append(dict(label=f"05 KD {r.cell_line}: {r.arm}", diff=r.diff, ci_lo=r.ci_lo, ci_hi=r.ci_hi, paper="05" if r.arm == "TFActProfiler" else "01",
                          eval_data_source=f"05 KD pseudobulk ({r.cell_line})", network_source="05 TFActProfiler" if r.arm == "TFActProfiler" else "02 CollecTRI", metric="pooled AUROC (TF bootstrap)"))
SE = pd.DataFrame(rows).rename(columns={"paper": "colour_slot_legacy"}); SE.to_csv(PD / "fig5b_selfedge.tsv", sep="\t", index=False)
M = pd.read_csv("/data/rba2/runs/r01_metatf_crestrict_v1/eval_arms.tsv", sep="\t") if pathlib.Path("/data/rba2/runs/r01_metatf_crestrict_v1/eval_arms.tsv").exists() else pd.read_csv(PD / "fig5c_metatf.tsv", sep="\t")
M = M[["arm", "p01_auroc", "p01_ap"]]; M.to_csv(PD / "fig5c_metatf.tsv", sep="\t", index=False)
fig, axes = plt.subplots(1, 3, figsize=(13, 4.4), gridspec_kw=dict(width_ratios=[1.25, 1.2, 0.75]))
ax = axes[0]
for i, r in A.iterrows():
    c = C05 if "05" in r.method else (C01 if r.source.startswith("added") else INK2)
    ax.plot([r.ci_lo, r.ci_hi], [i, i], color=c, lw=1.6); ax.plot(r["diff"], i, "o", color=c, ms=6)
ax.axvline(0, color=GRID, lw=1, zorder=0); ax.set_yticks(range(len(A))); ax.set_yticklabels(A.method, fontsize=7.5, color=INK2)
ax.set_xlabel("AUROC difference: method − TF own mRNA", color=INK2)
ax.set_title("a  01: no method exceeds own-mRNA baseline", loc="left", fontsize=10, color=INK)
ax = axes[1]
for i, r in SE.iterrows():
    c = C05 if r.network_source.startswith("05") else C01
    ax.plot([r.ci_lo, r.ci_hi], [i, i], color=c, lw=1.6); ax.plot(r["diff"], i, "o", color=c, ms=6)
ax.axvline(0, color=GRID, lw=1, zorder=0); ax.set_yticks(range(len(SE))); ax.set_yticklabels(SE.label, fontsize=7.5, color=INK2); ax.invert_yaxis()
ax.set_xlabel("AUROC loss when self-edges are removed", color=INK2)
ax.set_title("b  Self-edges carry part of the signal", loc="left", fontsize=10, color=INK)
ax = axes[2]
lab = {"all": "all cells\n(official)", "ctrl": "control\ncells only", "rand1": "size-matched\nrandom"}
ax.bar(range(len(M)), M.p01_auroc, color=[C01, "#9c9c9c", "#cfcfcf"][:len(M)], width=0.6)
for i, v in enumerate(M.p01_auroc): ax.text(i, v + 0.01, f"{v:.3f}", ha="center", fontsize=8, color=INK2)
ax.set_xticks(range(len(M))); ax.set_xticklabels([lab.get(a, a) for a in M.arm], fontsize=7.5, color=INK2)
ax.set_ylim(0.5, 0.85); ax.set_ylabel("Cell AUROC (TP53, Dox)", color=INK2)
ax.set_title("c  01 metaTF: GRN fit cells", loc="left", fontsize=10, color=INK)
ax.text(0.0, -0.3, "single dataset, one random draw;\nuncertainty not estimable", transform=ax.transAxes, fontsize=7, color=INK2)
for a in axes:
    for s in ["top", "right"]: a.spines[s].set_visible(False)
    a.tick_params(colors=INK2, labelsize=7.5)
fig.tight_layout(); out = ROOT / "results/figures"
fig.savefig(out / "fig5_mechanisms.pdf"); fig.savefig(out / "fig5_mechanisms.png", dpi=200)
