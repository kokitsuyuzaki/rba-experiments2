"""Figure 3: paired intervention effects (results/tables/paired.tsv). Delta = P(original) - P(intervention), with CI where available
and the random-removal null range (grey band) for the A-removal row. Colour = paper (fixed slot). Writes fig3_interventions.{pdf,png}."""
import pathlib, pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = pathlib.Path(__file__).resolve().parents[2]
R = pd.read_csv(ROOT / "results/tables/paired.tsv", sep="\t", dtype={"paper_id": str})
R = R[~R.intervention.str.contains(r"\(intended\)")]   # sensitivity rows kept in table, not plotted
R.to_csv(ROOT / "results/plot_data/fig3_interventions.tsv", sep="\t", index=False)
PAL = {"01": "#257de0", "02": "#f47230", "03": "#00b894", "04": "#f2a600", "05": "#ee7fac", "06": "#008a17", "07": "#6a4ce2", "08": "#ec4647"}
INK, INK2 = "#191919", "#666666"
fig, ax = plt.subplots(figsize=(8.5, 0.5 * len(R) + 1.2))
for i, r in enumerate(R.itertuples()):
    if pd.notna(getattr(r, "null_lo", np.nan)):
        ax.fill_between([r.null_lo, r.null_hi], i - 0.3, i + 0.3, color="#e3e3e3", lw=0, zorder=0)
    if pd.notna(r.ci_lo):
        ax.plot([r.ci_lo, r.ci_hi], [i, i], color=PAL[r.paper_id], lw=2, zorder=2)
    ax.plot(r.delta, i, "o", color=PAL[r.paper_id], ms=7, mec="white", mew=1, zorder=3)
    ax.text(ax.get_xlim()[1] if False else 0.24, i, f"{r.delta:+.3f}  ({r.metric}, n={r.n})", va="center", fontsize=7, color=INK2)
ax.axvline(0, color="#999999", lw=1, zorder=1)
ax.set_yticks(range(len(R))); ax.set_yticklabels([f"{p}  {t}" for p, t in zip(R.paper_id, R.intervention)], fontsize=7.5, color=INK2)
ax.invert_yaxis(); ax.set_xlim(-0.12, 0.23)
ax.set_xlabel("Δ = original − intervention (positive: original depended on the information)", color=INK2, fontsize=8)
for s in ["top", "right"]: ax.spines[s].set_visible(False)
ax.tick_params(colors=INK2, labelsize=7.5)
fig.tight_layout()
out = ROOT / "results/figures"; fig.savefig(out / "fig3_interventions.pdf"); fig.savefig(out / "fig3_interventions.png", dpi=200)
