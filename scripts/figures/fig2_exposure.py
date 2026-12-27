"""Figure 2: frequency of evaluation-information routes (H1) per paper x method, as bounds [lower, upper].
An interval spanning 0-1 means 'not traceable' (unknown), never zero. Structural zeros are drawn as a hollow marker at 0.
Writes results/figures/fig2_exposure.{pdf,png}, results/plot_data/fig2_exposure.tsv"""
import pathlib, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = pathlib.Path(__file__).resolve().parents[2]
E = pd.read_csv(ROOT / "results/tables/exposure.tsv", sep="\t", dtype={"paper_id": str})
E.to_csv(ROOT / "results/plot_data/fig2_exposure.tsv", sep="\t", index=False)
COL = {"A": "#257de0", "B": "#f47230", "C": "#00b894"}   # fixed slots 1-3 (route identity)
INK, INK2 = "#191919", "#666666"
routes = ["A", "B", "C"]
E["label"] = E.paper_id + "  " + E.method_or_resource
labels = list(dict.fromkeys(E.sort_values(["paper_id", "method_or_resource"]).label))
fig, axes = plt.subplots(1, 3, figsize=(10, 0.28 * len(labels) + 1.4), sharey=True)
for ax, r in zip(axes, routes):
    d = E[E.route == r].set_index("label")
    for i, lab in enumerate(labels):
        if lab not in d.index:
            ax.text(0.5, i, "not assessed", ha="center", va="center", fontsize=6.5, color="#aaaaaa"); continue
        x = d.loc[lab]
        if x.structural_zero == x.N:
            ax.plot(0, i, marker="o", mfc="white", mec=COL[r], ms=6, mew=1.5)
        elif x.lower == x.upper:
            ax.plot(x.lower, i, marker="o", color=COL[r], ms=6)
        else:
            ax.plot([x.lower, x.upper], [i, i], color=COL[r], lw=4, solid_capstyle="round", alpha=0.85)
        ax.text(1.04, i, f"{x.tracked:.0%}", va="center", fontsize=6.5, color=INK2)
    ax.set_xlim(-0.05, 1.12); ax.set_title(f"Route {r}", color=INK, fontsize=10, loc="left")
    ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0", "0.5", "1"])
    ax.set_xlabel("Fraction of evaluation units", color=INK2, fontsize=8)
    for s in ["top", "right"]: ax.spines[s].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=7.5)
    ax.text(1.04, -0.9, "tracked", fontsize=6.5, color=INK2)
axes[0].set_yticks(range(len(labels))); axes[0].set_yticklabels(labels, fontsize=7.5, color=INK2); axes[0].invert_yaxis()
h = [Line2D([], [], color=INK2, lw=4, label="bounds [lower, upper]"), Line2D([], [], marker="o", ls="", color=INK2, label="fully traced (lower = upper)"),
     Line2D([], [], marker="o", ls="", mfc="white", mec=INK2, label="structural zero (proven)")]
fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=7.5, labelcolor=INK2)
fig.tight_layout(rect=(0, 0.05, 1, 1))
out = ROOT / "results/figures"; fig.savefig(out / "fig2_exposure.pdf"); fig.savefig(out / "fig2_exposure.png", dpi=200)
