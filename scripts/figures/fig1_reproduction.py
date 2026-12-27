"""Figure 1: original (reported) vs our value for every reproduced quantity (results/tables/reproduction.tsv).
Colour = paper (fixed slot per paper ID, never re-assigned); marker = run_type (secondary encoding).
Writes results/figures/fig1_reproduction.{pdf,png} and results/plot_data/fig1_reproduction.tsv
"""
import pathlib
import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[2]
R = pd.read_csv(ROOT / "results/tables/reproduction.tsv", sep="\t").dropna(subset=["reported", "ours"])
# fixed categorical slots (validated default palette, light mode); paper 01..08 -> slot 1..8
PAL = {"01": "#257de0", "02": "#f47230", "03": "#00b894", "04": "#f2a600", "05": "#ee7fac", "06": "#008a17", "07": "#6a4ce2", "08": "#ec4647"}
MK = {"reaggregated_author_output": "o", "patched_official_rerun": "s", "official_rerun": "D", "independent_reimpl": "^"}
LAB = {"reaggregated_author_output": "re-aggregated author output", "patched_official_rerun": "official code, minimal patch",
       "official_rerun": "official code rerun", "independent_reimpl": "independent re-implementation"}
INK, INK2 = "#191919", "#666666"
# only metrics on a 0-1 performance scale
R = R[(R.reported.between(0, 1)) & (R.ours.between(0, 1))].copy()
R.to_csv(ROOT / "results/plot_data/fig1_reproduction.tsv", sep="\t", index=False)

fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.4), gridspec_kw=dict(width_ratios=[1.15, 1]))
ax = axes[0]
ax.plot([0, 1], [0, 1], color="#bbbbbb", lw=1, zorder=0)
for (pid, rt), g in R.groupby(["paper_id", "run_type"]):
    pid = f"{int(pid):02d}" if not isinstance(pid, str) else pid
    ax.scatter(g.reported, g.ours, s=34, marker=MK.get(rt, "o"), color=PAL[pid], edgecolor="white", linewidth=0.8, zorder=3)
ax.set_xlabel("Reported in original paper", color=INK2); ax.set_ylabel("This audit", color=INK2)
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal")
ax.set_title("a  Reported vs reproduced values", loc="left", color=INK, fontsize=10)
# legends: paper (colour) and run type (shape)
from matplotlib.lines import Line2D
pids = sorted({f"{int(p):02d}" if not isinstance(p, str) else p for p in R.paper_id})
h1 = [Line2D([], [], marker="o", ls="", color=PAL[p], label=f"Paper {p}") for p in pids]
h2 = [Line2D([], [], marker=MK[k], ls="", color=INK2, label=LAB[k]) for k in MK if k in set(R.run_type)]
l1 = ax.legend(handles=h1, loc="upper left", frameon=False, fontsize=7.5, labelcolor=INK2)
ax.add_artist(l1); ax.legend(handles=h2, loc="lower right", frameon=False, fontsize=7, labelcolor=INK2)

ax = axes[1]
R["pid"] = [f"{int(p):02d}" if not isinstance(p, str) else p for p in R.paper_id]
order = ["match", "within_2x_tol", "mismatch"]
cnt = R.groupby(["pid", "status"]).size().unstack(fill_value=0).reindex(columns=order, fill_value=0)
y = range(len(cnt))
left = 0
shade = {"match": "#4d4d4d", "within_2x_tol": "#9c9c9c", "mismatch": "#d9d9d9"}
lab = {"match": "within tolerance", "within_2x_tol": "within 2x tolerance", "mismatch": "outside"}
for s in order:
    ax.barh(list(y), cnt[s], left=left if isinstance(left, int) else left.values, color=shade[s], edgecolor="white", linewidth=2, label=lab[s], height=0.6)
    left = cnt[s] if isinstance(left, int) else left + cnt[s]
ax.set_yticks(list(y)); ax.set_yticklabels([f"Paper {p}" for p in cnt.index], color=INK2); ax.invert_yaxis()
for i, tot in enumerate(cnt.sum(1)):
    ax.text(tot + 1, i, str(tot), va="center", fontsize=8, color=INK2)
ax.set_xlabel("Number of reproduced values", color=INK2)
ax.set_title("b  Agreement status", loc="left", color=INK, fontsize=10)
ax.legend(frameon=False, fontsize=7.5, loc="lower right", labelcolor=INK2)
for a in axes:
    for s in ["top", "right"]: a.spines[s].set_visible(False)
    a.tick_params(colors=INK2, labelsize=8)
fig.tight_layout()
out = ROOT / "results/figures"; out.mkdir(parents=True, exist_ok=True)
fig.savefig(out / "fig1_reproduction.pdf"); fig.savefig(out / "fig1_reproduction.png", dpi=200)
print(cnt)
