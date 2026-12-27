"""Figure 4 (H3): shrinkage of the all-method intersection and its effect on rankings.
a: 01, number of perturbations scorable by every method in a k-method subset (min/median/max over subsets).
b: 01, mean cell AUROC per method on its own coverage vs on the 8-method common set (slope chart; rank labels).
c: retained fraction of evaluation units in the common set across papers (01, 02, 03).
Writes results/figures/fig4_intersection.{pdf,png} and results/plot_data/fig4_*.tsv"""
import json, pathlib, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"; PD = ROOT / "results/plot_data"
INK, INK2 = "#191919", "#666666"; C1 = "#257de0"
K = pd.read_csv(PD / "p01_k_vs_common.tsv", sep="\t")
C = pd.read_csv(T / "p01_common_set_claims.tsv", sep="\t").query("metric == 'auroc_mean'")
cs = json.load(open(T / "p02_common_set.json"))
F = pd.DataFrame([
    dict(paper="01", setting="8 methods (perturbations)", full=174, common=43),
    dict(paper="02", setting="CollecTRI ∩ ABC (experiments)", full=279, common=cs.get("n_common_exp", 210)),
    dict(paper="03", setting="Perturb-seq (TFs)", full=10, common=5),
    dict(paper="03", setting="CRISPRi (TFs)", full=48, common=17)])
F["fraction"] = F.common / F.full
F.to_csv(PD / "fig4_common_fraction.tsv", sep="\t", index=False)
fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.2), gridspec_kw=dict(width_ratios=[1, 1.1, 1.1]))
ax = axes[0]
ax.fill_between(K.k, K["min"], K["max"], color=C1, alpha=0.18, lw=0)
ax.plot(K.k, K["median"], color=C1, lw=2, marker="o", ms=4)
ax.set_xlabel("Number of methods required to score", color=INK2); ax.set_ylabel("Scorable perturbations (of 174)", color=INK2)
ax.set_title("a  01: intersection shrinks with k", loc="left", fontsize=10, color=INK)
ax.text(8, 43 + 6, "43", ha="center", fontsize=8, color=INK2)
ax = axes[1]
for r in C.method.unique():
    a = C[(C.method == r) & (C.set == "own_coverage")].iloc[0]; b = C[(C.method == r) & (C.set == "common_8")].iloc[0]
    ax.plot([0, 1], [a.value, b.value], color="#9c9c9c", lw=1.2)
    ax.plot([0, 1], [a.value, b.value], "o", color=C1 if r in ("metaTF", "pySCENIC") else "#666666", ms=5)
    ax.text(-0.04, a.value, f"{r} ({int(a['rank'])})", ha="right", va="center", fontsize=7, color=INK2)
    ax.text(1.04, b.value, f"({int(b['rank'])}) n=43", ha="left", va="center", fontsize=6.5, color=INK2)
ax.set_xticks([0, 1]); ax.set_xticklabels(["own\ncoverage", "common\n8-method set"], color=INK2); ax.set_xlim(-0.75, 1.5)
ax.yaxis.tick_right(); ax.yaxis.set_label_position("right"); ax.spines["left"].set_visible(False)
ax.set_ylabel("Mean cell AUROC", color=INK2); ax.set_title("b  01: ranking on own vs common set", loc="left", fontsize=10, color=INK)
ax = axes[2]
y = range(len(F)); ax.barh(list(y), F.fraction, color=C1, height=0.55)
for i, r in enumerate(F.itertuples()): ax.text(r.fraction + 0.02, i, f"{r.common}/{r.full}", va="center", fontsize=8, color=INK2)
ax.set_yticks(list(y)); ax.set_yticklabels([f"{p}  {s}" for p, s in zip(F.paper, F.setting)], fontsize=7, color=INK2); ax.invert_yaxis()
ax.set_xlim(0, 1.15); ax.set_xlabel("Fraction retained in common set", color=INK2)
ax.set_title("c  Common-set retention", loc="left", fontsize=10, color=INK)
for a in axes:
    for s in ["top"] + (["right"] if a is not axes[1] else []): a.spines[s].set_visible(False)
    a.tick_params(colors=INK2, labelsize=7.5)
fig.tight_layout(); out = ROOT / "results/figures"
fig.savefig(out / "fig4_intersection.pdf"); fig.savefig(out / "fig4_intersection.png", dpi=200)
