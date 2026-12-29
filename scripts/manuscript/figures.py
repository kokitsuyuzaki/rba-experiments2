"""Manuscript v2 figures (Figs 1-4) in English and Japanese from the same plot data.
Usage: python scripts/manuscript/figures.py OUTDIR   -> OUTDIR/{en,ja}/fig{1..4}.{png,pdf}; plot data -> results/plot_data/ms_fig*.tsv
All numbers are read from results/tables or results/plot_data; nothing is typed by hand.
Drawn at the A4 text width (6.5 in), embedded 1:1; no text smaller than 7 pt. Studies are named by author or resource; colours are fixed per study.
The v1 (leakage) figure script is kept in manuscript/archive/v1_leakage_eed0a81/figures.py."""
import sys, pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"; PD = ROOT / "results/plot_data"
OUT = pathlib.Path(sys.argv[1]); font_manager.fontManager.addfont("/data/rba/fonts/NotoSansJP-Regular.otf")
W = 6.5
PAL = {"01": "#257de0", "02": "#f47230", "03": "#00a383", "04": "#f2a600", "05": "#d6559a", "06": "#008a17", "07": "#6a4ce2", "08": "#ec4647"}
INK, INK2, GRID = "#191919", "#555555", "#d0d0d0"
FS, FT = 7.5, 8.5
STUDY = {"01": ("Zhu benchmark", "Zhuのベンチマーク"), "02": ("CollecTRI study", "CollecTRI研究"), "03": ("Holland comparison", "Hollandの比較"),
         "04": ("metaTF study", "metaTF研究"), "05": ("TFActProfiler study", "TFActProfiler研究"), "06": ("ChEA3 study", "ChEA3研究"),
         "07": ("DoRothEA study", "DoRothEA研究"), "08": ("decoupleR study", "decoupleR研究")}
L = {
 "own": ("Own-mRNA baseline", "自身のmRNAによるベースライン"), "meth": ("Method or resource", "手法または資源"),
 "promoted": ("promoted by the study", "研究が優位と主張した手法・資源"), "other": ("other compared methods or resources", "比較された他の手法・資源"),
 "f2x": ("Method − own-mRNA baseline\n(study's main metric)", "手法 − 自身のmRNAによるベースライン\n（研究の主な指標）"),
 "pending": ("interval pending", "区間は計算中"),
 "f3a": ("Removing selection on the TF's own change", "TF自身の変化による選別を外す"), "f3b": ("Removing self-edges", "自己エッジを除く"),
 "sel": ("authors'\nselection", "原著の\n選別"), "nosel": ("selection\nremoved", "選別を\n外す"), "excl": ("excluded\nonly", "除外分\nのみ"),
 "withself": ("with\nself-edges", "自己エッジ\nあり"), "noself": ("without\nself-edges", "自己エッジ\nなし"),
 "f4a": ("metaTF: added network", "metaTF：追加ネットワーク"), "f4b": ("All fitting methods", "すべての学習型手法"),
 "f4c": ("TP53 knockdown", "TP53ノックダウン"),
 "comp": ("Perturbed-cell composition", "摂動細胞の構成比"),
 "gain": ("AUROC gain over prior only", "事前ネットワークのみに対するAUROCの上昇"), "rho": ("Spearman ρ with composition\n(> 0: larger gain at higher composition)", "構成比とのSpearman ρ\n（> 0：構成比が高いほど上昇が大きい）"),
 "infit": ("used in\nfitting", "学習に\n使用"), "outfit": ("not used\nin fitting", "学習に\n不使用"), "cauroc": ("Cell AUROC", "細胞AUROC"),
 "merge": ("metaTF,\nfitted on\n420 cells", "metaTF\n420細胞\nで学習"), "prior": ("prior\nnetwork\nonly", "事前\nネットワーク\nのみ"),
 "auroc": ("AUROC", "AUROC"),
}
def t(k, lang): return L[k][0 if lang == "en" else 1]
def st(p, lang): return STUDY[p][0 if lang == "en" else 1]
def style(lang):
    plt.rcParams.update({"font.family": ["DejaVu Sans"] if lang == "en" else ["Noto Sans JP", "DejaVu Sans"], "axes.unicode_minus": False,
                         "font.size": FS, "axes.edgecolor": INK2, "axes.labelcolor": INK2, "axes.labelsize": FS, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "xtick.color": INK2, "ytick.color": INK2, "legend.fontsize": 7, "pdf.fonttype": 42,
                         "axes.linewidth": 0.7, "lines.linewidth": 1.2})
def ptitle(ax, letter, txt): ax.set_title(f"$\\bf{{{letter}}}$  " + txt, loc="left", fontsize=FT, color=INK, pad=6)
def clean(ax):
    for s in ["top", "right"]: ax.spines[s].set_visible(False)
def save(fig, name, lang):
    d = OUT / lang; d.mkdir(parents=True, exist_ok=True)
    fig.savefig(d / f"{name}.png", dpi=300); fig.savefig(d / f"{name}.pdf"); plt.close(fig)
def mfmt(v, d=3): return (f"{v:+.{d}f}" if round(v, d) != 0 else f"{0:.{d}f}").replace("-", "−")

# ---------------- data ----------------
S = pd.read_csv(T / "selfmrna_summary.tsv", sep="\t", dtype={"paper_id": str})
B2 = pd.read_csv(T / "p02_selfmrna_boot.tsv", sep="\t") if (T / "p02_selfmrna_boot.tsv").exists() else None
P6 = pd.read_csv(T / "p06_selfmrna_summary_rows.tsv", sep="\t")

def sel(p, panel_re, metric_prefix):
    return S[(S.paper_id == p) & S.panel.str.contains(panel_re, regex=True) & S.metric.str.startswith(metric_prefix, na=False)]
F1 = [("01", "pairwise set", "mean cell AUROC", ("mean cell AUROC", "細胞AUROCの平均")),
      ("02", "authors_selection", "mcAUROC", ("median AUROC", "AUROCの中央値")),
      ("03", r"perturbseq_7|perturbseq_13|crispri$", "pooled AUROC", ("pooled AUROC", "プールしたAUROC")),
      ("05", "authors_selection", "calibrated AUPRC", ("AUPRC", "AUPRC")),
      ("07", "B1, level", "AUPRC (as_coded)", ("balanced AUPRC", "均衡化AUPRC")),
      ("08", "RNA benchmark", "AUROC", ("AUROC", "AUROC"))]
def f1rows():
    rows = []
    for p, pan, met, lab in F1:
        q = sel(p, pan, met)
        if p == "05": q = q[~q.method.str.contains("noself")]
        for _, r in q.iterrows():
            rows.append(dict(paper=p, panel=r.panel, metric=r.metric, method=r.method, primary=bool(r.primary), method_value=r.method_value, own_value=r.own_value))
    E8 = pd.read_csv(T / "p08_selfmrna.tsv", sep="\t"); own8 = E8.loc[E8.statistic == "ownmrna", "auroc"].item()
    rows = [r for r in rows if r["paper"] != "08"]
    for _, r in E8[E8.statistic != "ownmrna"].iterrows():
        rows.append(dict(paper="08", panel="RNA benchmark", metric="AUROC", method=r.statistic, primary=r.statistic in ("consensus", "mlm", "ulm"), method_value=r.auroc, own_value=own8))
    for r in rows:
        if r["paper"] == "03" and r["method"] == "D-AUCell" and r["panel"].endswith("crispri"): r["primary"] = True
        if r["paper"] == "07" and r["method"] == "DoRothEA B": r["primary"] = True
    for _, r in P6[P6.panel.str.startswith("CREEDS human 236")].iterrows():
        rows.append(dict(paper="06", panel=r.panel, metric=r.metric, method=r.method, primary=bool(r.primary), method_value=r.method_value, own_value=r.own_value))
    return pd.DataFrame(rows)
F1D = f1rows(); F1D.to_csv(PD / "ms_fig1_scatter.tsv", sep="\t", index=False)
F1LAB = dict((p, lab) for p, _, _, lab in F1); F1LAB["06"] = ("ROC AUC, recomputed", "ROC AUC（再計算）")

def fig1(lang):
    style(lang); papers = ["01", "02", "03", "05", "06", "07", "08"]
    fig, axs = plt.subplots(2, 4, figsize=(W, 3.9)); axs = axs.ravel()
    for i, p in enumerate(papers):
        ax = axs[i]; d = F1D[F1D.paper == p]
        lo = np.floor(min(d.method_value.min(), d.own_value.min(), 0.5) * 10) / 10; hi = 1.0
        ax.plot([lo, hi], [lo, hi], color=GRID, lw=0.8, zorder=0)
        o = d[~d.primary]; ax.scatter(o.own_value, o.method_value, s=14, facecolor="white", edgecolor=PAL[p], lw=0.9, zorder=2)
        o = d[d.primary]; ax.scatter(o.own_value, o.method_value, s=26, color=PAL[p], edgecolor="white", lw=0.6, zorder=3)
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal"); clean(ax)
        ax.set_title(st(p, lang) + "\n" + F1LAB[p][0 if lang == "en" else 1], fontsize=7, color=INK, pad=3)
        ax.locator_params(nbins=3)
    ax = axs[7]; ax.axis("off")
    h = [Line2D([], [], ls="", marker="o", ms=5, color=INK2, mec="white", label=t("promoted", lang)),
         Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec=INK2, label=t("other", lang)),
         Line2D([], [], color=GRID, lw=0.8, label="y = x")]
    ax.legend(handles=h, loc="center", frameon=False, fontsize=7)
    fig.supxlabel(t("own", lang), fontsize=FS, color=INK2); fig.supylabel(t("meth", lang), fontsize=FS, color=INK2)
    fig.tight_layout(w_pad=0.6, h_pad=0.8); save(fig, "fig1", lang)

def f2rows():
    rows = []
    def add(p, lab, d, lo, hi, n): rows.append(dict(paper=p, label_en=lab[0], label_ja=lab[1], diff=d, ci_lo=lo, ci_hi=hi, n=n))
    for _, x in S[(S.paper_id == "01") & (S.method == "metaTF")].iterrows():
        add("01", ("metaTF, pairwise", "metaTF（対ごと）") if "pairwise" in x.panel else ("metaTF, common set", "metaTF（共通集合）"), x["diff"], x.ci_lo, x.ci_hi, x.n_units)
    for net, lab in [("CollecTRI", "CollecTRI"), ("DoRothEA_ABC", "DoRothEA ABC")]:
        if B2 is not None:
            x = B2[(B2.net == net) & (B2.condition == "authors_selection") & (B2.method == "consensus") & (B2.metric == "pooled_auroc")].iloc[0]
            add("02", (lab, lab), x["diff"], x.ci_lo, x.ci_hi, x.n_experiments)
        else:
            x = S[(S.paper_id == "02") & (S.panel == f"KnockTF, {net}, authors_selection") & (S.metric == "mcAUROC")].iloc[0]
            add("02", (lab, lab), x["diff"], np.nan, np.nan, x.n_units)
    for pan, lab in [("crispri$", ("DoRothEA, CRISPRi", "DoRothEA（CRISPRi）")), ("perturbseq_7", ("DoRothEA, Perturb-seq d7", "DoRothEA（Perturb-seq 7日目）")),
                     ("perturbseq_13", ("DoRothEA, Perturb-seq d13", "DoRothEA（Perturb-seq 13日目）"))]:
        x = S[(S.paper_id == "03") & S.panel.str.contains(pan) & (S.method == "DoRothEA")].iloc[0]; add("03", lab, x["diff"], x.ci_lo, x.ci_hi, x.n_units)
    P4 = pd.read_csv(T / "p04_own_mrna_vs_methods.tsv", sep="\t").set_index(["cell_set", "method"])
    for m, lab in [("metaTF_reported", ("metaTF, published values*", "metaTF（公表値）*")), ("DoRothEA_reproduced", ("DoRothEA, recomputed", "DoRothEA（再計算）"))]:
        x = P4.loc[("primary", m)]; add("04", lab, x.mean_diff, x.diff_lo, x.diff_hi, x.n_tfs)
    for cl in ["RPE1", "K562"]:
        x = S[(S.paper_id == "05") & (S.panel == f"KD benchmark, {cl}, authors_selection") & (S.method == "TFActProfiler + ulm") & S.metric.str.startswith("calibrated AUPRC")].iloc[0]
        add("05", (f"TFActProfiler, {cl}", f"TFActProfiler（{cl}）"), x["diff"], x.ci_lo, x.ci_hi, x.n_units)
    for pan, lab in [("TFpertGEOupdn 946", ("MeanRank, gene-set baseline", "MeanRank（遺伝子セット）")), ("CREEDS human 236", ("MeanRank, recomputed baseline", "MeanRank（再計算）"))]:
        x = P6[P6.panel.str.startswith(pan) & (P6.method == "MeanRank")].iloc[0]; add("06", lab, x["diff"], x.ci_lo, x.ci_hi, x.n_units)
    for lev in ["A", "B"]:
        x = S[(S.paper_id == "07") & (S.panel == f"B1, level {lev}") & (S.metric == "AUPRC (as_coded)")].iloc[0]
        add("07", (f"DoRothEA level {lev}", f"DoRothEA 信頼度{lev}"), x["diff"], x.ci_lo, x.ci_hi, x.n_units)
    for m in ["consensus", "mlm", "ulm"]:
        x = S[(S.paper_id == "08") & (S.method == m)].iloc[0]; add("08", (m, m), x["diff"], x.ci_lo, x.ci_hi, x.n_units)
    return pd.DataFrame(rows)
F2D = f2rows(); F2D.to_csv(PD / "ms_fig2_forest.tsv", sep="\t", index=False)

def fig2(lang):
    style(lang); d = F2D.iloc[::-1].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(W, 4.2)); ax.axvline(0, color=INK2, lw=0.8)
    for i, r in d.iterrows():
        c = PAL[r.paper]
        if np.isfinite(r.ci_lo): ax.plot([r.ci_lo, r.ci_hi], [i, i], color=c, lw=1.6, solid_capstyle="round")
        ax.scatter([r["diff"]], [i], s=22, color=c, edgecolor="white", lw=0.6, zorder=3)
        txt = mfmt(r["diff"]) + (f"  [{mfmt(r.ci_lo)}, {mfmt(r.ci_hi)}]" if np.isfinite(r.ci_lo) else "  (" + t("pending", lang) + ")")
        ax.annotate(txt, xy=(1.02, i), xycoords=("axes fraction", "data"), va="center", fontsize=7, color=INK)
    ax.set_xlabel(t("f2x", lang))
    ax.set_yticks(range(len(d))); ax.set_yticklabels([r.label_en if lang == "en" else r.label_ja for _, r in d.iterrows()], fontsize=7)
    for p in d.paper.unique():
        ii = d.index[d.paper == p]
        ax.annotate(st(p, lang), xy=(0, float(np.mean(ii))), xycoords=("axes fraction", "data"), xytext=(-112, 0), textcoords="offset points", ha="right", va="center", fontsize=7, color=PAL[p], fontweight="bold")
    ax.set_xlim(-0.5, 0.4); ax.set_xticks([-0.4, -0.2, 0, 0.2, 0.4]); clean(ax); ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0); ax.set_ylim(-0.7, len(d) - 0.3)
    fig.subplots_adjust(left=0.43, right=0.76, top=0.98, bottom=0.14); save(fig, "fig2", lang)

def f3rows():
    rows = []
    r = pd.read_csv("/data/rba2/runs/r02_selfmrna_v1/selfmrna_summary.tsv", sep="\t"); r = r[r.net == "CollecTRI"].set_index("condition")
    for c, k in [("authors_selection", "sel"), ("selection_removed", "nosel"), ("excluded_only", "excl")]:
        rows.append(dict(panel="a", paper="02", group="CollecTRI", cond=k, method=r.loc[c, "consensus_mcauroc"], own=r.loc[c, "ownmrna_mcauroc"]))
    for pan, k in [("crispri$", "sel"), ("crispri_noQC", "nosel")]:
        x = S[(S.paper_id == "03") & S.panel.str.contains(pan) & (S.method == "DoRothEA")].iloc[0]
        rows.append(dict(panel="a", paper="03", group="DoRothEA, CRISPRi", cond=k, method=x.method_value, own=x.own_value))
    for c, k in [("authors_selection", "sel"), ("selection_removed", "nosel")]:
        x = S[(S.paper_id == "05") & (S.panel == f"KD benchmark, RPE1, {c}") & (S.method == "TFActProfiler + ulm") & (S.metric == "pooled AUROC")].iloc[0]
        rows.append(dict(panel="a", paper="05", group="TFActProfiler, RPE1", cond=k, method=x.method_value, own=x.own_value))
    for cl in ["RPE1", "K562"]:
        for net in ["TFActProfiler", "CollecTRI"]:
            for k, suf in [("withself", ""), ("noself", "_noself")]:
                x = S[(S.paper_id == "05") & (S.panel == f"KD benchmark, {cl}, authors_selection") & (S.method == f"{net}{suf} + ulm") & (S.metric == "pooled AUROC")].iloc[0]
                rows.append(dict(panel="b", paper="05", group=f"{net}, {cl}", cond=k, method=x.method_value, own=x.own_value))
    return pd.DataFrame(rows)
F3D = f3rows(); F3D.to_csv(PD / "ms_fig3_selection_selfedge.tsv", sep="\t", index=False)

def fig3(lang):
    style(lang); fig, axs = plt.subplots(1, 2, figsize=(W, 3.0), gridspec_kw=dict(width_ratios=[1.3, 1]))
    ax = axs[0]; d = F3D[F3D.panel == "a"]; xs = {"sel": 0, "nosel": 1, "excl": 2}
    for g, q in d.groupby("group", sort=False):
        p = q.paper.iloc[0]; x = [xs[c] for c in q.cond]
        ax.plot(x, q.method, color=PAL[p], marker="o", ms=4, lw=1.2); ax.plot(x, q.own, color=PAL[p], marker="o", ms=4, mfc="white", lw=1.2, ls="--")
    lab = d.groupby("group", sort=False).apply(lambda q: (q.paper.iloc[0], q.method.iloc[0]))
    for g, (p, yv) in lab.items(): ax.text(-0.12, yv, g, fontsize=7, color=PAL[p], va="center", ha="right")
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels([t("sel", lang), t("nosel", lang), t("excl", lang)], fontsize=7); ax.set_xlim(-1.4, 2.3)
    ax.set_ylim(0.5, 1.0); ax.set_ylabel(t("auroc", lang)); clean(ax); ptitle(ax, "a", t("f3a", lang))
    h = [Line2D([], [], color=INK2, marker="o", ms=4, label=t("meth", lang)), Line2D([], [], color=INK2, marker="o", ms=4, mfc="white", ls="--", label=t("own", lang))]
    ax.legend(handles=h, loc="lower right", frameon=False, fontsize=7)
    ax = axs[1]; d = F3D[F3D.panel == "b"]
    own = d.groupby("group").own.first(); ax.axhspan(own.min(), own.max(), color="#eeeeee", zorder=0)
    ax.text(0.5, (own.min() + own.max()) / 2, t("own", lang), ha="center", va="center", fontsize=7, color=INK2)
    gl = list(d.groupby("group", sort=False)); ends = [q.method.iloc[-1] for _, q in gl]
    o = np.argsort(ends); yl = np.array(ends, float); last = -np.inf
    for i in o: yl[i] = max(yl[i], last + 0.025); last = yl[i]
    for (g, q), yy in zip(gl, yl):
        c = PAL["05"] if g.startswith("TFAct") else INK2; ls = "-" if "RPE1" in g else ":"
        ax.plot([0, 1], q.method, color=c, marker="o", ms=4, ls=ls); ax.text(1.06, yy, g, fontsize=7, color=c, va="center")
    ax.set_xticks([0, 1]); ax.set_xticklabels([t("withself", lang), t("noself", lang)], fontsize=7); ax.set_xlim(-0.2, 2.1); ax.set_ylim(0.5, 1.0)
    ax.set_ylabel(t("auroc", lang)); clean(ax); ptitle(ax, "b", t("f3b", lang))
    fig.tight_layout(w_pad=1.5); save(fig, "fig3", lang)

CP = pd.read_csv(PD / "p01_composition_points.tsv", sep="\t"); CV = pd.read_csv(T / "p01_composition_v2.tsv", sep="\t")
O = pd.read_csv(T / "p01_overlap_swap.tsv", sep="\t")
def fig4(lang):
    style(lang); fig = plt.figure(figsize=(W, 2.9))
    ax = fig.add_axes([0.08, 0.2, 0.25, 0.62]); d = CP.dropna(subset=["metaTF_Merge-metaTF_Prior"])
    ax.axhline(0, color=GRID, lw=0.8); ax.scatter(d.composition, d["metaTF_Merge-metaTF_Prior"], s=9, color=PAL["01"], alpha=0.7, edgecolor="none")
    ax.set_xscale("log"); ax.set_xlabel(t("comp", lang)); ax.set_ylabel(t("gain", lang)); clean(ax); ax.set_title(f"$\\bf{{a}}$  " + t("f4a", lang), loc="left", fontsize=FT, color=INK, pad=14)
    r = CV[(CV.kind == "gain_vs_no_fit") & (CV.method == "metaTF_Merge") & (CV.control == "metaTF_Prior")].iloc[0]
    ax.text(0.0, 1.02, f"ρ = {mfmt(r.spearman_rho, 2)} [{mfmt(r.ci_gse_lo, 2)}, {mfmt(r.ci_gse_hi, 2)}], n = {int(r.n_perturbations)}", transform=ax.transAxes, va="bottom", fontsize=7, color=INK)
    d[["perturbation", "gse", "composition", "metaTF_Merge-metaTF_Prior"]].to_csv(PD / "ms_fig4a_composition.tsv", sep="\t", index=False)
    ax = fig.add_axes([0.50, 0.2, 0.2, 0.62]); g = CV[CV.kind == "gain_vs_no_fit"].copy()
    g["lab"] = g.method.str.replace("_CollecTRI", "").str.replace("metaTF_Merge", "metaTF") + " − " + g.control.str.replace("_CollecTRI", "").str.replace("metaTF_Prior", "prior")
    g = g.sort_values("spearman_rho").reset_index(drop=True); g.to_csv(PD / "ms_fig4b_rho.tsv", sep="\t", index=False)
    ax.axvline(0, color=INK2, lw=0.8)
    for i, r in g.iterrows():
        ax.plot([r.ci_gse_lo, r.ci_gse_hi], [i, i], color=PAL["01"], lw=1.4); ax.scatter([r.spearman_rho], [i], s=16, color=PAL["01"], edgecolor="white", zorder=3)
    ax.set_yticks(range(len(g))); ax.set_yticklabels(g.lab, fontsize=7); ax.set_xlabel(t("rho", lang)); ax.set_xlim(-0.8, 0.8); clean(ax); ptitle(ax, "b", t("f4b", lang))
    ax = fig.add_axes([0.79, 0.2, 0.09, 0.62])
    def v(m, s): return O[(O.analysis == "rand1_in_vs_out") & (O.model == m) & (O.eval_subset == s)].auroc.item()
    rows = []
    for m, c, k in [("merge_rand1", PAL["04"], "merge"), ("prior", INK2, "prior")]:
        a, b = v(m, "rand1_in_fit"), v(m, "rand1_out_of_fit"); rows.append(dict(model=m, in_fit=a, out_of_fit=b))
        ax.plot([0, 1], [a, b], color=c, marker="o", ms=4); ax.text(1.12, b, t(k, lang), fontsize=7, color=c, va="center")
    pd.DataFrame(rows).to_csv(PD / "ms_fig4c_dox.tsv", sep="\t", index=False)
    ax.set_xticks([0, 1]); ax.set_xticklabels([t("infit", lang), t("outfit", lang)], fontsize=7); ax.set_xlim(-0.25, 1.0); ax.set_ylim(0.7, 1.0)
    ax.set_ylabel(t("cauroc", lang)); clean(ax); ptitle(ax, "c", t("f4c", lang))
    save(fig, "fig4", lang)

# ---------------- Fig 5: round 4, further published benchmarks ----------------
F5 = pd.read_csv(PD / "ms_fig5_r4.tsv", sep="\t")
F5C = {"TIGER (Chen 2024)": ("#257de0", "o", "TIGER"), "Cell-line regulons (Minaeva 2025)": ("#f47230", "o", "Cell-line regulons"),
       "VIPER (Alvarez 2016)": ("#00a383", "o", "VIPER"), "GEDI (Madrigal 2024)": ("#d6559a", "o", "GEDI"),
       "RegEnrich (Tao 2022)": ("#6a4ce2", "s", "RegEnrich"), "Ma & Brent 2021 (yeast)": ("#008a17", "o", "Yeast networks"),
       "Lu 2024": ("#ec4647", "o", "Lu benchmark"), "TRAPT (Zhang 2025)": ("#f2a600", "D", "TRAPT")}
F5JA = {"TIGER": "TIGER", "Cell-line regulons": "細胞株別レギュロン", "VIPER": "VIPER", "GEDI": "GEDI", "RegEnrich": "RegEnrich",
        "Yeast networks": "酵母のネットワーク", "Lu benchmark": "Lu のベンチマーク", "TRAPT": "TRAPT"}
F5P = [  # (letter, filter, title en, title ja, axis en, axis ja, log, rank-like)
 ("a", lambda d: d.label.str.startswith("M2Kb"), "Regulons, MC-AUPRC", "レギュロン、MC-AUPRC", "MC-AUPRC", "MC-AUPRC", False, False),
 ("b", lambda d: d.label.str.startswith("GEDI"), "GEDI, cell AUROC", "GEDI、細胞AUROC", "AUROC", "AUROC", False, False),
 ("c", lambda d: d.label.str.startswith("TIGER"), "TIGER, mean rank", "TIGER、平均順位", "mean rank (1 = best)", "平均順位（1 が最良）", False, True),
 ("d", lambda d: d.label.str.startswith(("VIPER", "RegEnrich")), "VIPER, RegEnrich, rank", "VIPER・RegEnrich、順位", "rank (1 = best)", "順位（1 が最良）", True, True),
 ("e", lambda d: d.group == "nonhuman", "Yeast, percentile", "酵母、パーセンタイル", "rank percentile (100 = best)", "順位のパーセンタイル（100 が最良）", False, False),
 ("f", lambda d: d.group == "different_input", "Gene-set input, MRR", "遺伝子集合入力、MRR", "MRR (Lu: MRR@100)", "MRR（Lu：MRR@100）", False, False)]
F5L = {"en": ("Own-mRNA baseline", "Method promoted by the study", "points above the line: method better", "points below the line: method better"),
       "ja": ("自身のmRNAによるベースライン", "研究が優位と主張した手法", "線より上：手法のほうが良い", "線より下：手法のほうが良い")}
def f5tag(r, lang):
    l = r.label
    if l.startswith(("M2Kb", "TIGER")): return l.split(", ")[1]
    if l.startswith("GEDI"): return ("batch 1→2" if lang == "en" else "バッチ1→2") if "11a" in str(r.figure_panel) else ("batch 2→1" if lang == "en" else "バッチ2→1")
    if l.startswith("DE-PC"): return ("deletion" if lang == "en" else "欠失") if "deletion" in l else ("induction" if lang == "en" else "誘導")
    if r.group == "different_input": return l.split(" (")[0]
    return ""
def fig5(lang):
    style(lang); fig, axs = plt.subplots(2, 3, figsize=(7.2, 5.2)); E = lang == "en"
    for ax, (let, flt, te, tj, ae, aj, lg, rk) in zip(axs.flat, F5P):
        d = F5[flt(F5) & F5.own_value.notna() & F5.method_value.notna()].copy()
        x, y = d.own_value.values, d.method_value.values
        lo, hi = min(x.min(), y.min()), max(x.max(), y.max())
        if lg: lo, hi = 0.7, hi * 1.5
        else: pad = (hi - lo) * 0.15 + 1e-9; lo, hi = lo - pad, hi + pad
        ax.plot([lo, hi], [lo, hi], color=GRID, lw=0.9, zorder=0)
        seen = {}
        for _, r in d.iterrows():
            c, mk, _n = F5C[r.paper_short]; xx, yy = r.own_value, r.method_value
            k = (round(xx, 3), round(yy, 3)); n = seen.get(k, 0); seen[k] = n + 1
            if lg and n: xx, yy = xx * (1 + 0.09 * n), yy * (1 + 0.09 * n)
            ax.scatter(xx, yy, s=24, marker=mk, facecolor=c if n == 0 else "white", edgecolor=c, lw=1.0, zorder=3)
            tg = f5tag(r, lang)
            OFF = {"batch 2→1": (5, -8), "バッチ2→1": (5, -8), "ChIP-Atlas": (-30, -10), "Lisa": (4, -10), "BART": (4, 4), "MCF7": (-24, -9)}
            if tg: ax.annotate(tg, (xx, yy), xytext=OFF.get(tg, (4, 3)), textcoords="offset points", fontsize=5.5, color=INK2)
        if lg: ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal", adjustable="box"); clean(ax)
        ptitle(ax, let, te if E else tj); ax.set_xlabel(ae if E else aj, fontsize=7); ax.set_ylabel(ae if E else aj, fontsize=7)
        fx = [(ax.transAxes.inverted().transform(ax.transData.transform((u, v)))) for u, v in zip(x, y)]
        corners = [(0.03, 0.97, "left", "top"), (0.97, 0.03, "right", "bottom"), (0.03, 0.03, "left", "bottom"), (0.97, 0.97, "right", "top")]
        def busy(cx, cy): return sum(1 for u, v in fx if abs(u - cx) < 0.55 and abs(v - cy) < 0.22)
        cx, cy, ha, va = min(corners, key=lambda c: busy(c[0], c[1]))
        ax.text(cx, cy, F5L[lang][3] if rk else F5L[lang][2], transform=ax.transAxes, fontsize=6, color=INK2, ha=ha, va=va)
    h = [plt.Line2D([], [], marker=mk, ls="", color=c, label=(n if E else F5JA[n])) for c, mk, n in F5C.values()]
    fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=6.5, bbox_to_anchor=(0.5, 0.0))
    fig.supxlabel(F5L[lang][0], fontsize=FS, color=INK2, y=0.085); fig.supylabel(F5L[lang][1], fontsize=FS, color=INK2)
    fig.tight_layout(rect=(0.02, 0.1, 1, 1), w_pad=1.2, h_pad=1.0); save(fig, "fig5", lang)

for lang in ["en", "ja"]:
    fig1(lang); fig2(lang); fig3(lang); fig4(lang); fig5(lang)
print("figures written to", OUT)
