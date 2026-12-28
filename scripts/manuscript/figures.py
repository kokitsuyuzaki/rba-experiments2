"""Manuscript figures in English and Japanese from the same plot data.
Usage: python scripts/manuscript/figures.py OUTDIR   (writes OUTDIR/{en,ja}/fig{1..5}.{png,pdf}; plot data -> results/plot_data/ms_fig*.tsv)
All numbers are read from results/tables; nothing is typed by hand. Paper colours are fixed slots (never re-assigned)."""
import sys, pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"; PD = ROOT / "results/plot_data"
OUT = pathlib.Path(sys.argv[1]); font_manager.fontManager.addfont("/data/rba/fonts/NotoSansJP-Regular.otf")
PAL = {"01": "#257de0", "02": "#f47230", "03": "#00b894", "04": "#f2a600", "05": "#ee7fac", "06": "#008a17", "07": "#6a4ce2", "08": "#ec4647"}
INK, INK2, GRID = "#191919", "#666666", "#d0d0d0"
L = {  # label dictionary: key -> (en, ja)
 "f1a": ("a  Reported vs reproduced values", "a  原著の報告値と再現値"), "rep": ("Reported in original paper", "原著の報告値"),
 "ours": ("This study", "本研究"), "f1b": ("b  Agreement with reported values", "b  報告値との一致"),
 "nrep": ("Number of reproduced values", "再現した値の数"), "paper": ("Study", "研究"),
 "match": ("within tolerance", "許容差内"), "within_2x_tol": ("within 2× tolerance", "許容差の2倍以内"), "mismatch": ("outside", "許容差外"),
 "reaggregated_author_output": ("re-aggregated author output", "著者出力の再集計"), "patched_official_rerun": ("official code, minimal patch", "公式コード（最小修正）"),
 "official_rerun": ("official code rerun", "公式コード再実行"), "independent_reimpl": ("independent re-implementation", "独立再実装"),
 "f2a": ("a  01: own scorable set", "a  01: 各手法の採点可能集合"), "f2b": ("b  01: 8-method common set", "b  01: 8手法の共通集合"),
 "f2c": ("c  01: metaTF Prior vs Merge", "c  01: metaTF の Prior と Merge"), "f2d": ("d  03: Fig. 3a datasets", "d  03: 図3aの3データセット"),
 "cfit": ("Network fitted on evaluation cells (route C)", "評価細胞でネットワークを推定（経路C）"),
 "no": ("no", "なし"), "yes": ("yes", "あり"), "mauroc": ("Mean cell AUROC", "細胞AUROCの平均"), "pauroc": ("Pooled AUROC", "プールしたAUROC"),
 "prior": ("metaTF_Prior AUROC (prior network only)", "metaTF_Prior のAUROC（事前ネットワークのみ）"),
 "merge": ("metaTF_Merge AUROC (prior + network fitted on evaluation cells)", "metaTF_Merge のAUROC（事前＋評価細胞で推定）"),
 "rho": ("Spearman ρ = {r:+.3f}\n(descriptive; unexposed n = 1)", "Spearman ρ = {r:+.3f}\n（記述値; 非利用群は1手法）"),
 "pairs": ("{n} perturbations, {k} with Merge higher", "{n} 摂動中 {k} 件で Merge が高い"),
 "d7": ("Perturb-seq d7", "Perturb-seq 7日目"), "d13": ("Perturb-seq d13", "Perturb-seq 13日目"), "cri": ("CRISPRi", "CRISPRi"),
 "f3x": ("Δ = original − intervention (positive: performance depended on the removed information)", "Δ = 原条件 − 介入後（正: 除いた情報に性能が依存）"),
 "f4a": ("a  01: intersection shrinks with k", "a  01: 手法数 k とともに共通集合が縮む"),
 "f4ax": ("Number of methods required to score", "採点を要求する手法の数"), "f4ay": ("Scorable perturbations (of 174)", "採点可能な摂動数（174中）"),
 "f4b": ("b  01: ranking on own vs common set", "b  01: 採点可能集合と共通集合での順位"),
 "own": ("own\nscorable set", "各手法の\n採点可能集合"), "common": ("8-method\ncommon set", "8手法の\n共通集合"),
 "f4c": ("c  Retention in the common set", "c  共通集合に残る割合"), "f4cx": ("Fraction retained", "残存割合"),
 "s01": ("01  8 methods (perturbations)", "01  8手法（摂動）"), "s02": ("02  CollecTRI ∩ DoRothEA ABC (experiments)", "02  CollecTRI ∩ DoRothEA ABC（実験）"),
 "s03a": ("03  Perturb-seq (TFs)", "03  Perturb-seq（TF）"), "s03b": ("03  CRISPRi (TFs)", "03  CRISPRi（TF）"),
 "f5a": ("a  01: method − TF own mRNA", "a  01: 手法 − TF自身のmRNA"), "f5ax": ("Difference in mean cell AUROC", "細胞AUROC平均の差"),
 "f5b": ("b  Removing self-edges", "b  自己エッジの除去"), "f5bx": ("AUROC with − without self-edges", "AUROC（自己エッジあり − なし）"),
 "f5c": ("c  01 metaTF: fitting cells", "c  01 metaTF: 推定に使う細胞"),
 "f5cy": ("Cell AUROC (TP53, Dox)", "細胞AUROC（TP53, Dox）"),
 "all": ("all cells\n(official)", "全細胞\n（公式）"), "ctrl": ("control\ncells only", "対照細胞\nのみ"), "rand1": ("random\n(same n)", "同数の\n無作為細胞"),
 "single": ("one dataset, one random draw", "1データセット・無作為抽出1回"),
 "added": ("added in this study", "本研究で追加"), "author": ("author output", "著者出力"),
 "sc01": ("01 single cells", "01 単一細胞"), "kd05": ("05 KD pseudobulk", "05 KD疑似バルク"),
}
MET = {"p01_auroc": "cell AUROC", "AUROC (ulm)": "AUROC", "balanced AUPRC": "balanced AUPRC", "mean scaled rank": "scaled rank", "cell AUROC": "cell AUROC"}
def t(k, lang): return L[k][0 if lang == "en" else 1]
def style(lang):
    plt.rcParams.update({"font.family": ["DejaVu Sans"] if lang == "en" else ["Noto Sans JP"], "axes.unicode_minus": lang == "en",
                         "font.size": 8, "axes.edgecolor": INK2, "pdf.fonttype": 42})
def finish(fig, axes, name, lang):
    for a in np.atleast_1d(axes).ravel():
        for s in ["top", "right"]: a.spines[s].set_visible(False)
        a.tick_params(colors=INK2, labelsize=7.5)
    fig.tight_layout(); d = OUT / lang; d.mkdir(parents=True, exist_ok=True)
    fig.savefig(d / f"{name}.png", dpi=220); fig.savefig(d / f"{name}.pdf"); plt.close(fig)
def repel(ys, gap):
    """label y positions: keep order, enforce a minimum gap (data units)"""
    o = np.argsort(ys); out = np.array(ys, float).copy(); last = -np.inf
    for i in o:
        out[i] = max(out[i], last + gap); last = out[i]
    return out
pid = lambda p: f"{int(p):02d}" if not isinstance(p, str) else p

# ---------- data ----------
R1 = pd.read_csv(T / "reproduction.tsv", sep="\t", dtype={"paper_id": str}).dropna(subset=["reported", "ours"])
R1 = R1[R1.reported.between(0, 1) & R1.ours.between(0, 1)].copy(); R1["pid"] = R1.paper_id.map(pid)
R1.to_csv(PD / "ms_fig1_reproduction.tsv", sep="\t", index=False)
EP = pd.read_csv(T / "exposure_performance.tsv", sep="\t", dtype={"paper_id": str}); EP = EP[EP.route == "C"]
EP.to_csv(PD / "ms_fig2_exposure_performance.tsv", sep="\t", index=False)
ET = pd.read_csv(T / "exposure_performance_tests.tsv", sep="\t", dtype={"paper_id": str})
PM = pd.read_csv(PD / "p01_prior_vs_merge_pairs.tsv", sep="\t"); PMs = pd.read_csv(T / "p01_prior_vs_merge.tsv", sep="\t").iloc[0]
PA = pd.read_csv(T / "paired.tsv", sep="\t", dtype={"paper_id": str})
F3 = [  # (row id, paper, selector on intervention text, metric filter, en label, ja label)
 ("02A", "02", "A removal (edges", None, "CollecTRI: drop edges cited only by evaluation studies", "CollecTRI: 評価研究のみが根拠の辺を除去"),
 ("02S", "02", "selection: sign rule", None, "CollecTRI sign rule: published − chosen (held-out half)", "CollecTRI 符号規則: 公表規則 − 他半分で選んだ規則（保留半分）"),
 ("07S", "07", "selection: best regulon design on held-in half vs published level A, held-out half (as_coded)", None, "DoRothEA: level A − chosen design (held-out half)", "DoRothEA: 信頼度A − 他半分で選んだ設計（保留半分）"),
 ("07O", "07", "selection optimism: chosen design, held-in minus held-out (as_coded)", None, "DoRothEA: chosen design, selection − held-out half", "DoRothEA: 選んだ設計の選択半分 − 保留半分"),
 ("01E", "01", "remove TF self-edge", None, "01 CollecTRI + ULM: remove TF self-edge", "01 CollecTRI + ULM: TFの自己エッジを除去"),
 ("01C", "01", "C restriction", "p01_auroc", "01 metaTF Merge, Dox TP53: control cells only", "01 metaTF Merge, Dox TP53: 対照細胞のみで推定"),
 ("01R", "01", "sample-size control", "p01_auroc", "01 metaTF Merge, Dox TP53: random cells (same n)", "01 metaTF Merge, Dox TP53: 同数の無作為細胞で推定"),
]
rows = []
for rid, p, sel, met, en, ja in F3:
    r = PA[(PA.paper_id == p) & PA.intervention.str.contains(sel, regex=False)]
    if met: r = r[r.metric == met]
    r = r.iloc[0]; rows.append(dict(row_id=rid, paper_id=p, label_en=en, label_ja=ja, metric=r.metric, n=r.n, unit=r.unit, delta=r.delta,
                                    ci_lo=r.ci_lo, ci_hi=r.ci_hi, ci_unit=r.ci_unit, null_lo=r.get("null_lo", np.nan), null_hi=r.get("null_hi", np.nan)))
F3 = pd.DataFrame(rows); F3.to_csv(PD / "ms_fig3_interventions.tsv", sep="\t", index=False)
K = pd.read_csv(PD / "p01_k_vs_common.tsv", sep="\t"); C4 = pd.read_csv(T / "p01_common_set_claims.tsv", sep="\t").query("metric == 'auroc_mean'")
F4 = pd.read_csv(PD / "fig4_common_fraction.tsv", sep="\t", dtype={"paper": str}); F4["key"] = ["s01", "s02", "s03a", "s03b"]
B5 = pd.read_csv(T / "p01_own_mrna_baseline.tsv", sep="\t")
P5 = pd.read_csv(T / "p05_on_p01.tsv", sep="\t")
A5 = pd.concat([B5[["method", "n", "diff", "ci_lo", "ci_hi"]].assign(source="author"),
                P5[P5.comparator == "tf_own_mrna"].assign(method=lambda d: d.arm.map({"ulm_tfactprofiler_all": "ULM + TFActProfiler (05)", "ulm_collectri": "ULM + CollecTRI"}))[["method", "n", "diff", "ci_lo", "ci_hi"]].assign(source="added")]
               ).sort_values("diff").reset_index(drop=True)
A5.to_csv(PD / "ms_fig5a_own_mrna.tsv", sep="\t", index=False)
SE = []
for r in P5[P5.comparator == "ulm_tfactprofiler_all_no_self"].itertuples():
    SE.append(dict(eval_data="sc01", network="TFActProfiler", network_paper="05", metric="mean cell AUROC", n=r.n, diff=r.diff, ci_lo=r.ci_lo, ci_hi=r.ci_hi, resampling="dataset (16)"))
pe = PA[PA.intervention.str.contains("remove TF self-edge")].iloc[0]
SE.append(dict(eval_data="sc01", network="CollecTRI", network_paper="02", metric="mean cell AUROC", n=pe.n, diff=pe.delta, ci_lo=pe.ci_lo, ci_hi=pe.ci_hi, resampling="study"))
KB = pd.read_csv(T / "p05_kd_bench_bootstrap.tsv", sep="\t")
for r in KB[KB.arm.isin(["TFActProfiler", "CollecTRI"]) & KB.comparator.str.endswith("_noself")].itertuples():
    SE.append(dict(eval_data="kd05", cell_line=r.cell_line, network=r.arm, network_paper="05" if r.arm == "TFActProfiler" else "02", metric="pooled AUROC",
                   n=r.n_exp, diff=r.diff, ci_lo=r.ci_lo, ci_hi=r.ci_hi, resampling=f"perturbed TF ({r.n_tf})"))
SE = pd.DataFrame(SE); SE.to_csv(PD / "ms_fig5b_selfedge.tsv", sep="\t", index=False)
M5 = pd.read_csv(PD / "fig5c_metatf.tsv", sep="\t"); M5.to_csv(PD / "ms_fig5c_metatf.tsv", sep="\t", index=False)

for lang in ["en", "ja"]:
    style(lang)
    # ---------- Fig 1 ----------
    MK = {"reaggregated_author_output": "o", "patched_official_rerun": "s", "official_rerun": "D", "independent_reimpl": "^"}
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.5), gridspec_kw=dict(width_ratios=[1.1, 1]))
    ax = axes[0]; ax.plot([0, 1], [0, 1], color=GRID, lw=1, zorder=0)
    for (p, rt), g in R1.groupby(["pid", "run_type"]):
        ax.scatter(g.reported, g.ours, s=22, marker=MK.get(rt, "o"), color=PAL[p], edgecolor="white", linewidth=0.6, zorder=3)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal"); ax.set_xlabel(t("rep", lang), color=INK2); ax.set_ylabel(t("ours", lang), color=INK2)
    ax.set_title(t("f1a", lang), loc="left", fontsize=9, color=INK)
    h1 = [Line2D([], [], marker="o", ls="", color=PAL[p], label=f"{t('paper', lang)} {p}") for p in sorted(R1.pid.unique())]
    h2 = [Line2D([], [], marker=MK[k], ls="", color=INK2, label=t(k, lang)) for k in MK if k in set(R1.run_type)]
    l1 = ax.legend(handles=h1, loc="upper left", frameon=False, fontsize=6.5, labelcolor=INK2); ax.add_artist(l1)
    ax.legend(handles=h2, loc="lower right", frameon=False, fontsize=6, labelcolor=INK2)
    ax = axes[1]; order = ["match", "within_2x_tol", "mismatch"]
    cnt = R1.groupby(["pid", "status"]).size().unstack(fill_value=0).reindex(columns=order, fill_value=0); left = np.zeros(len(cnt))
    for s, c in zip(order, ["#4d4d4d", "#9c9c9c", "#d9d9d9"]):
        ax.barh(range(len(cnt)), cnt[s], left=left, color=c, edgecolor="white", linewidth=1.5, height=0.6, label=t(s, lang)); left += cnt[s].values
    for i, tot in enumerate(cnt.sum(1)): ax.text(tot + 1, i, str(tot), va="center", fontsize=7, color=INK2)
    ax.set_yticks(range(len(cnt))); ax.set_yticklabels([f"{t('paper', lang)} {p}" for p in cnt.index], color=INK2); ax.invert_yaxis()
    ax.set_xlabel(t("nrep", lang), color=INK2); ax.set_title(t("f1b", lang), loc="left", fontsize=9, color=INK)
    ax.legend(frameon=False, fontsize=6.5, loc="lower right", labelcolor=INK2)
    finish(fig, axes, "fig1", lang)
    # ---------- Fig 2 ----------
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.4))
    for ax, es, key in [(axes[0, 0], "own scorable set", "f2a"), (axes[0, 1], "8-method common set (43 perturbations)", "f2b")]:
        g = EP[(EP.paper_id == "01") & (EP.eval_set == es)].sort_values("y")
        g = g.assign(xx=[1 if (st == "point" and xl > 0) else 0 for st, xl in zip(g.x_status, g.x_lower)])
        ly = repel(g.y.values, (g.y.max() - g.y.min()) * 0.045)
        for (r, yl) in zip(g.itertuples(), ly):
            ax.plot(r.xx, r.y, "o", ms=6, color=PAL["01"], mfc=PAL["01"] if r.xx else "white", mew=1.4)
            ax.text(r.xx + 0.07, yl, r.method, va="center", fontsize=6.5, color=INK2)
        tr = ET[(ET.paper_id == "01") & (ET.eval_set == es) & (ET.route == "C")].iloc[0]
        ax.text(0.02, 0.03, t("rho", lang).format(r=tr.rho), transform=ax.transAxes, fontsize=6.2, color=INK2, va="bottom")
        ax.set_xticks([0, 1]); ax.set_xticklabels([t("no", lang), t("yes", lang)], color=INK2); ax.set_xlim(-0.4, 1.8)
        ax.set_xlabel(t("cfit", lang), color=INK2, fontsize=7); ax.set_ylabel(t("mauroc", lang), color=INK2); ax.set_title(t(key, lang), loc="left", fontsize=9, color=INK)
    ax = axes[1, 0]; ax.plot([0, 1], [0, 1], color=GRID, lw=1, zorder=0)
    ax.scatter(PM.metaTF_Prior, PM.metaTF_Merge, s=10, color=PAL["01"], alpha=0.7, edgecolor="none")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal"); ax.set_xlabel(t("prior", lang), color=INK2, fontsize=6.5); ax.set_ylabel(t("merge", lang), color=INK2, fontsize=6.5)
    ax.text(0.97, 0.05, t("pairs", lang).format(n=int(PMs.n_pairs), k=int(PMs.n_merge_higher)), transform=ax.transAxes, fontsize=6.5, color=INK2, ha="right")
    ax.set_title(t("f2c", lang), loc="left", fontsize=9, color=INK)
    ax = axes[1, 1]; ds = [("perturbed-TF recovery, perturbseq_7", "d7"), ("perturbed-TF recovery, perturbseq_13", "d13"), ("perturbed-TF recovery, crispri", "cri")]
    for j, (task, k) in enumerate(ds):
        g = EP[(EP.paper_id == "03") & (EP.task == task)]
        for ex in (False, True):
            h = g[(g.x_lower > 0) == ex]; ly = repel(h.y.values, 0.016)
            for r, yl in zip(h.itertuples(), ly):
                x = j * 3 + (1.3 if ex else 0)
                ax.plot(x, r.y, "o", ms=6, color=PAL["03"], mfc=PAL["03"] if ex else "white", mew=1.4)
                ax.text(x + 0.12, yl, r.method, va="center", fontsize=5.5, color=INK2)
        ax.text(j * 3 + 0.65, 0.405, t(k, lang), ha="center", fontsize=6.5, color=INK)
    ax.set_xticks([j * 3 + o for j in range(3) for o in (0, 1.3)]); ax.set_xticklabels([t("no", lang), t("yes", lang)] * 3, fontsize=6.5, color=INK2)
    ax.axhline(0.5, color=GRID, lw=0.8, zorder=0); ax.set_ylim(0.4, 0.8); ax.set_xlim(-0.3, 8.9)
    ax.set_xlabel(t("cfit", lang), color=INK2, fontsize=7); ax.set_ylabel(t("pauroc", lang), color=INK2); ax.set_title(t("f2d", lang), loc="left", fontsize=9, color=INK)
    finish(fig, axes, "fig2", lang)
    # ---------- Fig 3 ----------
    fig, ax = plt.subplots(figsize=(7.2, 0.4 * len(F3) + 1.1))
    for i, r in F3.iterrows():
        c = PAL[r.paper_id]
        if pd.notna(r.ci_lo): ax.plot([r.ci_lo, r.ci_hi], [i, i], color=c, lw=1.8)
        ax.plot(r.delta, i, "o", color=c, ms=6, mec="white", mew=0.8, zorder=3)
        ax.text(1.02, i, f"{r.delta:+.3f}  {MET.get(r.metric, r.metric)}, " + (f"{int(r.n)} splits" if r.unit == "study split" else f"n={int(r.n)}"), va="center", fontsize=6.2, color=INK2, transform=ax.get_yaxis_transform())
    ax.axvline(0, color="#999999", lw=0.8); ax.set_yticks(range(len(F3))); ax.set_yticklabels(F3[f"label_{lang}"], fontsize=6.5, color=INK2); ax.invert_yaxis()
    ax.set_xlim(-0.15, 0.25); ax.set_xlabel(t("f3x", lang), color=INK2, fontsize=7)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=PAL[p], label=f"{t('paper', lang)} {p}") for p in ["01", "02", "07"]], loc="upper right", frameon=False, fontsize=6.5, labelcolor=INK2)
    for sp in ["top", "right"]: ax.spines[sp].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=7.5); fig.subplots_adjust(left=0.50, right=0.76, top=0.97, bottom=0.14)
    d = OUT / lang; d.mkdir(parents=True, exist_ok=True); fig.savefig(d / "fig3.png", dpi=220); fig.savefig(d / "fig3.pdf"); plt.close(fig)
    # ---------- Fig 4 ----------
    fig = plt.figure(figsize=(7.2, 5.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 0.8])
    axes = np.array([fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])])
    ax = axes[0]; ax.fill_between(K.k, K["min"], K["max"], color=PAL["01"], alpha=0.18, lw=0); ax.plot(K.k, K["median"], color=PAL["01"], lw=1.6, marker="o", ms=3)
    ax.set_xlabel(t("f4ax", lang), color=INK2, fontsize=7); ax.set_ylabel(t("f4ay", lang), color=INK2, fontsize=7); ax.set_title(t("f4a", lang), loc="left", fontsize=8, color=INK)
    ax = axes[1]
    for m in C4.method.unique():
        a = C4[(C4.method == m) & (C4.set == "own_coverage")].iloc[0]; b = C4[(C4.method == m) & (C4.set == "common_8")].iloc[0]
        ax.plot([0, 1], [a.value, b.value], color="#9c9c9c", lw=1); ax.plot([0, 1], [a.value, b.value], "o", color=PAL["01"], ms=3.5)
        
        ax.text(1.05, b.value, f"({int(b['rank'])})", ha="left", va="center", fontsize=6, color=INK2)
    ax.set_xticks([0, 1]); ax.set_xticklabels([t("own", lang), t("common", lang)], fontsize=6.5, color=INK2); ax.set_xlim(-1.0, 1.35)
    o = C4[C4.set == "own_coverage"].sort_values("value"); ly = repel(o.value.values, 0.0085)
    for (r, yl) in zip(o.itertuples(), ly): ax.text(-0.06, yl, f"{r.method} ({int(r.rank)})", ha="right", va="center", fontsize=6, color=INK2)
    ax.set_ylabel(t("mauroc", lang), color=INK2, fontsize=7); ax.set_title(t("f4b", lang), loc="left", fontsize=8, color=INK)
    ax = axes[2]; ax.barh(range(len(F4)), F4.fraction, color=PAL["01"], height=0.55)
    for i, r in F4.iterrows(): ax.text(r.fraction + 0.02, i, f"{r.common}/{r.full}", va="center", fontsize=6, color=INK2)
    ax.set_yticks(range(len(F4))); ax.set_yticklabels([t(k, lang) for k in F4.key], fontsize=6.5, color=INK2); ax.invert_yaxis()
    ax.set_xlim(0, 1.0); ax.set_xlabel(t("f4cx", lang), color=INK2, fontsize=7); ax.set_title(t("f4c", lang), loc="left", fontsize=8, color=INK)
    finish(fig, axes, "fig4", lang)
    # ---------- Fig 5 ----------
    fig = plt.figure(figsize=(7.2, 6.0)); gs = fig.add_gridspec(2, 2, width_ratios=[1.5, 1], height_ratios=[1.1, 1])
    axes = np.array([fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, :]), fig.add_subplot(gs[0, 1])])
    ax = axes[0]
    for i, r in A5.iterrows():
        c = PAL["05"] if "05" in r.method else (PAL["01"] if r.source == "added" else INK2)
        ax.plot([r.ci_lo, r.ci_hi], [i, i], color=c, lw=1.4); ax.plot(r["diff"], i, "o", color=c, ms=4.5)
    ax.axvline(0, color=GRID, lw=0.8, zorder=0); ax.set_yticks(range(len(A5))); ax.set_yticklabels(A5.method, fontsize=6, color=INK2)
    ax.set_xlabel(t("f5ax", lang), color=INK2, fontsize=7); ax.set_title(t("f5a", lang), loc="left", fontsize=8, color=INK)
    ax = axes[1]
    for i, r in SE.iterrows():
        c = PAL[r.network_paper]; ax.plot([r.ci_lo, r.ci_hi], [i, i], color=c, lw=1.4); ax.plot(r["diff"], i, "o", color=c, ms=4.5)
    lab = [f"{t(r.eval_data, lang)}{' ' + r.cell_line if isinstance(r.get('cell_line'), str) else ''} | {r.network}" for _, r in SE.iterrows()]
    ax.axvline(0, color=GRID, lw=0.8, zorder=0); ax.set_yticks(range(len(SE))); ax.set_yticklabels(lab, fontsize=6.5, color=INK2); ax.invert_yaxis()
    ax.set_xlabel(t("f5bx", lang), color=INK2, fontsize=7); ax.set_title(t("f5b", lang), loc="left", fontsize=8, color=INK)
    ax = axes[2]
    ax.bar(range(len(M5)), M5.p01_auroc, color=[PAL["01"], "#9c9c9c", "#cfcfcf"][:len(M5)], width=0.6)
    for i, v in enumerate(M5.p01_auroc): ax.text(i, v + 0.01, f"{v:.3f}", ha="center", fontsize=6.5, color=INK2)
    ax.set_xticks(range(len(M5))); ax.set_xticklabels([t(a, lang) for a in M5.arm], fontsize=5.8, color=INK2)
    ax.set_ylim(0.5, 0.85); ax.set_ylabel(t("f5cy", lang), color=INK2, fontsize=7); ax.set_title(t("f5c", lang), loc="left", fontsize=8, color=INK)
    ax.text(0, -0.22, t("single", lang), transform=ax.transAxes, fontsize=5.8, color=INK2)
    finish(fig, axes, "fig5", lang)
print("figures written to", OUT)
