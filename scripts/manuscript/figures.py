"""Manuscript figures (Figs 1-6) in English and Japanese from the same plot data.
Usage: python scripts/manuscript/figures.py OUTDIR   -> OUTDIR/{en,ja}/fig{1..6}.{png,pdf}; plot data -> results/plot_data/ms_fig*.tsv
All numbers are read from results/tables or results/plot_data; nothing is typed by hand.
Every figure is drawn at the A4 text width (6.5 in) so that it is embedded at 1:1 scale; no text is smaller than 7 pt.
Studies are named by author or resource, never by the internal paper id; study colours are fixed slots."""
import sys, pathlib, textwrap, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"; PD = ROOT / "results/plot_data"
OUT = pathlib.Path(sys.argv[1]); font_manager.fontManager.addfont("/data/rba/fonts/NotoSansJP-Regular.otf")
W = 6.5
PAL = {"01": "#257de0", "02": "#f47230", "03": "#00a383", "04": "#f2a600", "05": "#d6559a", "06": "#008a17", "07": "#6a4ce2", "08": "#ec4647"}
ROUTE_C = {"A": "#c45100", "B": "#7a5cc4", "C": "#0b7a75"}
INK, INK2, GRID = "#191919", "#555555", "#d0d0d0"
FS, FT = 7.5, 8.5   # body and panel-title sizes (pt); minimum used anywhere is 7
STUDY = {"01": ("Zhu benchmark", "Zhu らのベンチマーク"), "02": ("CollecTRI study", "CollecTRI 論文"), "03": ("Holland comparison", "Holland らの比較"),
         "04": ("metaTF study", "metaTF 論文"), "05": ("TFActProfiler study", "TFActProfiler 論文"), "06": ("ChEA3 study", "ChEA3 論文"),
         "07": ("DoRothEA study", "DoRothEA 論文"), "08": ("decoupleR study", "decoupleR 論文")}
ROUTE = {"A": ("same-experiment leakage", "同一実験リーケージ"), "B": ("same-TF leakage", "同一TFリーケージ"), "C": ("fitting on evaluation data", "評価データでの推定")}
L = {
 # Fig 1
 "f1a": ("Three routes of data leakage into a TF activity benchmark", "TF活性ベンチマークへのデータリーケージの3経路"),
 "b1": ("Perturbation experiment\nTF X knocked down,\nknocked out or overexpressed", "摂動実験\nTF X をノックダウン・\nノックアウト・過剰発現"),
 "b2": ("Expression profiles\nof perturbed and\ncontrol cells or samples", "摂動・対照の\n細胞や試料の\n発現プロファイル"),
 "b3": ("Inference method\n+ regulatory knowledge\n(TF → target genes)", "推定手法\n＋ 制御の知識\n（TF → 標的遺伝子）"),
 "b4": ("Activity score for every TF\nIs TF X ranked first?\n(AUROC, AUPRC)", "全TFの活性スコア\nTF X が1位になるか\n（AUROC, AUPRC）"),
 "b5": ("Other experiments\nthat perturbed TF X", "TF X を摂動した\n別の実験"),
 "r1": ("1  same-experiment leakage: its result becomes evidence for TF X's targets", "1  同一実験リーケージ：その結果が TF X の標的の根拠になる"),
 "r2": ("2  same-TF leakage", "2  同一TFリーケージ"),
 "r3": ("3  fitting on evaluation data: a network is learned from these very cells or samples", "3  評価データでの推定：まさにこの細胞や試料からネットワークを学習"),
 "also": ("Related shortcut, examined separately: units kept only if the TF's own mRNA moved, and that mRNA scored via a self-edge",
          "別に調べた近道：TF 自身の mRNA が動いた評価単位だけを残し、その mRNA が自己エッジでスコアに入ること"),
 "f1b": ("Reproduced vs reported", "再現値と報告値"), "rep": ("Value reported in the original paper", "原著の報告値"),
 "ours": ("Value obtained in this study", "本研究で得た値"),
 "f1c": ("Agreement with reported values", "報告値との一致"), "nrep": ("Number of values compared", "比較した値の数"),
 "match": ("within tolerance", "許容差内"), "within_2x_tol": ("within twice the tolerance", "許容差の2倍以内"), "mismatch": ("outside", "許容差外"),
 "reaggregated_author_output": ("authors' outputs re-aggregated", "著者出力の再集計"), "patched_official_rerun": ("official code, minimal fix", "公式コード（最小修正）"),
 "official_rerun": ("official code rerun", "公式コード再実行"), "independent_reimpl": ("independent re-implementation", "独立再実装"),
 # Fig 2
 "f2x": ("Fraction of evaluation units exposed to leakage (identification interval)", "リーケージのある評価単位の割合（識別区間）"),
 "conf": ("confirmed for every unit", "全単位で確証"), "iv": ("interval (unknown units)", "区間（不明の単位）"),
 "sz": ("impossible or refuted", "あり得ない・否定"),
 # Fig 3
 "f3a": ("Zhu benchmark: each method's own scorable set", "Zhu らのベンチマーク：各手法の採点可能集合"),
 "f3b": ("Zhu benchmark: 43 common perturbations", "Zhu らのベンチマーク：共通の43摂動"),
 "f3c": ("Holland comparison: three single-cell perturbation datasets", "Holland らの比較：3つの単一細胞摂動データ"),
 "cfit": ("Network fitted on the evaluation cells", "評価細胞でネットワークを推定"),
 "no": ("no", "なし"), "yes": ("yes", "あり"), "mauroc": ("Mean cell AUROC", "細胞AUROCの平均"), "pauroc": ("Pooled AUROC", "プールしたAUROC"),
 "rho": ("Spearman ρ = {r}\none method without fitting", "Spearman ρ = {r}\n推定なしの手法は1つ"),
 "d7": ("Perturb-seq, day 7", "Perturb-seq 7日目"), "d13": ("Perturb-seq, day 13", "Perturb-seq 13日目"), "cri": ("CRISPRi", "CRISPRi"),
 # Fig 4
 "f4a": ("metaTF: adding a network from evaluation cells", "metaTF：評価細胞のネットワークを加える"),
 "prior": ("AUROC, prior network only", "AUROC（事前ネットワークのみ）"), "merge": ("AUROC, prior + evaluation-cell network", "AUROC（事前＋評価細胞のネットワーク）"),
 "pairs": ("{n} perturbations\nhigher with the added network: {k}", "{n} 摂動\n追加ネットワークで高い：{k}"),
 "f4b": ("metaTF, TP53 (Dox data): fitting cells", "metaTF・TP53（Dox）：推定に使う細胞"),
 "f4by": ("Cell AUROC", "細胞AUROC"), "all": ("all cells\n(as published)", "全細胞\n（原著どおり）"), "ctrl": ("control\ncells only", "対照細胞\nのみ"),
 "rand1": ("random cells,\nsame number", "同数の\n無作為細胞"), "single": ("one dataset, one random draw: no interval", "1データセット・無作為抽出1回：区間なし"),
 "f4c": ("Removing one source of leakage on fixed evaluation units", "評価単位を固定しリーケージ源を1つだけ除く"),
 "f4cx": ("Δ = original − changed (positive: performance depended on what was changed)", "Δ = 原条件 − 変更後（正：変えたものに性能が依存）"),
 # Fig 5
 "f5a": ("Zhu benchmark: the common set shrinks", "Zhu らのベンチマーク：共通集合が縮む"),
 "f5ax": ("Number of methods that must all score a perturbation", "すべてが採点できることを要求する手法の数"), "f5ay": ("Perturbations scorable (of 174)", "採点可能な摂動（174中）"),
 "f5b": ("Zhu benchmark: own set vs common set", "Zhu らのベンチマーク：採点可能集合と共通集合"),
 "own": ("own\nscorable set", "各手法の\n採点可能集合"), "common": ("43 common\nperturbations", "共通の\n43摂動"),
 "f5c": ("Evaluation units kept in the common set", "共通集合に残る評価単位"), "f5cx": ("Fraction kept", "残る割合"),
 "s01": ("Zhu benchmark: 8 methods (perturbations)", "Zhu らのベンチマーク：8手法（摂動）"),
 "s02": ("CollecTRI study: CollecTRI and DoRothEA (experiments)", "CollecTRI 論文：CollecTRI と DoRothEA（実験）"),
 "s03a": ("Holland comparison: Perturb-seq (TFs)", "Holland らの比較：Perturb-seq（TF）"), "s03b": ("Holland comparison: CRISPRi (TFs)", "Holland らの比較：CRISPRi（TF）"),
 # Fig 6
 "f6a": ("Zhu benchmark: method minus the perturbed TF's own mRNA", "Zhu らのベンチマーク：手法 − 摂動TF自身のmRNA"),
 "f6ax": ("Difference in mean cell AUROC (negative: below the mRNA baseline)", "細胞AUROC平均の差（負：mRNA基準を下回る）"),
 "f6b": ("Removing the TF from its own target list (self-edge)", "TFを自身の標的から外す（自己エッジの除去）"),
 "f6bx": ("AUROC with self-edges − AUROC without", "AUROC（自己エッジあり）− AUROC（なし）"),
 "author": ("authors' outputs", "著者の出力"), "added": ("added in this study", "本研究で追加"),
 "sc01": ("Zhu data (single cells)", "Zhu らのデータ（単一細胞）"), "kd05": ("TFActProfiler KD data", "TFActProfiler KD データ"),
}
def t(k, lang): return L[k][0 if lang == "en" else 1]
def st(p, lang): return STUDY[p][0 if lang == "en" else 1]
def style(lang):
    plt.rcParams.update({"font.family": ["DejaVu Sans"] if lang == "en" else ["Noto Sans JP", "DejaVu Sans"], "axes.unicode_minus": False,
                         "font.size": FS, "axes.edgecolor": INK2, "axes.labelcolor": INK2, "axes.labelsize": FS, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "xtick.color": INK2, "ytick.color": INK2, "legend.fontsize": 7, "pdf.fonttype": 42,
                         "axes.linewidth": 0.7, "lines.linewidth": 1.2})
def title(ax, letter, key, lang, fx=0.015):
    """panel title; fx = figure x where the title starts (applied in save(), after the layout is final)"""
    ax._ptitle = (f"$\\bf{{{letter}}}$  " + t(key, lang), fx)
def clean(ax):
    for s in ["top", "right"]: ax.spines[s].set_visible(False)
def save(fig, name, lang):
    for ax in fig.axes:
        if hasattr(ax, "_ptitle"):
            txt, fx = ax._ptitle; pos = ax.get_position()
            ax.set_title(txt, loc="left", fontsize=FT, color=INK, x=(fx - pos.x0) / pos.width, pad=6)
    d = OUT / lang; d.mkdir(parents=True, exist_ok=True)
    fig.savefig(d / f"{name}.png", dpi=300); fig.savefig(d / f"{name}.pdf"); plt.close(fig)
def repel(ys, gap):
    o = np.argsort(ys); out = np.array(ys, float).copy(); last = -np.inf
    for i in o:
        out[i] = max(out[i], last + gap); last = out[i]
    return out
def fmt(v, d=3):
    s = f"{v:+.{d}f}" if v != 0 else f"{0:.{d}f}"
    return s.replace("-", "−")
pid = lambda p: f"{int(p):02d}" if not isinstance(p, str) else p

# ---------- data ----------
R1 = pd.read_csv(T / "reproduction.tsv", sep="\t", dtype={"paper_id": str}).dropna(subset=["reported", "ours"])
R1 = R1[R1.reported.between(0, 1) & R1.ours.between(0, 1)].copy(); R1["pid"] = R1.paper_id.map(pid)
R1.to_csv(PD / "ms_fig1_reproduction.tsv", sep="\t", index=False)

EX = pd.read_csv(T / "exposure.tsv", sep="\t", dtype={"paper_id": str})
denovo = (EX.paper_id == "01") & EX.route.isin(["A", "B"]) & (EX.structural_zero == EX.N)
EX = EX[~denovo].copy()
key = ["paper_id", "route", "unit", "N", "confirmed", "unknown", "refuted", "structural_zero"]
EXg = EX.groupby(key, sort=False).agg(methods=("method_or_resource", lambda s: ", ".join(s)), lower=("lower", "first"), upper=("upper", "first"),
                                      tracked=("tracked", "first")).reset_index()
EXg["order"] = EXg.paper_id.astype(int) * 10 + EXg.route.map({"A": 0, "B": 1, "C": 2})
EXg = EXg.sort_values(["order", "lower"], ascending=[True, False]).reset_index(drop=True)
EXg.to_csv(PD / "ms_fig2_exposure_intervals.tsv", sep="\t", index=False)

EP = pd.read_csv(T / "exposure_performance.tsv", sep="\t", dtype={"paper_id": str}); EP = EP[EP.route == "C"]
EP.to_csv(PD / "ms_fig3_exposure_performance.tsv", sep="\t", index=False)
ET = pd.read_csv(T / "exposure_performance_tests.tsv", sep="\t", dtype={"paper_id": str})
PM = pd.read_csv(PD / "p01_prior_vs_merge_pairs.tsv", sep="\t"); PMs = pd.read_csv(T / "p01_prior_vs_merge.tsv", sep="\t").iloc[0]
M4 = pd.read_csv(PD / "fig5c_metatf.tsv", sep="\t")
PA = pd.read_csv(T / "paired.tsv", sep="\t", dtype={"paper_id": str})
F4 = [  # (row id, paper, selector on intervention text, en label, ja label)
 ("02A", "02", "A removal (edges", "CollecTRI: remove edges whose only\nevidence is the evaluation studies", "CollecTRI：評価研究だけが根拠の\nエッジを除く"),
 ("02S", "02", "selection: sign rule", "CollecTRI sign rule: published rule −\nrule chosen on the other half", "CollecTRI の符号規則：公表規則 −\n他方の半分で選んだ規則"),
 ("07S", "07", "selection: best regulon design on held-in half vs published level A, held-out half (as_coded)",
  "DoRothEA design: level A −\ndesign chosen on the other half", "DoRothEA の設計：信頼度 A −\n他方の半分で選んだ設計"),
 ("07O", "07", "selection optimism: chosen design, held-in minus held-out (as_coded)",
  "DoRothEA design chosen on one half:\nthat half − the other half", "片方の半分で選んだ DoRothEA の設計：\nその半分 − 他方の半分"),
]
MET = {"AUROC (ulm)": ("AUROC", "AUROC"), "balanced AUPRC": ("balanced AUPRC", "均衡化AUPRC"), "mean scaled rank": ("scaled rank", "スケール化順位")}
rows = []
for rid, p, sel, en, ja in F4:
    r = PA[(PA.paper_id == p) & PA.intervention.str.contains(sel, regex=False)].iloc[0]
    rows.append(dict(row_id=rid, paper_id=p, label_en=en, label_ja=ja, metric=r.metric, n=r.n, unit=r.unit, delta=r.delta, ci_lo=r.ci_lo, ci_hi=r.ci_hi, ci_unit=r.ci_unit))
F4 = pd.DataFrame(rows); F4.to_csv(PD / "ms_fig4c_interventions.tsv", sep="\t", index=False)
M4.to_csv(PD / "ms_fig4b_metatf_fitting_cells.tsv", sep="\t", index=False)

K = pd.read_csv(PD / "p01_k_vs_common.tsv", sep="\t"); C5 = pd.read_csv(T / "p01_common_set_claims.tsv", sep="\t").query("metric == 'auroc_mean'")
F5 = pd.read_csv(PD / "fig4_common_fraction.tsv", sep="\t", dtype={"paper": str}); F5["key"] = ["s01", "s02", "s03a", "s03b"]
F5.to_csv(PD / "ms_fig5c_common_fraction.tsv", sep="\t", index=False)

B6 = pd.read_csv(T / "p01_own_mrna_baseline.tsv", sep="\t"); P6 = pd.read_csv(T / "p05_on_p01.tsv", sep="\t")
A6 = pd.concat([B6[["method", "n", "diff", "ci_lo", "ci_hi"]].assign(source="author"),
                P6[P6.comparator == "tf_own_mrna"].assign(method=lambda d: d.arm.map({"ulm_tfactprofiler_all": "ULM + TFActProfiler", "ulm_collectri": "ULM + CollecTRI"}))[["method", "n", "diff", "ci_lo", "ci_hi"]].assign(source="added")]
               ).sort_values("diff", ascending=False).reset_index(drop=True)
A6.to_csv(PD / "ms_fig6a_own_mrna.tsv", sep="\t", index=False)
SE = []
for r in P6[P6.comparator == "ulm_tfactprofiler_all_no_self"].itertuples():
    SE.append(dict(eval_data="sc01", eval_data_source="Zhu benchmark (single cells)", network="TFActProfiler", network_source="TFActProfiler study",
                   metric="mean cell AUROC", n=r.n, diff=r.diff, ci_lo=r.ci_lo, ci_hi=r.ci_hi, resampling="dataset (16)"))
pe = PA[PA.intervention.str.contains("remove TF self-edge")].iloc[0]
SE.append(dict(eval_data="sc01", eval_data_source="Zhu benchmark (single cells)", network="CollecTRI", network_source="CollecTRI study",
               metric="mean cell AUROC", n=pe.n, diff=pe.delta, ci_lo=pe.ci_lo, ci_hi=pe.ci_hi, resampling="study"))
KB = pd.read_csv(T / "p05_kd_bench_bootstrap.tsv", sep="\t")
for r in KB[KB.arm.isin(["TFActProfiler", "CollecTRI"]) & KB.comparator.str.endswith("_noself")].itertuples():
    SE.append(dict(eval_data="kd05", eval_data_source=f"TFActProfiler study knockdown pseudobulk ({r.cell_line})", cell_line=r.cell_line, network=r.arm,
                   network_source="TFActProfiler study" if r.arm == "TFActProfiler" else "CollecTRI study", metric="pooled AUROC",
                   n=r.n_exp, diff=r.diff, ci_lo=r.ci_lo, ci_hi=r.ci_hi, resampling=f"perturbed TF ({r.n_tf})"))
SE = pd.DataFrame(SE); SE.to_csv(PD / "ms_fig6b_selfedge.tsv", sep="\t", index=False)

def box(ax, x, y, w, h, txt, fc="#f4f4f4", ec="#9a9a9a", fs=FS):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.12", fc=fc, ec=ec, lw=0.8))
    ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, color=INK, linespacing=1.25)
def arrow(ax, a, b, color=INK2, ls="-", rad=0.0, lw=1.0):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=9, color=color, lw=lw, ls=ls, connectionstyle=f"arc3,rad={rad}", shrinkA=2, shrinkB=2))

for lang in ["en", "ja"]:
    style(lang)
    # ---------- Fig 1: schematic + reproduction ----------
    fig = plt.figure(figsize=(W, 5.7)); gs = fig.add_gridspec(2, 2, height_ratios=[0.95, 1], width_ratios=[1, 1.05], hspace=0.25, wspace=0.75)
    ax = fig.add_subplot(gs[0, :]); ax.set_xlim(0, 10.4); ax.set_ylim(-0.6, 4.3); ax.axis("off"); title(ax, "a", "f1a", lang)
    by, bh, bw = 1.2, 1.15, 2.35
    xs = [0.0, 2.68, 5.36, 8.04]
    for x, k in zip(xs, ["b1", "b2", "b3", "b4"]):
        box(ax, x, by, bw, bh, t(k, lang), fc="#eaf2f1" if k == "b3" else "#f4f4f4", ec=ROUTE_C["C"] if k == "b3" else "#9a9a9a", fs=7)
    box(ax, 8.04, 3.1, bw, 0.8, t("b5", lang), fc="#ffffff", fs=7)
    for x in xs[:3]: arrow(ax, (x + bw, by + bh / 2), (x + 2.68, by + bh / 2))
    arrow(ax, (1.0, by + bh), (5.9, by + bh), color=ROUTE_C["A"], ls="--", rad=-0.45, lw=1.3)
    arrow(ax, (8.04, 3.5), (7.2, by + bh), color=ROUTE_C["B"], ls="--", rad=0.25, lw=1.3)
    arrow(ax, (3.85, by), (7.1, by), color=ROUTE_C["C"], ls="--", rad=0.42, lw=1.3)
    ax.text(0.0, 3.95, t("r1", lang), color=ROUTE_C["A"], fontsize=7, ha="left", va="center")
    ax.text(10.4, 2.72, t("r2", lang), color=ROUTE_C["B"], fontsize=7, ha="right", va="center")
    ax.text(5.5, 0.12, t("r3", lang), color=ROUTE_C["C"], fontsize=7, ha="center", va="center")
    ax.text(0.0, -0.45, t("also", lang), color=INK2, fontsize=7, ha="left", va="center")
    MK = {"reaggregated_author_output": "o", "patched_official_rerun": "s", "official_rerun": "D", "independent_reimpl": "^"}
    ax = fig.add_subplot(gs[1, 0]); ax.plot([0, 1], [0, 1], color=GRID, lw=1, zorder=0)
    for (p, rt), g in R1.groupby(["pid", "run_type"]):
        ax.scatter(g.reported, g.ours, s=20, marker=MK.get(rt, "o"), color=PAL[p], edgecolor="white", linewidth=0.5, zorder=3)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal"); ax.set_xlabel(t("rep", lang)); ax.set_ylabel(t("ours", lang))
    title(ax, "b", "f1b", lang); clean(ax)
    h2 = [Line2D([], [], marker=MK[k], ls="", color=INK2, ms=4.5, label=t(k, lang)) for k in MK if k in set(R1.run_type)]
    ax.legend(handles=h2, loc="lower right", frameon=False, handletextpad=0.2, borderaxespad=0.1)
    ax = fig.add_subplot(gs[1, 1]); order = ["match", "within_2x_tol", "mismatch"]
    cnt = R1.groupby(["pid", "status"]).size().unstack(fill_value=0).reindex(columns=order, fill_value=0); left = np.zeros(len(cnt))
    for s, c in zip(order, ["#4d4d4d", "#9c9c9c", "#d9d9d9"]):
        ax.barh(range(len(cnt)), cnt[s], left=left, color=c, edgecolor="white", linewidth=1, height=0.62, label=t(s, lang)); left += cnt[s].values
    for i, tot in enumerate(cnt.sum(1)): ax.text(tot + 1.5, i, str(tot), va="center", fontsize=7, color=INK2)
    ax.set_yticks(range(len(cnt))); ax.set_yticklabels([st(p, lang) for p in cnt.index]); ax.invert_yaxis()
    for lab, p in zip(ax.get_yticklabels(), cnt.index):
        lab.set_color(PAL[p])
    ax.set_xlim(0, 115); ax.set_xlabel(t("nrep", lang)); title(ax, "c", "f1c", lang, fx=0.47); clean(ax)
    ax.legend(frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.45))
    fig.subplots_adjust(left=0.09, right=0.98, top=0.95, bottom=0.08); save(fig, "fig1", lang)

    # ---------- Fig 2: exposure intervals ----------
    items = []  # (kind, payload)
    for p in EXg.paper_id.unique():
        items.append(("h", p))
        for _, r in EXg[EXg.paper_id == p].iterrows(): items.append(("r", r))
    n = len(items); H = 0.205 * n + 1.1
    fig, ax = plt.subplots(figsize=(W, H)); yl, ylab = [], []
    for i, (kind, r) in enumerate(items):
        if kind == "h":
            ax.text(-0.012, i, st(r, lang), transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=FS, color=PAL[r], fontweight="bold"); continue
        c = ROUTE_C[r.route]
        if r.upper > r.lower:
            ax.plot([r.lower, r.upper], [i, i], color=c, lw=4.5, alpha=0.35, solid_capstyle="butt")
            ax.plot([r.lower, r.upper], [i, i], "|", color=c, ms=7, mew=1.2)
        elif r.lower > 0:
            ax.plot(r.lower, i, "o", color=c, ms=5.5, clip_on=False)
        else:
            ax.plot(0, i, "o", color=c, mfc="white", ms=5.5, mew=1.2, clip_on=False)
        ax.text(1.05, i, f"N = {int(r.N)}", va="center", fontsize=7, color=INK2, transform=ax.get_yaxis_transform())
        ms = r.methods.replace("_", " ")
        if ms.count(",") >= 5:
            parts = ms.split(", "); ms = ", ".join(parts[:4]) + ",\n" + ", ".join(parts[4:])
        yl.append(i); ylab.append(f"{ms}  —  {ROUTE[r.route][0 if lang == 'en' else 1]}")
    ax.set_yticks(yl); ax.set_yticklabels(ylab, fontsize=7); ax.set_ylim(n - 0.5, -0.6); ax.set_xlim(0, 1.0)
    ax.set_xlabel(t("f2x", lang)); clean(ax); ax.grid(axis="x", color=GRID, lw=0.5); ax.set_axisbelow(True)
    hs = [Line2D([], [], color=ROUTE_C[k], lw=4.5, alpha=0.6, label=ROUTE[k][0 if lang == "en" else 1]) for k in ["A", "B", "C"]]
    hs += [Line2D([], [], marker="o", ls="", color=INK2, ms=5, label=t("conf", lang)), Line2D([], [], color=INK2, lw=4.5, alpha=0.35, label=t("iv", lang)),
           Line2D([], [], marker="o", ls="", color=INK2, mfc="white", ms=5, label=t("sz", lang))]
    fig.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, 0.995), ncol=3, frameon=False, columnspacing=1.2, handlelength=1.6)
    fig.subplots_adjust(left=0.47, right=0.9, top=1 - 0.62 / H, bottom=0.42 / H); save(fig, "fig2", lang)

    # ---------- Fig 3: exposure and performance ----------
    fig = plt.figure(figsize=(W, 5.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], hspace=0.55, wspace=0.55)
    for j, (es, k, letter) in enumerate([("own scorable set", "f3a", "a"), ("8-method common set (43 perturbations)", "f3b", "b")]):
        ax = fig.add_subplot(gs[0, j]); g = EP[(EP.paper_id == "01") & (EP.eval_set == es)].sort_values("y")
        g = g.assign(xx=[1 if (s == "point" and xl > 0) else 0 for s, xl in zip(g.x_status, g.x_lower)])
        for xx in (0, 1):
            h = g[g.xx == xx]; ly = repel(h.y.values, (g.y.max() - g.y.min()) * 0.075)
            for r, yl in zip(h.itertuples(), ly):
                ax.plot(r.xx, r.y, "o", ms=5.5, color=PAL["01"], mfc=PAL["01"] if r.xx else "white", mew=1.2)
                ax.plot([r.xx + 0.04, r.xx + 0.1], [r.y, yl], color=GRID, lw=0.6)
                ax.text(r.xx + 0.12, yl, r.method, va="center", fontsize=7, color=INK2)
        tr = ET[(ET.paper_id == "01") & (ET.eval_set == es) & (ET.route == "C")].iloc[0]
        ax.text(0.03, 0.97, t("rho", lang).format(r=fmt(tr.rho)), transform=ax.transAxes, fontsize=7, color=INK2, va="top")
        ax.set_xticks([0, 1]); ax.set_xticklabels([t("no", lang), t("yes", lang)]); ax.set_xlim(-0.3, 2.0)
        ax.set_xlabel(t("cfit", lang)); ax.set_ylabel(t("mauroc", lang)); title(ax, letter, k, lang, fx=0.015 if letter == "a" else 0.52); clean(ax)
    ax = fig.add_subplot(gs[1, :]); ds = [("perturbed-TF recovery, perturbseq_7", "d7"), ("perturbed-TF recovery, perturbseq_13", "d13"), ("perturbed-TF recovery, crispri", "cri")]
    for j, (task, k) in enumerate(ds):
        g = EP[(EP.paper_id == "03") & (EP.task == task)]
        for ex in (False, True):
            h = g[(g.x_lower > 0) == ex]; ly = repel(h.y.values, 0.03)
            for r, yl in zip(h.itertuples(), ly):
                x = j * 3.4 + (1.4 if ex else 0)
                ax.plot(x, r.y, "o", ms=5.5, color=PAL["03"], mfc=PAL["03"] if ex else "white", mew=1.2)
                ax.text(x + 0.13, yl, r.method, va="center", fontsize=7, color=INK2)
        ax.text(j * 3.4 + 0.7, 0.83, t(k, lang), ha="center", fontsize=FS, color=INK)
    ax.set_xticks([j * 3.4 + o for j in range(3) for o in (0, 1.4)]); ax.set_xticklabels([t("no", lang), t("yes", lang)] * 3)
    ax.axhline(0.5, color=GRID, lw=0.8, zorder=0); ax.set_ylim(0.4, 0.86); ax.set_xlim(-0.3, 9.9)
    ax.set_xlabel(t("cfit", lang)); ax.set_ylabel(t("pauroc", lang)); title(ax, "c", "f3c", lang); clean(ax)
    fig.subplots_adjust(left=0.1, right=0.98, top=0.95, bottom=0.08); save(fig, "fig3", lang)

    # ---------- Fig 4: within-method contrasts and single-source changes ----------
    fig = plt.figure(figsize=(W, 6.3)); gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], width_ratios=[1.15, 1], hspace=0.5, wspace=0.45)
    ax = fig.add_subplot(gs[0, 0]); ax.plot([0, 1], [0, 1], color=GRID, lw=1, zorder=0)
    ax.scatter(PM.metaTF_Prior, PM.metaTF_Merge, s=9, color=PAL["01"], alpha=0.7, edgecolor="none")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal"); ax.set_xlabel(t("prior", lang)); ax.set_ylabel(t("merge", lang))
    ax.text(0.98, 0.04, t("pairs", lang).format(n=int(PMs.n_pairs), k=int(PMs.n_merge_higher)), transform=ax.transAxes, fontsize=7, color=INK2, ha="right")
    title(ax, "a", "f4a", lang); clean(ax)
    ax = fig.add_subplot(gs[0, 1])
    ax.bar(range(len(M4)), M4.p01_auroc, color=[PAL["01"], "#8c8c8c", "#c8c8c8"][:len(M4)], width=0.6)
    for i, v in enumerate(M4.p01_auroc): ax.text(i, v + 0.008, f"{v:.3f}", ha="center", fontsize=7, color=INK2)
    ax.set_xticks(range(len(M4))); ax.set_xticklabels([t(a, lang) for a in M4.arm]); ax.set_ylim(0, 0.9)
    ax.set_ylabel(t("f4by", lang)); title(ax, "b", "f4b", lang, fx=0.53); clean(ax)
    ax.text(0, -0.24, t("single", lang), transform=ax.transAxes, fontsize=7, color=INK2)
    ax = fig.add_subplot(gs[1, :])
    for i, r in F4.iterrows():
        c = PAL[r.paper_id]
        if pd.notna(r.ci_lo): ax.plot([r.ci_lo, r.ci_hi], [i, i], color=c, lw=1.6)
        ax.plot(r.delta, i, "o", color=c, ms=5.5, mec="white", mew=0.8, zorder=3)
        m = MET.get(r.metric, (r.metric, r.metric))[0 if lang == "en" else 1]
        nn = (f"{int(r.n)} splits" if lang == "en" else f"分割{int(r.n)}回") if r.unit == "study split" else f"n = {int(r.n)}"
        ax.text(1.02, i, f"{fmt(r.delta, 4 if abs(r.delta) < 0.01 else 3)}  {m}; {nn}", va="center", fontsize=7, color=INK2, transform=ax.get_yaxis_transform())
    ax.axvline(0, color="#999999", lw=0.8); ax.set_yticks(range(len(F4))); ax.set_yticklabels(F4[f"label_{lang}"]); ax.invert_yaxis()
    for lab, p in zip(ax.get_yticklabels(), F4.paper_id): lab.set_color(PAL[p])
    ax.set_xlim(-0.17, 0.23); ax.set_xlabel(t("f4cx", lang)); title(ax, "c", "f4c", lang); clean(ax)
    fig.subplots_adjust(left=0.36, right=0.71, top=0.95, bottom=0.08)
    pa, pb = fig.axes[0], fig.axes[1]
    pa.set_position([0.10, 0.52, 0.36, 0.40]); pb.set_position([0.62, 0.55, 0.35, 0.37])
    save(fig, "fig4", lang)

    # ---------- Fig 5: common evaluation sets ----------
    fig = plt.figure(figsize=(W, 5.2)); gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 0.75], hspace=0.6, wspace=0.5)
    ax = fig.add_subplot(gs[0, 0]); ax.fill_between(K.k, K["min"], K["max"], color=PAL["01"], alpha=0.18, lw=0)
    ax.plot(K.k, K["median"], color=PAL["01"], lw=1.5, marker="o", ms=3); ax.set_xticks(K.k)
    ax.set_xlabel(t("f5ax", lang)); ax.set_ylabel(t("f5ay", lang)); title(ax, "a", "f5a", lang); clean(ax)
    ax = fig.add_subplot(gs[0, 1])
    for m in C5.method.unique():
        a = C5[(C5.method == m) & (C5.set == "own_coverage")].iloc[0]; b = C5[(C5.method == m) & (C5.set == "common_8")].iloc[0]
        ax.plot([0, 1], [a.value, b.value], color="#a0a0a0", lw=0.9); ax.plot([0, 1], [a.value, b.value], "o", color=PAL["01"], ms=3.5)
    o = C5[C5.set == "common_8"].sort_values("value"); ly = repel(o.value.values, 0.0105)
    for (r, yl) in zip(o.itertuples(), ly): ax.text(1.06, yl, f"{int(r.rank)}  {r.method}", ha="left", va="center", fontsize=7, color=INK2)
    o = C5[C5.set == "own_coverage"].sort_values("value"); ly = repel(o.value.values, 0.0105)
    for (r, yl) in zip(o.itertuples(), ly): ax.text(-0.06, yl, f"{r.method}  {int(r.rank)}", ha="right", va="center", fontsize=7, color=INK2)
    ax.set_xticks([0, 1]); ax.set_xticklabels([t("own", lang), t("common", lang)]); ax.set_xlim(-1.25, 2.25)
    ax.set_yticks([]); ax.spines["left"].set_visible(False); title(ax, "b", "f5b", lang, fx=0.53); clean(ax)
    ax = fig.add_subplot(gs[1, :]); ax.barh(range(len(F5)), F5.fraction, color=[PAL[p] for p in F5.paper], height=0.55)
    for i, r in F5.iterrows(): ax.text(r.fraction + 0.015, i, f"{r.common} / {r.full}", va="center", fontsize=7, color=INK2)
    ax.set_yticks(range(len(F5))); ax.set_yticklabels([t(k, lang) for k in F5.key]); ax.invert_yaxis()
    ax.set_xlim(0, 1.0); ax.set_xlabel(t("f5cx", lang)); title(ax, "c", "f5c", lang); clean(ax)
    fig.subplots_adjust(left=0.44, right=0.97, top=0.94, bottom=0.1)
    fig.axes[0].set_position([0.10, 0.47, 0.37, 0.45]); fig.axes[1].set_position([0.55, 0.47, 0.43, 0.45])
    save(fig, "fig5", lang)

    # ---------- Fig 6: own mRNA baseline and self-edges ----------
    fig = plt.figure(figsize=(W, 5.6)); gs = fig.add_gridspec(2, 1, height_ratios=[1.3, 1], hspace=0.5)
    ax = fig.add_subplot(gs[0])
    for i, r in A6.iterrows():
        c = PAL["01"] if r.source == "added" else "#4d4d4d"
        if "TFActProfiler" in r.method: c = PAL["05"]
        ax.plot([r.ci_lo, r.ci_hi], [i, i], color=c, lw=1.4); ax.plot(r["diff"], i, "o", color=c, ms=4.5)
    ax.axvline(0, color="#999999", lw=0.8, zorder=0); ax.set_yticks(range(len(A6)))
    ax.set_yticklabels([m + ("" if s == "author" else (" (added)" if lang == "en" else "（追加）")) for m, s in zip(A6.method, A6.source)]); ax.invert_yaxis()
    ax.set_xlabel(t("f6ax", lang)); title(ax, "a", "f6a", lang); clean(ax)
    ax = fig.add_subplot(gs[1])
    for i, r in SE.iterrows():
        c = PAL["05"] if r.network == "TFActProfiler" else PAL["02"]
        ax.plot([r.ci_lo, r.ci_hi], [i, i], color=c, lw=1.4); ax.plot(r["diff"], i, "o", color=c, ms=4.5)
    lab = [f"{t(r.eval_data, lang)}{', ' + r.cell_line if isinstance(r.get('cell_line'), str) else ''} · {r.network}" for _, r in SE.iterrows()]
    ax.axvline(0, color="#999999", lw=0.8, zorder=0); ax.set_yticks(range(len(SE))); ax.set_yticklabels(lab); ax.invert_yaxis()
    ax.set_xlim(left=-0.005); ax.set_xlabel(t("f6bx", lang)); title(ax, "b", "f6b", lang); clean(ax)
    fig.subplots_adjust(left=0.33, right=0.97, top=0.95, bottom=0.08); save(fig, "fig6", lang)
print("figures written to", OUT)
