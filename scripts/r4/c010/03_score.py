"""C010 (TIGER) round-4 scoring: per-unit rank of the perturbed TF for each method vs the own-mRNA baseline.

Inputs (run dir): methods/<tag>_<METHOD>.tsv (decoupleR reimpl + VIPER rerun), deposited/<cl>_{TIGER,VIPER,CMF}.tsv,
methods/<tag>_input_candidates.tsv (normalised input of candidate TF genes, the methods' input), *_candidates.txt, *_units.txt.
Conventions: rank 1 = lowest score among candidates (KD TF should have the lowest activity), average ties
(rba2.selfmrna.rank_of_true with direction=-1); diff = own_rank - method_rank (positive = method better).
Usage: PYTHONPATH=scripts python -I scripts/r4/c010/03_score.py <run_dir> <repo_root>
"""
import sys, os, json
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

run, repo = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.join(repo, "scripts"))
from rba2.selfmrna import own_score_matrix, rank_of_true, label_permutation_invariant  # noqa: E402

M = os.path.join(run, "methods"); D = os.path.join(run, "deposited")
PAPER = "Chen & Padi 2024 npj Syst Biol Appl (TIGER)"
FIG_METHODS = ["TIGER", "VIPER", "INFERELATOR", "CMF", "GSVA", "MLM", "ULM", "WMEAN", "WSUM", "AUCELL"]
# Fig. 3a,b significance stars (TIGER vs each, Wilcoxon rank-sum), read from the published figure
FIG_STARS = {"A375": dict(VIPER="**", INFERELATOR="**", CMF="**", GSVA="*", MLM="**", ULM="**", WMEAN="**", WSUM="*", AUCELL="*"),
             "MCF7": dict(VIPER="*", INFERELATOR="**", CMF="*", GSVA="*", MLM="*", ULM="*", WMEAN="**", WSUM="**", AUCELL="**")}
GSM = {  # unit -> GSM(s), GEO series (MCF7 replicate averaging as in the authors' MCF7.R)
    "MCF7:ESR1": "GSM791047;GSM791048", "MCF7:NFKB1": "GSM791072;GSM791073;GSM791074"}
OVERLAP_07_B1 = {"MCF7:ESR1": "ESR1.GSE31912 (07 B1, same GSMs)", "MCF7:NFKB1": "NFKB1.GSE31912 (07 B1, same GSMs)"}


def read_mat(p):
    return pd.read_csv(p, sep="\t", index_col=0)


def stars(p):
    return "****" if p < 1e-4 else "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def r_wilcox(x, y):
    """R wilcox.test(x, y) default (as ggpubr stat_compare_means): exact if no ties and n<50, else normal + continuity."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ties = len(np.unique(np.r_[x, y])) < len(x) + len(y)
    meth = "asymptotic" if ties or len(x) >= 50 or len(y) >= 50 else "exact"
    return mannwhitneyu(x, y, alternative="two-sided", use_continuity=True, method=meth).pvalue


def load_tag(tag, cl, deposited=True):
    cands = open(os.path.join(M, f"{tag}_candidates.txt")).read().split()
    units = open(os.path.join(M, f"{tag}_units.txt")).read().split()
    unmeasured = [x for x in open(os.path.join(M, f"{tag}_candidates_unmeasured.txt")).read().split() if x]
    inp = read_mat(os.path.join(M, f"{tag}_input_candidates.tsv"))
    mats = {}
    if deposited:
        for m in ["TIGER", "VIPER", "CMF"]:
            mats[m] = read_mat(os.path.join(D, f"{cl}_{m}.tsv"))
    else:
        mats["VIPER"] = read_mat(os.path.join(M, f"{tag}_VIPER_rerun.tsv"))
    mats["VIPER_rerun"] = read_mat(os.path.join(M, f"{tag}_VIPER_rerun.tsv"))
    for m in ["GSVA", "MLM", "ULM", "WMEAN", "WSUM", "AUCELL"]:
        mats[m] = read_mat(os.path.join(M, f"{tag}_{m}.tsv"))
    for m in mats:
        mats[m] = mats[m].reindex(index=cands, columns=units)
    return cands, units, unmeasured, inp, mats


def truth_of(cl, u):
    return u.split("_")[-1] if cl == "A375" else u


def score(tag, cl, deposited=True):
    cands, units, unmeasured, inp, mats = load_tag(tag, cl, deposited)
    # own-mRNA score matrix from the normalised input alone (labels not used)
    build = lambda e, c: own_score_matrix(e.reindex(columns=units), c)  # noqa: E731
    own = build(inp, cands)
    truth = {u: truth_of(cl, u) for u in units}
    inv = label_permutation_invariant(build, inp, cands, truth)
    measured = [c for c in cands if own.loc[c].notna().all()]
    recs = []
    for u in units:
        t = truth[u]
        o = rank_of_true(own.loc[measured, u], t, -1)
        for m, mat in mats.items():
            r = rank_of_true(mat.loc[measured, u], t, -1)
            recs.append(dict(cell_line=cl, set=tag, unit=u, gsm=GSM.get(f"{cl}:{u}", u.split("_")[0] if cl == "A375" else ""),
                             true_tf=t, method=m, k=r["k"], method_rank=r["rank"], own_rank=o["rank"],
                             diff=o["rank"] - r["rank"], overlap_07_B1=OVERLAP_07_B1.get(f"{cl}:{u}", "")))
    return pd.DataFrame(recs), dict(tag=tag, n_candidates=len(cands), n_unmeasured=len(unmeasured),
                                    unmeasured=unmeasured, n_measured=len(measured), label_perm_invariant=bool(inv),
                                    n_units=len(units))


def main():
    out = os.path.join(run, "score"); os.makedirs(out, exist_ok=True)
    allu, meta = [], []
    for tag, cl, dep in [("A375", "A375", True), ("MCF7", "MCF7", True), ("MCF7_S1restore", "MCF7", False)]:
        u, mt = score(tag, cl, dep); allu.append(u); meta.append(mt)
    U = pd.concat(allu, ignore_index=True)
    U.to_csv(os.path.join(out, "unit_ranks.tsv"), sep="\t", index=False)
    json.dump(meta, open(os.path.join(out, "meta.json"), "w"), indent=1)

    # reproduction: Wilcoxon TIGER vs each method (as in Fig. 3a,b) on the main sets
    rep = []
    for cl in ["A375", "MCF7"]:
        s = U[(U.set == cl)]
        tg = s[s.method == "TIGER"].method_rank.values
        for m in ["VIPER", "CMF", "GSVA", "MLM", "ULM", "WMEAN", "WSUM", "AUCELL"]:
            x = s[s.method == m].method_rank.values
            p = r_wilcox(tg, x)
            rep.append(dict(cell_line=cl, method=m, p=p, stars=stars(p), fig_stars=FIG_STARS[cl][m],
                            median_tiger=np.median(tg), median_method=np.median(x)))
        x = s[s.method == "VIPER_rerun"].method_rank.values
        rep.append(dict(cell_line=cl, method="VIPER_rerun_vs_deposited_maxabs_rankdiff",
                        p=float(np.max(np.abs(x - s[s.method == "VIPER"].method_rank.values))), stars="", fig_stars="",
                        median_tiger=np.nan, median_method=np.nan))
    R = pd.DataFrame(rep); R.to_csv(os.path.join(out, "wilcoxon_repro.tsv"), sep="\t", index=False)

    # summaries per set x method
    summ = []
    for (st, m), g in U.groupby(["set", "method"], sort=False):
        g = g.dropna(subset=["method_rank", "own_rank"])
        summ.append(dict(set=st, method=m, n=len(g), k=int(g.k.iloc[0]), mean_method=g.method_rank.mean(),
                         mean_own=g.own_rank.mean(), mean_diff=g["diff"].mean(), median_diff=g["diff"].median(),
                         wins=int((g["diff"] > 0).sum()), ties=int((g["diff"] == 0).sum()), losses=int((g["diff"] < 0).sum()),
                         top5_method=int((g.method_rank <= 5).sum()), top5_own=int((g.own_rank <= 5).sum()),
                         top1_method=int((g.method_rank <= 1).sum()), top1_own=int((g.own_rank <= 1).sum())))
    S = pd.DataFrame(summ)
    # S2: drop the units overlapping paper 07 B1 (MCF7 ESR1, NFKB1)
    for m, g in U[(U.set == "MCF7")].groupby("method", sort=False):
        g = g[g.overlap_07_B1 == ""]
        S.loc[len(S)] = dict(set="MCF7_S2_no07overlap", method=m, n=len(g), k=int(g.k.iloc[0]), mean_method=g.method_rank.mean(),
                             mean_own=g.own_rank.mean(), mean_diff=g["diff"].mean(), median_diff=g["diff"].median(),
                             wins=int((g["diff"] > 0).sum()), ties=int((g["diff"] == 0).sum()), losses=int((g["diff"] < 0).sum()),
                             top5_method=int((g.method_rank <= 5).sum()), top5_own=int((g.own_rank <= 5).sum()),
                             top1_method=int((g.method_rank <= 1).sum()), top1_own=int((g.own_rank <= 1).sum()))
    # pooled A375 + MCF7 (39 units)
    for m, g in U[U.set.isin(["A375", "MCF7"])].groupby("method", sort=False):
        S.loc[len(S)] = dict(set="pooled_A375_MCF7", method=m, n=len(g), k=-1, mean_method=g.method_rank.mean(),
                             mean_own=g.own_rank.mean(), mean_diff=g["diff"].mean(), median_diff=g["diff"].median(),
                             wins=int((g["diff"] > 0).sum()), ties=int((g["diff"] == 0).sum()), losses=int((g["diff"] < 0).sum()),
                             top5_method=int((g.method_rank <= 5).sum()), top5_own=int((g.own_rank <= 5).sum()),
                             top1_method=int((g.method_rank <= 1).sum()), top1_own=int((g.own_rank <= 1).sum()))
    S.to_csv(os.path.join(out, "summary.tsv"), sep="\t", index=False)
    print(json.dumps(meta, indent=1))
    print(R.to_string())
    pd.set_option("display.width", 250)
    print(S.round(2).to_string())


if __name__ == "__main__":
    main()
