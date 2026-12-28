"""08 (decoupleR, RNA benchmark: 92 experiments / 40 TFs, DoRothEA ABC): TF own-mRNA baseline under the authors' conditions.

    /data/conda/envs/rba2-dcp/bin/python scripts/p08/selfmrna.py

Inputs exported from the official rerun (run r08_official_rna_v1): per-statistic activity tables (official_activity.tsv.gz),
the benchmark matrix rna_expr (gene x experiment; values as distributed, the input every method receives) and rna_meta.
Own-mRNA score of candidate TF s in experiment e = rna_expr[s, e]. Evaluation re-implements decoupleRBench::calc_curve:
response = (source == perturbed target), predictor = |score| (as the official code), filter_tn = TRUE (sources and experiments
restricted to TFs that are both candidates and perturbed), negatives down-sampled with replacement to the number of positives,
100 times, mean AUC (AUROC: sklearn roc_auc; AUPRC: sklearn average precision, which approximates yardstick pr_auc).
Candidate sources without their own gene in rna_expr are dropped for ALL statistics (not zero-filled).
Uncertainty: GSE (accession) cluster bootstrap of statistic - own-mRNA, B=1000 (20 down-samplings per replicate), seed 20261228.
run_type: additional_condition. Output: results/tables/p08_selfmrna.tsv (+ run dir copies)."""
import pathlib, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score
ROOT = pathlib.Path(__file__).resolve().parents[2]; R = pathlib.Path("/data/rba2/runs/r08_selfmrna_v1")
act = pd.read_csv(R / "official_activity.tsv.gz", sep="\t")
X = pd.read_csv(R / "rna_expr.tsv.gz", sep="\t", index_col="gene")
meta = pd.read_csv(R / "rna_meta.tsv", sep="\t").set_index("id")
ref = act[act.statistic == "ulm"]
srcs = sorted(ref.source.unique()); ids = sorted(ref.id.unique())
absent = [s for s in srcs if s not in X.index]
keep = [s for s in srcs if s in X.index]
own = pd.DataFrame([dict(statistic="ownmrna", source=s, id=i, score=float(X.loc[s, i])) for s in keep for i in ids])
assert own.score.notna().all()
# label-independence: the own-mRNA table is built from (source, id) and rna_expr only; meta targets are joined afterwards
own["target"] = own.id.map(meta.target); own["accession"] = own.id.map(meta.accession)
A = pd.concat([act[act.source.isin(keep)][["statistic", "source", "id", "score", "target", "accession"]], own], ignore_index=True)

def prep(df):
    z = set(df.source) & set(df.target)
    d = df[df.source.isin(z) & df.target.isin(z)]
    return (d.source == d.target).astype(int).to_numpy(), d.score.abs().to_numpy(), d

def curve(y, s, times, rng):
    pos = np.where(y == 1)[0]; neg = np.where(y == 0)[0]; ro, pr = [], []
    for _ in range(times):
        idx = np.r_[rng.choice(neg, len(pos), replace=True), pos]
        ro.append(roc_auc_score(y[idx], s[idx])); pr.append(average_precision_score(y[idx], s[idx]))
    return np.mean(ro), np.mean(pr)

STATS = sorted(A.statistic.unique())
rows = []
for st in STATS:
    y, s, d = prep(A[A.statistic == st]); ro, pr = curve(y, s, 100, np.random.default_rng(420))
    rows.append(dict(statistic=st, auroc=ro, auprc_ap=pr, n_pos=int(y.sum()), n_neg=int((1 - y).sum()), n_sources=d.source.nunique(), n_experiments=d.id.nunique()))
T = pd.DataFrame(rows).sort_values("auroc", ascending=False)
off = pd.read_csv("/data/rba2/runs/r08_official_rna_v1/summary_auc.tsv", sep="\t").set_index("statistic")
T["official_auroc_all_sources"] = T.statistic.map(off.auroc_med); T["official_auprc_all_sources"] = T.statistic.map(off.auprc_med)
T["rank_auroc"] = np.arange(1, len(T) + 1)
# cluster bootstrap by GSE: statistic - own-mRNA (AUROC, AP)
PRIM = ["mlm", "consensus", "ulm", "aucell", "ora", "norm_wmean"]
base = {st: prep(A[A.statistic == st]) for st in PRIM + ["ownmrna"]}
gse = sorted(A.accession.dropna().unique()); rng = np.random.default_rng(20261228); bs = {st: [] for st in PRIM}
for b in range(1000):
    pick = rng.choice(gse, len(gse)); res = {}
    for st, (y, s, d) in base.items():
        acc = d.accession.to_numpy(); idx = np.concatenate([np.where(acc == g)[0] for g in pick])
        yb, sb = y[idx], s[idx]
        res[st] = curve(yb, sb, 20, np.random.default_rng(b)) if 0 < yb.sum() < len(yb) else (np.nan, np.nan)
    for st in PRIM: bs[st].append((res[st][0] - res["ownmrna"][0], res[st][1] - res["ownmrna"][1]))
for st in PRIM:
    v = np.array(bs[st]); i = T.statistic == st
    T.loc[i, "diff_vs_own_auroc"] = T.loc[i, "auroc"].item() - T.loc[T.statistic == "ownmrna", "auroc"].item()
    T.loc[i, "diff_ci_lo"], T.loc[i, "diff_ci_hi"] = np.nanpercentile(v[:, 0], [2.5, 97.5])
    T.loc[i, "diff_vs_own_ap"] = T.loc[i, "auprc_ap"].item() - T.loc[T.statistic == "ownmrna", "auprc_ap"].item()
    T.loc[i, "diff_ap_ci_lo"], T.loc[i, "diff_ap_ci_hi"] = np.nanpercentile(v[:, 1], [2.5, 97.5])
T.insert(0, "run_type", "additional_condition"); T["n_gse"] = len(gse); T["sources_dropped_no_own_gene"] = len(absent)
T.to_csv(ROOT / "results/tables/p08_selfmrna.tsv", sep="\t", index=False, float_format="%.4f"); T.to_csv(R / "p08_selfmrna.tsv", sep="\t", index=False)
print(T.round(3).to_string(index=False)); print("dropped sources (no own gene):", absent)
