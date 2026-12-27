"""06 ChEA3 library benchmark, independent re-implementation from the Methods text (run_type=independent_reimpl).
FET (one-sided, greater) of each query gene set vs each library gene set, background 20000; TF score = min p over the
TF's sets in a library (ASSUMPTION, recorded); TFs ranked by p (average ties), scaled to (1/n..1); positive = perturbed TF.
ROC/PR AUC with negatives down-sampled to #positives, 5000 bootstraps, mean AUC (PR via sklearn AP; PRROC differs).
MeanRank = mean integer rank across libraries covering the TF; TopRank = best scaled rank. Query set: Single-TF_Perturbations.gmt
(946 sets, = TFpertGEOupdn per file count). Usage: chea3_bench.py OUTDIR [drop_same_study_litchip]"""
import sys, re, json, numpy as np, pandas as pd
from scipy.stats import hypergeom
from sklearn.metrics import roc_auc_score, average_precision_score
G = "/data/rba2/raw/literature/06/chea3_gmt/"; OUT = sys.argv[1]; DROP = len(sys.argv) > 2
def gmt(f):
    d = {}
    for l in open(G + f):
        p = l.rstrip("\n").split("\t"); d[p[0]] = set(x for x in p[1:] if x)
    return d
libs = {k: gmt(f"{k}.gmt") for k in ["ARCHS4_Coexpression", "GTEx_Coexpression", "ENCODE_ChIP-seq", "ReMap_ChIP-seq", "Literature_ChIP-seq", "Enrichr_Queries"]}
Q = gmt("Single-TF_Perturbations.gmt")
qtf = {k: k.split("_")[0].upper() for k in Q}
if DROP:  # route-B intervention: drop Literature ChIP-seq sets from the same publication as the query (PMID match), per query
    pairs = json.load(open("/data/rba2/raw/literature/06/lead_pmid_overlap_pert_vs_litchip.json"))
N = 20000
def tf_of(setname): return setname.split("_")[0].upper()
res = {}
for L, sets in libs.items():
    names = list(sets); tfs = np.array([tf_of(s) for s in names]); sizes = np.array([len(sets[s]) for s in names])
    utf = sorted(set(tfs)); n = len(utf); ranks = []
    for q, qs in Q.items():
        if qtf[q] not in utf: continue
        k = np.array([len(qs & sets[s]) for s in names])
        p = hypergeom.sf(k - 1, N, sizes, len(qs))
        sp = pd.Series(p, index=tfs).groupby(level=0).min()
        r = sp.rank(method="average") / n
        ranks.append(dict(query=q, tf=qtf[q], ranks=r))
    res[L] = ranks
# integration
def collect(L):
    pos, neg = [], []
    for e in res[L]:
        r = e["ranks"]; pos.append(1 - r[e["tf"]]); neg += list(1 - r.drop(e["tf"]).values)
    return np.array(pos), np.array(neg)
def boot(pos, neg, B=5000, seed=1):
    rng = np.random.default_rng(seed); a, p = [], []
    for _ in range(B):
        nn = rng.choice(neg, len(pos), replace=True); y = np.r_[np.ones(len(pos)), np.zeros(len(pos))]; s = np.r_[pos, nn]
        a.append(roc_auc_score(y, s)); p.append(average_precision_score(y, s))
    return float(np.mean(a)), float(np.mean(p))
out = {}
for L in res:
    pos, neg = collect(L); out[L] = dict(n_queries=len(pos), roc=None, pr=None); out[L]["roc"], out[L]["pr"] = boot(pos, neg)
# MeanRank / TopRank across libraries on integer ranks
byq = {}
for L in res:
    for e in res[L]:
        byq.setdefault(e["query"], {})[L] = e
mr_pos, mr_neg, tr_pos, tr_neg = [], [], [], []
for q, d in byq.items():
    ints = pd.concat([ (e["ranks"] * len(e["ranks"])).rename(L) for L, e in d.items()], axis=1)
    mean_r = ints.mean(axis=1).rank(method="average") / len(ints); top_r = pd.concat([e["ranks"].rename(L) for L, e in d.items()], axis=1).min(axis=1).rank(method="average") / len(ints)
    t = qtf[q]
    mr_pos.append(1 - mean_r[t]); mr_neg += list(1 - mean_r.drop(t).values); tr_pos.append(1 - top_r[t]); tr_neg += list(1 - top_r.drop(t).values)
out["MeanRank"] = dict(n_queries=len(mr_pos)); out["MeanRank"]["roc"], out["MeanRank"]["pr"] = boot(np.array(mr_pos), np.array(mr_neg))
out["TopRank"] = dict(n_queries=len(tr_pos)); out["TopRank"]["roc"], out["TopRank"]["pr"] = boot(np.array(tr_pos), np.array(tr_neg))
json.dump(out, open(f"{OUT}/chea3_bench.json", "w"), indent=1)
rows = [dict(library=L, query=e["query"], tf=e["tf"], scaled_rank_true=float(e["ranks"][e["tf"]]), n_tf=len(e["ranks"])) for L in res for e in res[L]]
pd.DataFrame(rows).to_csv(f"{OUT}/per_query_ranks.tsv", sep="\t", index=False)
print(pd.DataFrame(out).T.round(3).to_string())
