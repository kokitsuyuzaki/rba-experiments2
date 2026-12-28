"""06 ChEA3: TF own-mRNA baselines (run_type=additional_condition; pre-specified in docs/amendments.md 2026-12-28 row "②の事前指定").

Two baselines, both evaluated with the same evaluator as scripts/p06/chea3_bench.py (independent re-implementation:
scaled rank within the candidate universe, negatives down-sampled to #positives, 5000 bootstraps, mean ROC AUC / AP).

(1) set_membership (input = the ChEA3 query gene set itself, all 946 queries). Score of candidate TF = 1 if the TF symbol is in
    the query gene set (TFpertGEOupdn = top300 up + top300 down), else 0; ties share the average rank. Uses only information that
    is in ChEA3's input. It is NOT the continuous own-mRNA baseline (it discards magnitude and is blind outside the top 600).
(2) own_mrna_abs_cd (different input information: full signature of the SAME contrast). Only for CREEDS human microarray queries
    whose control/perturbation GSM ids are listed in CREEDS v1.0 (single_gene_perturbations-v1.0.json). The full Characteristic
    Direction (CD) signature is recomputed from the GEO series matrix for exactly those GSMs (GEO2R log rule, quantile
    normalisation, probe->symbol mean, geode chdir with gamma=1, unit norm). Score of candidate TF = |CD coefficient of its own
    gene| (absolute because TFpertGEOupdn mixes up and down genes; one variant only, no post-hoc choice). The perturbation label
    is not used to build the score matrix (checked: scores are a function of the signature only).
    Contrast check: overlap between the ChEA3 GMT query set and the recomputed top300 up + top300 down.

Candidate universe: union of TFs of the six ChEA3 libraries (for (2) intersected with genes measured on the array).
Libraries / MeanRank / TopRank are recomputed with the chea3_bench.py logic on the same queries (verified identical true ranks).
Usage: selfmrna.py signatures|evaluate OUTDIR
"""
import sys, re, gzip, json, pathlib, numpy as np, pandas as pd
from scipy.stats import hypergeom
from sklearn.metrics import roc_auc_score, average_precision_score

RAW = pathlib.Path("/data/rba2/raw/literature/06"); G = RAW / "chea3_gmt"; GEO = RAW / "geo_creeds"
PROC = pathlib.Path("/data/rba2/processed/p06"); SIG = PROC / "cd_signatures"
LIBS = ["ARCHS4_Coexpression", "GTEx_Coexpression", "ENCODE_ChIP-seq", "ReMap_ChIP-seq", "Literature_ChIP-seq", "Enrichr_Queries"]
N_BG = 20000


def gmt(f):
    d = {}
    for l in open(G / f):
        p = l.rstrip("\n").split("\t"); d[p[0]] = set(x for x in p[1:] if x)
    return d


def tf_of(s): return s.split("_")[0].upper()


# ---------------------------------------------------------------- signatures
def read_matrix(path, gsms):
    op = gzip.open if str(path).endswith(".gz") else open
    rows, header, inside = [], None, False
    with op(path, "rt", errors="replace") as fh:
        for l in fh:
            if l.startswith("!series_matrix_table_begin"): inside = True; continue
            if l.startswith("!series_matrix_table_end"): break
            if inside:
                p = [x.strip('"') for x in l.rstrip("\n").split("\t")]
                if header is None: header = p; continue
                rows.append(p)
    df = pd.DataFrame(rows, columns=header).set_index(header[0])
    miss = [g for g in gsms if g not in df.columns]
    if miss: return None, miss
    return df[gsms].apply(pd.to_numeric, errors="coerce"), []


def platform_map(gpl):
    a = GEO / f"{gpl}.annot.gz"
    if a.exists():
        lines = [l for l in gzip.open(a, "rt", errors="replace") if not l.startswith(("!", "#", "^"))]
        from io import StringIO
        t = pd.read_csv(StringIO("".join(lines)), sep="\t", dtype=str, quoting=3)
        t.columns = [c.strip('"') for c in t.columns]
        return t.set_index("ID")["Gene symbol"].str.strip('"')
    f = GEO / f"{gpl}.txt"
    lines, inside = [], False
    for l in open(f, errors="replace"):
        if l.startswith("!platform_table_begin"): inside = True; continue
        if l.startswith("!platform_table_end"): break
        if inside: lines.append(l)
    from io import StringIO
    t = pd.read_csv(StringIO("".join(lines)), sep="\t", dtype=str, quoting=3).set_index("ID")
    for c in ["Gene Symbol", "GENE_SYMBOL", "Symbol", "ILMN_Gene", "GeneSymbol", "ORF"]:
        if c in t.columns: return t[c]
    if "gene_assignment" in t.columns:
        return t["gene_assignment"].str.split(" // ").str[1]
    raise KeyError(f"no symbol column in {gpl}: {list(t.columns)[:20]}")


def geo2r_log(X):
    q = np.nanquantile(X.values, [0, .25, .5, .75, .99, 1])
    if q[4] > 100 or (q[5] - q[0] > 50 and q[1] > 0):
        X = X.where(X > 0); X = np.log2(X)
    return X


def qnorm(X):
    r = X.rank(axis=0, method="first").astype(int) - 1
    m = np.sort(X.values, axis=0).mean(axis=1)
    return pd.DataFrame(m[r.values], index=X.index, columns=X.columns)


def chdir(data, n1, gamma=1.0):
    """geode.chdir (Clark et al. 2014) re-implementation; data genes x samples, first n1 columns = control."""
    from scipy.stats import zscore
    from sklearn.decomposition import PCA
    data = zscore(data, axis=0)                     # as geode: scipy zscore default axis=0
    m1 = np.r_[np.ones(n1, bool), np.zeros(data.shape[1] - n1, bool)]; m2 = ~m1
    meanvec = data[:, m2].mean(axis=1) - data[:, m1].mean(axis=1)
    pca = PCA(n_components=None).fit(data.T)
    keep = int((pca.explained_variance_ratio_ > 0.001).sum())
    v = pca.components_[:keep].T; r = pca.transform(data.T)[:, :keep]
    dd = (r[m1].T @ r[m1] + r[m2].T @ r[m2]) / float(data.shape[1] - 2)
    sigma = np.mean(np.diag(dd))
    shrunk = np.linalg.inv(gamma * dd + sigma * (1 - gamma) * np.eye(keep))
    b = v @ ((v.T @ meanvec) @ shrunk)
    return b / np.linalg.norm(b)


def signatures(out):
    SIG.mkdir(parents=True, exist_ok=True)
    cm = pd.read_csv(PROC / "creeds_map.tsv", sep="\t", dtype=str).fillna("")
    dl = pd.read_csv(PROC / "dl_list.tsv", sep="\t", header=None, names=["gse", "gpl", "file"])
    Q = gmt("Single-TF_Perturbations.gmt"); maps = {}; log = []
    for _, r in cm[cm.organism == "human"].iterrows():
        rec = dict(query=r.query, gse=r.geo_id, gpl=r.platform, status="ok")
        f = dl[(dl.gse == r.geo_id) & (dl.gpl == r.platform)].file
        ctrl, pert = r.ctrl_ids.split(","), r.pert_ids.split(",")
        rec.update(n_ctrl=len(ctrl), n_pert=len(pert))
        try:
            if f.empty or f.iloc[0] == "NONE" or not (GEO / f.iloc[0]).exists(): raise FileNotFoundError("series matrix not available")
            X, miss = read_matrix(GEO / f.iloc[0], ctrl + pert)
            if X is None: raise LookupError(f"GSM not in matrix: {miss[:3]}")
            if len(ctrl) < 1 or len(pert) < 1 or len(ctrl) + len(pert) < 3: raise ValueError("too few samples")
            X = geo2r_log(X).dropna()
            if X.shape[0] < 1000: raise ValueError(f"only {X.shape[0]} complete probes")
            X = qnorm(X)
            if r.platform not in maps: maps[r.platform] = platform_map(r.platform)
            sym = maps[r.platform].reindex(X.index)
            ok = sym.notna() & (sym.str.len() > 0) & ~sym.fillna("").str.contains("///")
            X = X[ok.values]; X.index = sym[ok].str.upper().values
            X = X.groupby(level=0).mean()
            b = chdir(X.values.astype(float), len(ctrl))
            s = pd.Series(b, index=X.index, name="cd")
            s.to_csv(SIG / f"{r.query}.tsv", sep="\t")
            top = set(s.nlargest(300).index) | set(s.nsmallest(300).index)
            qs = Q[r.query]
            rec.update(n_genes=len(s), gmt_size=len(qs), gmt_in_top600=len(qs & top) / max(1, len(qs)),
                       tf_measured=tf_of(r.query) in s.index)
        except Exception as e:  # recorded, not silently dropped
            rec.update(status=f"fail: {type(e).__name__}: {str(e)[:120]}")
        log.append(rec); print(rec, flush=True)
    pd.DataFrame(log).to_csv(PROC / "cd_signature_log.tsv", sep="\t", index=False)


# ---------------------------------------------------------------- evaluation (chea3_bench.py logic)
def lib_ranks(libs, Q):
    res = {}
    for L, sets in libs.items():
        names = list(sets); tfs = np.array([tf_of(s) for s in names]); sizes = np.array([len(sets[s]) for s in names])
        utf = sorted(set(tfs)); n = len(utf); res[L] = {}
        for q, qs in Q.items():
            if tf_of(q) not in utf: continue
            k = np.array([len(qs & sets[s]) for s in names])
            p = hypergeom.sf(k - 1, N_BG, sizes, len(qs))
            res[L][q] = pd.Series(p, index=tfs).groupby(level=0).min().rank(method="average") / n
    return res


def integrate(res, Q):
    mr, tr = {}, {}
    for q in Q:
        d = {L: res[L][q] for L in res if q in res[L]}
        if not d: continue
        ints = pd.concat([(r * len(r)).rename(L) for L, r in d.items()], axis=1)
        mr[q] = ints.mean(axis=1).rank(method="average") / len(ints)
        tr[q] = pd.concat([r.rename(L) for L, r in d.items()], axis=1).min(axis=1).rank(method="average") / len(ints)
    return mr, tr


def score_ranks(scores):
    """scores: Series candidate->score (higher = more perturbed-like) -> scaled rank (1/n best)."""
    return (-scores).rank(method="average") / len(scores)


def boot(pos, neg, B=5000, seed=1):
    rng = np.random.default_rng(seed); a, p = [], []
    for _ in range(B):
        nn = rng.choice(neg, len(pos), replace=True); y = np.r_[np.ones(len(pos)), np.zeros(len(pos))]; s = np.r_[pos, nn]
        a.append(roc_auc_score(y, s)); p.append(average_precision_score(y, s))
    return float(np.mean(a)), float(np.mean(p))


def pos_neg(ranks_by_q, qs):
    pos, neg, grp = [], [], []
    for q in qs:
        r = ranks_by_q[q]; t = tf_of(q)
        pos.append(1 - r[t]); n = (1 - r.drop(t)).values; neg.append(n)
    return pos, neg


NBIN = 20000


def hist_prep(pos, neg):
    """Per-query binned negatives (scores in [0,1)) for fast pooled AUROC under cluster resampling."""
    pb = np.minimum((np.asarray(pos) * NBIN).astype(int), NBIN - 1)
    H = np.zeros((len(neg), NBIN), np.float32)
    for i, n in enumerate(neg):
        H[i] = np.bincount(np.minimum((np.asarray(n) * NBIN).astype(int), NBIN - 1), minlength=NBIN)
    return pb, H


def full_auc_w(pb, H, w):
    """AUROC of all positives vs all negatives (expectation of the down-sampled AUROC) with query weights w
    (cluster-bootstrap multiplicities). Values in the same 1/20000 bin count as ties."""
    h = w @ H; c = np.cumsum(h) - h
    return float((w * (c[pb] + 0.5 * h[pb])).sum() / (w.sum() * h.sum()))


def evaluate(out):
    out = pathlib.Path(out); out.mkdir(parents=True, exist_ok=True)
    libs = {k: gmt(f"{k}.gmt") for k in LIBS}; Q = gmt("Single-TF_Perturbations.gmt")
    U = sorted(set().union(*[{tf_of(s) for s in libs[L]} for L in LIBS]))
    import pickle
    cache = out / "lib_ranks.pkl"
    if cache.exists(): res = pickle.load(open(cache, "rb"))
    else: res = lib_ranks(libs, Q); pickle.dump(res, open(cache, "wb"))
    mr, tr = integrate(res, Q); print("library ranks ready", flush=True)
    # consistency with r06_chea3_reimpl_v1
    old = pd.read_csv("/data/rba2/runs/r06_chea3_reimpl_v1/per_query_ranks.tsv", sep="\t")
    chk = max(abs(res[r.library][r.query][r.tf] - r.scaled_rank_true) for r in old.itertuples())
    print("max |rank diff| vs r06_chea3_reimpl_v1:", chk)
    methods = {**{L: res[L] for L in LIBS}, "MeanRank": mr, "TopRank": tr}
    gse = {q: (re.search(r"GSE\d+", q).group(0) if re.search(r"GSE\d+", q) else q) for q in Q}
    rows = []; bcache = {}

    def block(panel, base_name, base, qset, note):
        qset = [q for q in qset if q in base and tf_of(q) in base[q].index]
        bpos, bneg = pos_neg(base, qset); broc, bpr = boot(np.array(bpos), np.concatenate(bneg))
        rows.append(dict(panel=panel, method=base_name, comparison_set="baseline_scorable", n_queries=len(qset),
                         n_gse=len({gse[q] for q in qset}), roc_auc=broc, pr_auc=bpr, note=note))
        for M, mres in methods.items():
            for cs, qq in [("own_set", [q for q in qset if q in mres]), ]:
                if not qq: continue
                mpos, mneg = pos_neg(mres, qq); mroc, mpr = boot(np.array(mpos), np.concatenate(mneg))
                bp, bn = pos_neg(base, qq); key = (base_name, tuple(qq))
                if key not in bcache: bcache[key] = boot(np.array(bp), np.concatenate(bn))
                b2roc, b2pr = bcache[key]
                # GSE cluster bootstrap of full-negative AUROC difference (method - baseline)
                gl = sorted({gse[q] for q in qq}); gi = np.array([gl.index(gse[q]) for q in qq])
                mh, bh = hist_prep(mpos, mneg), hist_prep(bp, bn)
                rng = np.random.default_rng(7); diffs = []
                for _ in range(1000):
                    cnt = np.bincount(rng.integers(0, len(gl), len(gl)), minlength=len(gl)); w = cnt[gi].astype(np.float32)
                    diffs.append(full_auc_w(*mh, w) - full_auc_w(*bh, w))
                full_point = full_auc_w(*mh, np.ones(len(qq), np.float32)) - full_auc_w(*bh, np.ones(len(qq), np.float32))
                per_q_win = float(np.mean([mpos[i] > bp[i] for i in range(len(qq))]))
                rows.append(dict(panel=panel, method=M, comparison_set=f"common_with_{base_name}", n_queries=len(qq),
                                 n_gse=len(gl), roc_auc=mroc, pr_auc=mpr, baseline_roc_auc=b2roc, baseline_pr_auc=b2pr,
                                 diff_roc_method_minus_baseline=mroc - b2roc, diff_full_roc=full_point,
                                 diff_full_roc_ci_lo=float(np.quantile(diffs, .025)), diff_full_roc_ci_hi=float(np.quantile(diffs, .975)),
                                 frac_queries_method_rank_better=per_q_win, note=note))
                print(panel, M, round(mroc, 3), round(b2roc, 3), flush=True)

    # (1) set membership, all 946 queries
    memb = {q: score_ranks(pd.Series([1.0 if t in qs else 0.0 for t in U], index=U)) for q, qs in Q.items()}
    # label-permutation invariance: score matrix built without the query TF label
    block("A_set_membership_all946", "set_membership", memb, list(Q),
          "binary: candidate TF symbol in its own query gene set; input info of ChEA3; NOT continuous own-mRNA")
    # (2) continuous own mRNA, recomputed CD for CREEDS human microarray
    log = pd.read_csv(PROC / "cd_signature_log.tsv", sep="\t")
    okq = log[log.status == "ok"]
    own = {}
    for q in okq["query"]:
        s = pd.read_csv(SIG / f"{q}.tsv", sep="\t", index_col=0)["cd"]
        s = s[s.index.isin(U)].abs(); own[q] = score_ranks(s)
    block("B_own_mrna_abs_cd_creeds_human", "own_mrna_abs_cd", own, list(okq["query"]),
          "different input: full CD signature recomputed from GEO for the same GSMs (CREEDS v1.0)")
    good = okq[okq.gmt_in_top600 >= 0.5]["query"].tolist()
    block("B2_own_mrna_abs_cd_contrast_ge0.5", "own_mrna_abs_cd", own, good,
          "sensitivity (pre-specified): recomputed top600 contains >=50% of the ChEA3 query set")
    # set membership restricted to the same CREEDS-human queries (bridge between A and B)
    block("A2_set_membership_on_B_queries", "set_membership", memb, list(okq["query"]),
          "set membership on the panel-B query set")
    R = pd.DataFrame(rows); R.insert(0, "paper", "06"); R.insert(1, "run_type", "additional_condition")
    R.to_csv(out / "p06_selfmrna.tsv", sep="\t", index=False)
    # per-query table
    pq = []
    for q in Q:
        d = dict(query=q, tf=tf_of(q), gse=gse[q], tf_in_own_set=tf_of(q) in Q[q], memb_scaled_rank=memb[q][tf_of(q)] if tf_of(q) in memb[q] else np.nan,
                 meanrank_scaled_rank=mr[q][tf_of(q)] if q in mr else np.nan,
                 own_abs_cd_scaled_rank=own[q][tf_of(q)] if q in own and tf_of(q) in own[q] else np.nan)
        pq.append(d)
    pd.DataFrame(pq).to_csv(out / "per_query_selfmrna.tsv", sep="\t", index=False)
    print(R.round(3).to_string())


if __name__ == "__main__":
    {"signatures": signatures, "evaluate": evaluate}[sys.argv[1]](sys.argv[2])
