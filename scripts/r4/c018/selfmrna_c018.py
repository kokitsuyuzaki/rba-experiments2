"""C018 scRegulate (Zandigohar et al. 2025) Fig. 3B / Fig. S6: own-mRNA alongside reported TF-activity changes.

Pre-spec: docs/r4_prespec/c018.md (written before any own-mRNA value was computed).
Run: PYTHONPATH=scripts nice -n 10 /data/conda/envs/rba2-dcp/bin/python -I scripts/r4/c018/selfmrna_c018.py
(-I ignores PYTHONPATH, so the repo scripts dir is added explicitly below.)
"""
from __future__ import annotations
import gzip, csv, re, sys, json, time
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "scripts"))

import numpy as np
csv.field_size_limit(1 << 30)
import pandas as pd
import anndata as ad
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

from rba2.selfmrna import cell_auroc, rank_of_true, label_permutation_invariant

RAW = Path("/data/rba2/raw/r4/c018")
H5 = RAW / "pertpy_figshare_34014608/Dixit_2016.h5ad"
PRIOR = RAW / "github/scRegulate/priors/collectri_human_net.csv"
GEO = RAW / "geo_GSE90063"
RUN = Path("/data/rba2/runs/r4_c018_v1")
TAB = REPO / "results/tables"
PLOT = REPO / "results/plot_data"
RUN.mkdir(parents=True, exist_ok=True)

TFS9 = ["ELK1", "IRF1", "EGR1", "GABPA", "E2F4", "NR2C2", "CREB1", "ELF1", "ETS1"]
SAMPLE = {"p7d": "GSM2396858", "pt214d": "GSM2396859", "ph14d": "GSM2396860"}

# Reported values (read from printed numbers in Fig. S6A/B and main text Sec. 3.3)
S6A = {  # mean(KD) - mean(control) of TF activity
    "scRegulate": dict(ELK1=-0.42, IRF1=-0.00, EGR1=-0.34, GABPA=-0.03, E2F4=-0.12, NR2C2=-0.04, CREB1=-0.10, ELF1=-0.50, ETS1=-0.00),
    "pySCENIC": dict(ELK1=0.00, EGR1=-0.00, GABPA=-0.01, ELF1=-0.01),
    "decoupleR": dict(ELK1=-0.57, IRF1=-0.13, EGR1=-0.10, GABPA=0.11, E2F4=-0.10, NR2C2=-0.70, CREB1=-0.26, ELF1=-0.06, ETS1=0.03),
    "BITFAM": dict(EGR1=0.01),
}
S6B = {  # KD vs control LFC of TF activity
    "scRegulate": dict(ELK1=-0.61, IRF1=-7.30, EGR1=-0.57, GABPA=-0.05, E2F4=-0.15, NR2C2=-0.03, CREB1=-16.55, ELF1=-18.92, ETS1=-10.96),
    "pySCENIC": dict(ELK1=0.07, EGR1=-0.71, GABPA=-0.55, ELF1=-0.52),
    "decoupleR": dict(ELK1=-0.98, IRF1=0.12, EGR1=-0.47, GABPA=0.07, E2F4=-0.03, NR2C2=-0.54, CREB1=-0.11, ELF1=0.09, ETS1=0.07),
    "BITFAM": dict(EGR1=0.19),
}
TEXT = {  # (method, TF): (LFC, P) as written in Sec. 3.3
    ("scRegulate", "ELK1"): (-0.61, 2.37e-11),
    ("scRegulate", "EGR1"): (-0.57, 7.12e-6),
    ("scRegulate", "CREB1"): (-0.28, 0.011),
    ("BITFAM", "ELK1"): (0.18, 0.0068),
}


def base_id(cid: str) -> str:
    """'AAAT..._ph14d_B5-1' / '..._p7d_A1-0-0' -> 'AAAT..._ph14d_B5' (GEO cbc form)."""
    return re.sub(r"(-\d+)+$", "", cid)


def mwu(a, b):
    if len(a) == 0 or len(b) == 0:
        return np.nan
    return float(mannwhitneyu(a, b, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue)


def own_stats(x: np.ndarray, kd: np.ndarray, ctrl: np.ndarray) -> dict:
    a, b = x[kd], x[ctrl]
    ma, mb = float(a.mean()), float(b.mean())
    lfc = float(np.log2(ma / mb)) if mb > 0 and ma > 0 else np.nan
    is_p = pd.Series(np.r_[np.ones(len(a)), np.zeros(len(b))].astype(bool))
    vals = pd.Series(np.r_[a, b])
    return dict(n_kd=int(kd.sum()), n_ctrl=int(ctrl.sum()), mean_kd=ma, mean_ctrl=mb, delta=ma - mb, lfc=lfc,
                p_wilcoxon=mwu(a, b), auroc=float(cell_auroc(vals, is_p, -1)),
                frac_nonzero_kd=float((a > 0).mean()), frac_nonzero_ctrl=float((b > 0).mean()))


def main():
    t0 = time.time()
    log = {}
    A = ad.read_h5ad(H5, backed="r")
    obs = A.obs.copy()
    var_names = pd.Index(A.var_names)
    # --- author pipeline filters (notebook cell 20): check they are no-ops on this file
    log["shape_file"] = list(A.shape)
    log["min_n_genes_obs"] = int(obs["n_genes"].min())
    log["min_n_cells_var"] = int(A.var["n_cells"].min()) if "n_cells" in A.var else None
    # --- groups as in notebook cells 21-22
    pn = obs["perturbation_name"].astype(str)
    double_same = pn.str.match(r"^([A-Za-z0-9]+)\+\1$")
    sel = double_same | (pn == "control")
    obs["exp"] = obs.index.str.split("_").str[1]
    obs["base"] = [base_id(c) for c in obs.index]
    groups = sorted(pn[double_same].unique())
    log["pipeline_groups"] = groups
    log["n_pipeline_cells"] = int(sel.sum())
    cnt = pd.crosstab(pn[sel], obs.loc[sel, "exp"])
    cnt.to_csv(RUN / "pipeline_group_counts.tsv", sep="\t")

    # YY1 reconstruction (guide sgYY1_10 parsed as "YY10")
    yy1 = pn.isin(["YY10+YY1", "YY1+YY10"])
    # controls for sensitivity analyses
    guide = obs["guide"].astype(str)
    ctrl_main = (pn == "control")
    ctrl_s1 = ctrl_main & (obs["exp"] == "ph14d")
    intergenic_only = guide.str.len().gt(0) & guide.str.split("+").apply(lambda gs: all(g.startswith("INTERGENIC") for g in gs))
    ctrl_s2 = intergenic_only & (obs["exp"] == "ph14d")
    log["n_ctrl"] = dict(main=int(ctrl_main.sum()), s1_highmoi_noguide=int(ctrl_s1.sum()), s2_highmoi_intergenic=int(ctrl_s2.sum()))
    log["n_yy1_double"] = int(yy1.sum())

    # --- GEO guide dictionaries: verify guide assignment & that "control" cells carry no guide
    geo = {}
    for f in sorted(GEO.glob("*.csv.gz")):
        with gzip.open(f, "rt") as fh:
            for row in csv.reader(fh):
                g = row[0]
                for c in row[1].split(","):
                    geo.setdefault(c.strip(), set()).add(g)
    def norm_guide(g):  # 'p_sgELK1_1' / 'p_INTERGENIC216151' -> 'sgELK1_1' / 'INTERGENIC216151'
        return re.sub(r"^p_", "", g)
    chk = []
    for cid in obs.index[sel | yy1 | ctrl_s2]:
        b = base_id(cid)
        gg = sorted(norm_guide(g) for g in geo.get(b, set()))
        pg = sorted([g for g in guide[cid].split("+") if g])
        chk.append(dict(cell=cid, exp=obs.at[cid, "exp"], perturbation_name=pn[cid], pertpy_guides="+".join(pg),
                        geo_guides="+".join(gg), match=(gg == pg)))
    chk = pd.DataFrame(chk)
    chk.to_csv(RUN / "guide_geo_check.tsv.gz", sep="\t", index=False)
    log["guide_check"] = chk.groupby("perturbation_name").match.agg(["sum", "count"]).reset_index().to_dict("records")
    log["ctrl_with_geo_guide"] = int(((chk.perturbation_name == "control") & (chk.geo_guides != "")).sum())

    # --- prior adaptation as in scregulate.train.adapt_prior_and_data (min_targets=10, min_TFs=1)
    net = pd.read_csv(PRIOR)
    keep = var_names.intersection(net["target"])
    bm = pd.crosstab(net["source"], net["target"], values=net["weight"], aggfunc="first").fillna(0)
    bm = bm.loc[:, bm.columns.intersection(keep)]
    bm = bm.loc[bm.sum(axis=1) >= 10, :]
    bm = bm.loc[:, bm.sum(axis=0) >= 1]
    cand = list(bm.index)
    log["prior_tfs"], log["prior_targets"] = len(cand), int(bm.shape[1])
    log["prior_pmid_27984732_edges"] = int(net["PMID"].astype(str).str.contains("27984732").sum())
    tfinfo = []
    for tf in TFS9 + ["YY1"]:
        tfinfo.append(dict(tf=tf, in_prior_tfs=tf in cand, own_gene_measured=tf in var_names,
                           own_gene_in_scregulate_input=tf in bm.columns,
                           self_edge_in_collectri=bool(((net.source == tf) & (net.target == tf)).any()),
                           n_prior_targets_input=int((bm.loc[tf] != 0).sum()) if tf in cand else 0))
    tfinfo = pd.DataFrame(tfinfo)
    tfinfo.to_csv(RUN / "tf_prior_info.tsv", sep="\t", index=False)

    # --- load expression for needed cells (X = log-normalised values the methods received)
    need = sel | yy1 | ctrl_s2
    idx = np.where(need.values)[0]
    X = A.X[idx] if not sp.issparse(A.X) else A.X[idx]
    X = sp.csr_matrix(X)
    sub = obs.iloc[idx].copy()
    pns = sub["perturbation_name"].astype(str).values
    ctrl_sets = {"main": ctrl_main.values[idx], "S1_highmoi_noguide": ctrl_s1.values[idx],
                 "S2_highmoi_intergenic": ctrl_s2.values[idx]}
    kd_sets = {tf: (pns == f"{tf}+{tf}") for tf in TFS9}
    kd_sets["YY1"] = np.isin(pns, ["YY10+YY1", "YY1+YY10"])

    def col(gene):
        j = var_names.get_loc(gene)
        return np.asarray(X[:, j].todense()).ravel()

    # --- own-mRNA per TF (primary + sensitivities)
    rows = []
    for cs, cmask in ctrl_sets.items():
        for tf, kmask in kd_sets.items():
            if tf not in var_names:
                rows.append(dict(control_set=cs, tf=tf, measured=False)); continue
            st = own_stats(col(tf), kmask, cmask)
            rows.append(dict(control_set=cs, tf=tf, measured=True, **st))
    own = pd.DataFrame(rows)
    own.to_csv(RUN / "own_mrna_per_tf.tsv", sep="\t", index=False)

    # --- S4: TF identification among candidate TFs (scores built without the true-TF label)
    cand_meas = [t for t in cand if t in var_names]
    log["s4_candidates"] = dict(total=len(cand), measured=len(cand_meas), dropped_unmeasured=len(cand) - len(cand_meas))
    cmask = ctrl_sets["main"]
    Xc = X[:, [var_names.get_loc(t) for t in cand_meas]].toarray()
    units = [f"{tf}+{tf}" for tf in TFS9] + ["YY1(YY10+YY1)"]
    unit_mask = dict(zip(units, [kd_sets[t] for t in TFS9 + ["YY1"]]))

    def build(_expr, candidates):
        S = {}
        for u, m in unit_mask.items():
            y = np.r_[np.ones(m.sum()), np.zeros(cmask.sum())].astype(bool)
            S[u] = [cell_auroc(pd.Series(np.r_[Xc[m, k], Xc[cmask, k]]), pd.Series(y), -1) for k in range(len(candidates))]
        return pd.DataFrame(S, index=candidates)
    S = build(None, cand_meas)
    truth = dict(zip(units, TFS9 + ["YY1"]))
    log["s4_label_permutation_invariant"] = bool(label_permutation_invariant(build, None, cand_meas, truth, n_perm=3))
    S.to_csv(RUN / "s4_own_auroc_matrix.tsv.gz", sep="\t")
    s4 = []
    for u, tf in truth.items():
        r = rank_of_true(S[u], tf, +1)
        s4.append(dict(unit=u, tf=tf, **r))
    s4 = pd.DataFrame(s4)
    s4.to_csv(RUN / "s4_own_rank.tsv", sep="\t", index=False)

    # --- S5: decoupleR ULM (independent reimplementation) on the 9,439 pipeline cells
    import decoupler as dc
    pm = sel.values[idx]
    Ad = ad.AnnData(X=X[pm], obs=sub.iloc[np.where(pm)[0]][["perturbation_name"]].copy(), var=pd.DataFrame(index=var_names))
    netd = net[["source", "target", "weight"]].copy()
    dc.mt.ulm(Ad, net=netd, tmin=5, verbose=False)
    est = Ad.obsm["score_ulm"]
    pn_d = Ad.obs["perturbation_name"].astype(str).values
    dctl = pn_d == "control"
    drows = []
    for tf in TFS9:
        k = pn_d == f"{tf}+{tf}"
        if tf not in est.columns:
            drows.append(dict(tf=tf, in_ulm=False)); continue
        v = est[tf].values
        ma, mb = v[k].mean(), v[dctl].mean()
        drows.append(dict(tf=tf, in_ulm=True, n_kd=int(k.sum()), n_ctrl=int(dctl.sum()), mean_kd=ma, mean_ctrl=mb,
                          delta=ma - mb, lfc_ratio=np.log2(ma / mb) if (ma > 0 and mb > 0) else np.nan,
                          p_wilcoxon=mwu(v[k], v[dctl]),
                          auroc=float(cell_auroc(pd.Series(np.r_[v[k], v[dctl]]),
                                                 pd.Series(np.r_[np.ones(k.sum()), np.zeros(dctl.sum())].astype(bool)), -1)),
                          reported_delta=S6A["decoupleR"].get(tf), reported_lfc=S6B["decoupleR"].get(tf)))
    dres = pd.DataFrame(drows)
    dres.to_csv(RUN / "s5_decoupler_ulm.tsv", sep="\t", index=False)
    # post-hoc (docs/r4_prespec/c018.md 変更): decoupleR and own-mRNA AUROC with S1 controls
    # (High-MOI guide-less cells, a subset of the 9,439 pipeline cells)
    s1d = np.asarray(Ad.obs.index.str.split("_").str[1] == "ph14d") & dctl
    est[[t for t in TFS9 if t in est.columns]].assign(perturbation_name=pn_d, s1_control=s1d).to_csv(
        RUN / "s5_decoupler_ulm_scores.tsv.gz", sep="\t")
    prow = []
    for tf in TFS9:
        k = pn_d == f"{tf}+{tf}"
        y = pd.Series(np.r_[np.ones(k.sum()), np.zeros(s1d.sum())].astype(bool))
        v = est[tf].values
        xo = np.asarray(Ad[:, tf].X.todense()).ravel()
        prow.append(dict(tf=tf, control_set="S1_highmoi_noguide", n_kd=int(k.sum()), n_ctrl=int(s1d.sum()),
                         decoupler_delta=v[k].mean() - v[s1d].mean(), decoupler_p=mwu(v[k], v[s1d]),
                         decoupler_auroc=float(cell_auroc(pd.Series(np.r_[v[k], v[s1d]]), y, -1)),
                         own_auroc=float(cell_auroc(pd.Series(np.r_[xo[k], xo[s1d]]), y, -1))))
    pd.DataFrame(prow).to_csv(RUN / "posthoc_s1_decoupler_vs_own.tsv", sep="\t", index=False)
    print(pd.DataFrame(prow).to_string())

    log["runtime_s"] = round(time.time() - t0, 1)
    json.dump(log, open(RUN / "log.json", "w"), indent=1, default=str)
    print(json.dumps(log, indent=1, default=str))
    print(own.to_string()); print(s4.to_string()); print(dres.to_string()); print(tfinfo.to_string())


if __name__ == "__main__":
    main()
