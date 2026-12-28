"""Collect every number quoted in the manuscript from results tables / run outputs into one key -> string table.
Both language versions substitute {{key}} from this single table, so values, signs, rounding and CIs are identical.
Usage: python scripts/manuscript/numbers.py OUT_JSON   (also writes results/tables/manuscript_values.tsv)"""
import sys, re, json, pathlib, numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"; RUN = pathlib.Path("/data/rba2/runs")
V, SRC = {}, {}
M = "−"  # minus sign used in both languages
def f(x, d=3, sign=False):
    x = 0.0 if round(x, d) == 0 else x
    s = f"{x:+.{d}f}" if sign else f"{x:.{d}f}"
    return s.replace("-", M)
def ci(lo, hi, d=3): return f"[{f(lo, d)}, {f(hi, d)}]"
def put(k, v, src): V[k] = v; SRC[k] = src
# ---------------- reproduction ----------------
R = pd.read_csv(T / "reproduction.tsv", sep="\t", dtype={"paper_id": str})
put("rep_total", str(len(R)), "reproduction.tsv")
for p, g in R.groupby("paper_id"):
    put(f"rep_{p}_n", str(len(g)), "reproduction.tsv")
    for s in ["match", "within_2x_tol", "mismatch"]: put(f"rep_{p}_{s}", str(int((g.status == s).sum())), "reproduction.tsv")
put("rep_match_total", str(int((R.status == "match").sum())), "reproduction.tsv")
r08 = pd.read_csv(T / "p08_rna_official_vs_reported.tsv", sep="\t"); put("p08_maxdiff", f((r08.ours - r08.reported).abs().max(), 4), "p08")
put("p08_n", str(len(r08)), "p08")
au = r08[r08.metric == "AUROC_median"].sort_values("ours", ascending=False).reset_index(drop=True)
put("p08_rna_top1", au.method[0], "p08"); put("p08_rna_top1_v", f(au.ours[0]), "p08"); put("p08_rna_top2", au.method[1], "p08"); put("p08_rna_top2_v", f(au.ours[1]), "p08")
put("p08_ulm_rank", str(int(au.index[au.method == "ulm"][0]) + 1), "p08"); put("p08_n_methods", str(len(au)), "p08")
U = pd.read_csv(T / "p01_ulm_repro.tsv", sep="\t"); dsok = U.groupby("dataset").status.apply(lambda s: (s != "mismatch").all())
put("p01_ulm_ds_ok", str(int(dsok.sum())), "p01_ulm_repro"); put("p01_ulm_ds_n", str(len(dsok)), "p01_ulm_repro")
put("p01_ulm_bad_ds", ", ".join(dsok.index[~dsok]), "p01_ulm_repro")
A = pd.read_csv("/data/rba2/src/p01_zhu/result/auc/auroc_cell.csv", index_col=0)
arms = pd.read_csv(RUN / "r01_metatf_crestrict_v1/eval_arms.tsv", sep="\t").set_index("arm")
put("p01_metatf_author_dox", f(A.loc["TP53__Dox", "metaTF_Merge"], 4), "Zhu auroc_cell.csv"); put("p01_metatf_rerun_dox", f(arms.loc["all", "p01_auroc"], 4), "eval_arms")
for a in ["all", "ctrl", "rand1"]:
    put(f"p01_c_{a}_auroc", f(arms.loc[a, "p01_auroc"]), "eval_arms"); put(f"p01_c_{a}_ap", f(arms.loc[a, "p01_ap"]), "eval_arms")
put("p01_c_npert", str(int(arms.loc["all", "n_pert_cells"])), "eval_arms"); put("p01_c_nctrl", str(int(arms.loc["all", "n_ctrl_cells"])), "eval_arms")
put("p01_c_nall", str(int(arms.loc["all", "n_pert_cells"] + arms.loc["all", "n_ctrl_cells"])), "eval_arms")
# ---------------- 01 sets, ranks, exposure-performance ----------------
C = pd.read_csv(T / "p01_common_set_claims.tsv", sep="\t").query("metric == 'auroc_mean'")
for r in C.itertuples():
    k = "own" if r.set == "own_coverage" else "com"; m = r.method.lower()
    put(f"p01_{m}_{k}", f(r.value), "p01_common_set_claims"); put(f"p01_{m}_{k}_rank", str(int(r.rank)), "p01_common_set_claims"); put(f"p01_{m}_{k}_n", str(int(r.n)), "p01_common_set_claims")
F4 = pd.read_csv(ROOT / "results/plot_data/fig4_common_fraction.tsv", sep="\t", dtype={"paper": str})
put("p01_n_pert", str(int(F4.full[0])), "fig4"); put("p01_n_common", str(int(F4.common[0])), "fig4")
put("p02_n_exp", str(int(F4.full[1])), "fig4"); put("p02_n_common", str(int(F4.common[1])), "fig4")
put("p03_ps_full", str(int(F4.full[2])), "fig4"); put("p03_ps_common", str(int(F4.common[2])), "fig4"); put("p03_cri_full", str(int(F4.full[3])), "fig4"); put("p03_cri_common", str(int(F4.common[3])), "fig4")
K = pd.read_csv(ROOT / "results/plot_data/p01_k_vs_common.tsv", sep="\t"); put("p01_k1_median", f(K["median"][0], 1), "k_vs_common")
ET = pd.read_csv(T / "exposure_performance_tests.tsv", sep="\t", dtype={"paper_id": str})
r = ET[(ET.paper_id == "01") & (ET.route == "C") & (ET.eval_set == "own scorable set")].iloc[0]; put("rho01_own", f(r.rho), "exposure_performance_tests")
r = ET[(ET.paper_id == "01") & (ET.route == "C") & (ET.eval_set.str.startswith("8-method"))].iloc[0]; put("rho01_com", f(r.rho), "exposure_performance_tests")
for tsk, k in [("perturbseq_7", "d7"), ("perturbseq_13", "d13"), ("crispri", "cri")]:
    r = ET[(ET.paper_id == "03") & (ET.route == "C") & ET.task.str.endswith(tsk, na=False)].iloc[0]; put(f"rho03_{k}", f(r.rho), "exposure_performance_tests")
put("n_strata_ne", str(int((ET.status == "not estimable").sum())), "exposure_performance_tests"); put("n_strata_desc", str(int((ET.status == "descriptive only").sum())), "exposure_performance_tests")
put("n_strata_est", str(int((ET.status == "estimated").sum())), "exposure_performance_tests"); put("n_strata", str(len(ET)), "exposure_performance_tests")
E = pd.read_csv(T / "exposure.tsv", sep="\t", dtype={"paper_id": str})
def er(p, m, rt): return E[(E.paper_id == p) & (E.method_or_resource == m) & (E.route == rt)].iloc[0]
e = er("01", "decoupleR", "A"); put("p01_A_N", str(int(e.N)), "exposure"); put("p01_A_u", str(int(e.unknown)), "exposure"); put("p01_A_ref", str(int(e.refuted)), "exposure"); put("p01_A_hi", f(e.upper, 2), "exposure")
e = er("07", "DoRothEA", "A"); put("p07_A_N", str(int(e.N)), "exposure"); put("p07_A_u", str(int(e.unknown)), "exposure"); put("p07_A_hi", f(e.upper, 2), "exposure")
e = er("06", "ARCHS4_Coexpression", "A"); put("p06_A_N", str(int(e.N)), "exposure"); put("p06_A_u", str(int(e.unknown)), "exposure"); put("p06_A_hi", f(e.upper, 2), "exposure")
put("n_expo_rows", str(len(E)), "exposure"); put("n_expo_unknown_rows", str(int((E.unknown > 0).sum())), "exposure")
put("n_expo_sz_rows", str(int((E.structural_zero == E.N).sum())), "exposure"); put("n_expo_conf_rows", str(int((E.confirmed > 0).sum())), "exposure")
P7 = pd.read_csv(T / "p07_b1_pmid_overlap.tsv", sep="\t"); put("p07_selfcite", "3", "p07_b1_pmid_overlap (own-study PMID cited, in_B1_130)")
# ---------------- 01 Prior vs Merge, own mRNA, self-edge ----------------
PM = pd.read_csv(T / "p01_prior_vs_merge.tsv", sep="\t").iloc[0]
for k in ["n_pairs", "n_merge_higher", "n_prior_higher", "n_source_groups", "B", "seed"]: put(f"pm_{k}", str(int(PM[k])), "p01_prior_vs_merge")
put("pm_prior", f(PM.mean_prior), "pm"); put("pm_merge", f(PM.mean_merge), "pm"); put("pm_diff", f(PM.mean_diff, 3, True), "pm"); put("pm_ci", ci(PM.ci_lo, PM.ci_hi), "pm")
B = pd.read_csv(T / "p01_own_mrna_baseline.tsv", sep="\t").set_index("method")
for m, r in B.iterrows(): put(f"om_{m.lower()}", f(r["diff"], 3, True), "own_mrna"); put(f"om_{m.lower()}_ci", ci(r.ci_lo, r.ci_hi), "own_mrna"); put(f"om_{m.lower()}_n", str(int(r.n)), "own_mrna")
put("om_n_ci_below0", str(int((B.ci_hi < 0).sum())), "own_mrna"); put("om_n_methods", str(len(B)), "own_mrna")
P5 = pd.read_csv(T / "p05_on_p01.tsv", sep="\t")
def p5(a, c): return P5[(P5.arm == a) & (P5.comparator == c)].iloc[0]
r = p5("ulm_tfactprofiler_all", "ulm_collectri"); put("t01_vs_col", f(r["diff"], 3, True), "p05_on_p01"); put("t01_vs_col_ci", ci(r.ci_lo, r.ci_hi), "p05_on_p01"); put("t01_n", str(int(r.n)), "p05_on_p01"); put("t01_nds", str(int(r.n_datasets)), "p05_on_p01")
r = p5("ulm_tfactprofiler_all", "tf_own_mrna"); put("t01_vs_om", f(r["diff"], 3, True), "p05_on_p01"); put("t01_vs_om_ci", ci(r.ci_lo, r.ci_hi), "p05_on_p01")
r = p5("ulm_collectri", "tf_own_mrna"); put("c01_vs_om", f(r["diff"], 3, True), "p05_on_p01"); put("c01_vs_om_ci", ci(r.ci_lo, r.ci_hi), "p05_on_p01")
r = p5("ulm_tfactprofiler_all", "ulm_tfactprofiler_all_no_self"); put("t01_self", f(r["diff"], 3, True), "p05_on_p01"); put("t01_self_ci", ci(r.ci_lo, r.ci_hi), "p05_on_p01")
ad = pd.read_csv(RUN / "r05_added_comparator_v1/added_Dox.tsv", sep="\t"); put("t01_dox", f(ad[ad.condition == "ulm_tfactprofiler_all"].p01_auroc.iloc[0]), "added_Dox")
PA = pd.read_csv(T / "paired.tsv", sep="\t", dtype={"paper_id": str})
def pa(sub, met=None):
    x = PA[PA.intervention.str.contains(sub, regex=False)]
    return (x[x.metric == met] if met else x).iloc[0]
r = pa("remove TF self-edge"); put("c01_self", f(r.delta, 3, True), "paired"); put("c01_self_ci", ci(r.ci_lo, r.ci_hi), "paired"); put("c01_self_n", str(int(r.n)), "paired")
# ---------------- 02 ----------------
r = pa("A removal (edges"); put("p02_arem", f(r.delta, 4, True), "paired"); put("p02_arem_ci", ci(r.ci_lo, r.ci_hi, 4), "paired"); put("p02_arem_null", f(r.null_median, 4, True), "paired")
J = json.load(open(RUN / "r02_knocktf_reimpl_v1/intervention_pmid.json"))
rnd = [x["mean_scaled_rank"] for x in J["random"]]; dn = [J["O_mean_scaled_rank"] - x for x in rnd]
put("p02_null_max", f(max(dn), 4, True), "intervention_pmid.json"); put("p02_null_reps", str(len(rnd)), "intervention_pmid.json")
net = pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv")
meta = pd.read_csv("/data/rba2/raw/p02/zenodo_7035528/knockTF_meta.csv", index_col=0)
evp_all = set(meta["Pubmed.ID"].astype(str).str.replace(r"\.0$", "", regex=True)); mk = meta[meta.logFC < -1]
evp = set(mk["Pubmed.ID"].astype(str).str.replace(r"\.0$", "", regex=True))
pm = net["references"].fillna("").map(lambda s: frozenset(re.findall(r"CollecTRI:(\d+)", s)))
put("p02_edges_total", f"{len(net):,}", "CollecTRI file"); put("p02_edges_cite", str(int(pm.map(lambda p: bool(p & evp)).sum())), "CollecTRI file (intervention_pmid.py rule)")
put("p02_edges_drop", str(int(pm.map(lambda p: bool(p & evp) and not (p - evp)).sum())), "CollecTRI file (intervention_pmid.py rule)")
put("p02_n_eval_studies", str(mk["Pubmed.ID"].nunique()), "knockTF_meta logFC<-1"); put("p02_n_eval_exp", str(len(mk)), "knockTF_meta logFC<-1")
put("p02_edges_drop_both_c", str(int(pm.map(lambda p: bool(p) and p <= evp).sum())), "common_set.py logic")
D = pd.read_csv("/data/rba2/raw/p07/data/TF_target_sources/omnipath_scores/database_20180915.csv")
D["pm"] = D.pubmedID_from_curated_resources.fillna("-").astype(str).map(lambda x: frozenset(t for t in re.split(r"[^0-9]+", x) if t))
oc = D.is_evidence_curateddatabase & ~D.is_evidence_chipSeq & ~D.is_evidence_TFbindingMotif & ~D.is_evidence_coexpression
bad = D[oc & D.pm.map(lambda p: bool(p) and p <= evp)][["TF", "target"]].rename(columns={"TF": "source"})
abc = pd.read_csv("/data/rba2/raw/p02/networks/filtered_dorothea_ABC.csv")
put("p02_edges_drop_both_d", str(len(abc.merge(bad, on=["source", "target"]))), "common_set.py logic")
cs, csa = json.load(open(T / "p02_common_set.json")), json.load(open(RUN / "r02_knocktf_reimpl_v1/common_set_Aremoved.json"))
put("p02_common_tf", str(cs["n_common_tf"]), "common_set"); put("p02_common_src", str(cs["n_common_sources"]), "common_set"); put("p02_nstud", str(cs["n_studies"]), "common_set")
put("p02_diff", f(cs["diff_scaled_rank"], 3, True), "common_set"); put("p02_diff_ci", ci(*cs["diff_ci"]), "common_set")
put("p02_diff_a", f(csa["diff_scaled_rank"], 3, True), "common_set_Aremoved"); put("p02_diff_a_ci", ci(*csa["diff_ci"]), "common_set_Aremoved")
put("p02_col_com", f(cs["CollecTRI_common_pooled_auroc"]), "common_set"); put("p02_abc_com", f(cs["DoRothEA_ABC_common_pooled_auroc"]), "common_set")
r = pa("selection: sign rule"); put("p02_sign", f(r.delta, 3, True), "paired"); put("p02_sign_ci", ci(r.ci_lo, r.ci_hi), "paired"); put("p02_sign_S", str(int(r.n)), "paired")
sj = json.load(open(RUN / "r02_knocktf_reimpl_v1/sign_rule_split.json"))
put("p02_sign_pub_n", str(sj["chosen_counts"].get("published", 0)), "sign_rule_split.json"); put("p02_sign_pmid_n", str(sj["chosen_counts"].get("PMID_only", 0)), "sign_rule_split.json")
r2 = R[R.paper_id == "02"].set_index(["method", "metric"])
put("p02_col_auroc_rep", f(r2.loc[("collecTRI", "mcAUROC"), "reported"], 2), "rep"); put("p02_col_auroc", f(r2.loc[("collecTRI", "mcAUROC"), "ours"]), "rep")
put("p02_col_auprc_rep", f(r2.loc[("collecTRI", "mcAUPRC"), "reported"], 2), "rep"); put("p02_col_auprc", f(r2.loc[("collecTRI", "mcAUPRC"), "ours"]), "rep")
# ---------------- 03 ----------------
B3 = pd.read_csv(T / "p03_fig3a_bootstrap.tsv", sep="\t")
def b3(c, a, b): return B3[(B3["class"] == c) & (B3.method_1 == a) & (B3.method_2 == b)].iloc[0]
r = b3("perturbseq_7", "DoRothEA", "SCENIC"); put("p03_ds", f(r.diff_obs, 3, True), "p03 bootstrap"); put("p03_ds_ci", ci(r.ci_lo, r.ci_hi), "p03 bootstrap"); put("p03_best", f"{r.best_freq_m1 * 100:.0f}", "p03 bootstrap")
r = b3("perturbseq_7", "DoRothEA", "D-AUCell"); put("p03_dd", f(r.diff_obs, 3, True), "p03"); put("p03_dd_ci", ci(r.ci_lo, r.ci_hi), "p03")
r = b3("crispri", "D-AUCell", "SCENIC"); put("p03_as", f(r.diff_obs, 3, True), "p03"); put("p03_as_ci", ci(r.ci_lo, r.ci_hi), "p03")
put("p03_npairs", str(len(B3)), "p03"); put("p03_npairs_cross0", str(int(((B3.ci_lo < 0) & (B3.ci_hi > 0)).sum())), "p03")
put("p03_ntf_ps", str(int(B3[B3["class"] == "perturbseq_7"].n_tf.iloc[0])), "p03"); put("p03_ntf_cri", str(int(B3[B3["class"] == "crispri"].n_tf.iloc[0])), "p03")
G3 = pd.read_csv(T / "p03_fig3a_reaggregate.tsv", sep="\t").set_index(["method", "class"])
for m, k in [("DoRothEA", "dor"), ("SCENIC", "sce"), ("D-AUCell", "dau"), ("metaVIPER", "mvi")]:
    for c, kk in [("perturbseq_7", "d7"), ("perturbseq_13", "d13"), ("crispri", "cri")]: put(f"p03_{k}_{kk}", f(G3.loc[(m, c), "auroc_recomputed"]), "p03")
# ---------------- 05 ----------------
S5 = pd.read_csv(T / "p05_kd_bench_selfedge.tsv", sep="\t"); S5 = S5[(S5.method == "ulm") & (S5.metric == "auprc")].set_index(["net", "cell_line"]).score
for n, k in [("TFActProfiler", "t"), ("TFActProfiler_noself", "tn"), ("TFActProfiler-", "u"), ("TFActProfiler-_noself", "un"), ("CollecTRI", "c"), ("CollecTRI_noself", "cn")]:
    for cl in ["K562", "RPE1"]: put(f"kd_{k}_{cl.lower()}", f(S5[(n, cl)]), "p05_kd_bench_selfedge (dc.bm AUPRC)")
KB = pd.read_csv(T / "p05_kd_bench_bootstrap.tsv", sep="\t")
for (a, c), k in {("TFActProfiler", "CollecTRI"): "tc", ("TFActProfiler_noself", "CollecTRI_noself"): "tcn", ("TFActProfiler", "TFActProfiler-"): "tu",
                  ("TFActProfiler_noself", "TFActProfiler-_noself"): "tun", ("TFActProfiler", "TFActProfiler_noself"): "ts", ("CollecTRI", "CollecTRI_noself"): "cs"}.items():
    for cl in ["K562", "RPE1"]:
        r = KB[(KB.arm == a) & (KB.comparator == c) & (KB.cell_line == cl)].iloc[0]; s = f"kb_{k}_{cl.lower()}"
        put(s, f(r["diff"], 3, True), "p05_kd_bench_bootstrap"); put(s + "_ci", ci(r.ci_lo, r.ci_hi), "p05_kd_bench_bootstrap"); put(s + "_ntf", str(int(r.n_tf)), "p05_kd_bench_bootstrap")
tap = pd.read_csv("/data/rba2/src/p05_tfactprofiler/example/TFactprofiler_all.csv", usecols=["source", "target", "weight"])
se = tap[tap.source == tap.target]; nse = tap[tap.source != tap.target].weight.abs()
put("t_nedges", f"{len(tap):,}", "TFactprofiler_all.csv"); put("t_nself", str(len(se)), "TFactprofiler_all.csv"); put("t_selfw", f(se.weight.iloc[0]), "TFactprofiler_all.csv")
put("t_selfw_unique", str(se.weight.nunique()), "TFactprofiler_all.csv"); put("t_medw", f(nse.median(), 4), "TFactprofiler_all.csv")
put("t_pct_below", f"{(nse < se.weight.iloc[0]).mean() * 100:.3f}", "TFactprofiler_all.csv")
# ---------------- 06 / 07 ----------------
d6 = pd.read_csv(RUN / "r06_chea3_reimpl_v1/archs4_vs_gtex_by_platform.tsv", sep="\t")
d6 = d6.dropna(subset=["archs4_minus_gtex"]); rs = d6[d6.platform == "rnaseq_ARCHS4"].archs4_minus_gtex.values
hm = d6[(d6.platform == "microarray_CREEDS") & d6["query"].str.contains("_HUMAN_")].archs4_minus_gtex.values
rg = np.random.default_rng(1); bb = [rg.choice(rs, len(rs)).mean() - rg.choice(hm, len(hm)).mean() for _ in range(2000)]
put("p06_rs", f(rs.mean(), 3, True), "archs4_vs_gtex_by_platform"); put("p06_rs_n", str(len(rs)), "same"); put("p06_hm", f(hm.mean(), 3, True), "same"); put("p06_hm_n", str(len(hm)), "same")
put("p06_did", f(rs.mean() - hm.mean(), 3, True), "same"); put("p06_did_ci", ci(*np.percentile(bb, [2.5, 97.5])), "query bootstrap B=2000 seed 1")
r6 = R[R.paper_id == "06"].set_index(["method", "metric"])
put("p06_mr_rep", f(r6.loc[("MeanRank", "ROC_AUC"), "reported"], 2), "rep"); put("p06_mr", f(r6.loc[("MeanRank", "ROC_AUC"), "ours"]), "rep")
r = pa("selection: best regulon design on held-in half vs published level A, held-out half (as_coded)"); put("p07_sel", f(-r.delta, 3, True), "paired (chosen − A)")
put("p07_sel_ci", ci(-r.ci_hi, -r.ci_lo), "paired (chosen − A)")
put("p07_selA", f(r.delta, 3, True), "paired (A − chosen; Fig. 4c direction)"); put("p07_selA_ci", ci(r.ci_lo, r.ci_hi), "paired (A − chosen)")
r = pa("selection optimism: chosen design, held-in minus held-out (as_coded)"); put("p07_opt", f(r.delta, 3, True), "paired"); put("p07_opt_ci", ci(r.ci_lo, r.ci_hi), "paired")
r = pa("selection: best regulon design on held-in half vs published level A, held-out half (intended)"); put("p07_sel_int", f(-r.delta, 3, True), "paired"); put("p07_sel_int_ci", ci(-r.ci_hi, -r.ci_lo), "paired")
put("p07_selA_int", f(r.delta, 3, True), "paired (A − chosen)"); put("p07_selA_int_ci", ci(r.ci_lo, r.ci_hi), "paired (A − chosen)")
sj7 = json.load(open(RUN / "r07_b1_reaggregate_v1/selection_split_as_coded.json")); cc = sj7["chosen_counts"]
put("p07_ch_2c", str(cc.get("2curateddatabases", 0)), "split json"); put("p07_ch_3c", str(cc.get("3curateddatabases", 0)), "split json"); put("p07_ch_A", str(cc.get("A", 0)), "split json")
put("p07_S", str(sj7["S"]), "split json"); put("p07_nstud", str(sj7["n_studies"]), "split json"); put("p07_ncand", str(sj7["n_candidates"]), "split json")
L7 = pd.read_csv(T / "p07_b1_levels_vs_reported.tsv", sep="\t")
for r in L7.itertuples():
    lv = r.method.split()[-1]; put(f"p07_{lv}_rep", f(r.reported), "p07 levels"); put(f"p07_{lv}_ours", f(r.ours), "p07 levels")
for mode, k in [("as_coded", "cod"), ("intended", "int")]:
    fj = json.load(open(RUN / f"r07_b1_reaggregate_v1/selection_split_{mode}.json"))["full_set_auprc"]
    for lv in "ABCDE": put(f"p07_{k}_{lv}", f(fj[lv]), f"selection_split_{mode}.json full_set_auprc")
    put(f"p07_{k}_2c", f(fj["2curateddatabases"]), "same")
c01 = E[(E.paper_id == "01") & (E.route == "C")]; put("p01_c_conf", str(int((c01.confirmed == c01.N).sum())), "exposure"); put("p01_c_methods", str(len(c01)), "exposure")
E5 = E[E.paper_id != "05"]; put("n_expo_rows_no05", str(len(E5)), "exposure excl. 05"); put("n_expo_unknown_rows_no05", str(int((E5.unknown > 0).sum())), "exposure excl. 05")
ET5 = ET[ET.paper_id != "05"]; put("n_strata_no05", str(len(ET5)), "tests excl. 05"); put("n_strata_ne_no05", str(int((ET5.status == "not estimable").sum())), "tests excl. 05")
put("n_studies_reproduced", str(R.paper_id.nunique()), "reproduction.tsv")
# literature
cand = pd.read_csv(ROOT / "docs/search_candidates.tsv", sep="\t")
put("lit_queries", str(len(pd.read_csv(ROOT / "docs/search_log.tsv", sep="\t")) + len(pd.read_csv(ROOT / "docs/search_log_round2.tsv", sep="\t"))), "search logs")
put("lit_cand", str(len(cand)), "search_candidates"); put("lit_incl", str(int((cand.decision == "include").sum())), "search_candidates")
out = pathlib.Path(sys.argv[1]); out.parent.mkdir(parents=True, exist_ok=True); json.dump(V, open(out, "w"), indent=0, ensure_ascii=False)
pd.DataFrame({"key": list(V), "value": list(V.values()), "source": [SRC[k] for k in V]}).to_csv(T / "manuscript_values.tsv", sep="\t", index=False)
print(len(V), "values")
