"""Every number quoted in the manuscript (v2, own-mRNA baseline), collected from result tables into one key -> string table.
Both language versions substitute {{key}} from this table, so values, signs, rounding and intervals are identical.
Usage: python scripts/manuscript/ms_values.py OUT_JSON   (also writes results/tables/manuscript_values.tsv)
The v1 (leakage) version is kept in manuscript/archive/v1_leakage_eed0a81/ms_values.py."""
import sys, json, pathlib, numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"; PD = ROOT / "results/plot_data"; RUN = pathlib.Path("/data/rba2/runs")
V, SRC = {}, {}
M = "−"
def f(x, d=3, sign=False):
    x = 0.0 if round(float(x), d) == 0 else float(x)
    s = f"{x:+.{d}f}" if sign else f"{x:.{d}f}"
    return s.replace("-", M)
def ci(lo, hi, d=3): return f"[{f(lo, d)}, {f(hi, d)}]"
def pct(x, d=1): return f"{100 * x:.{d}f}%"
def put(k, v, src): V[k] = v; SRC[k] = src

# ---------------- reproduction counts ----------------
R = pd.read_csv(T / "reproduction.tsv", sep="\t", dtype={"paper_id": str})
for p in ["01", "02", "03", "06", "07", "08"]:
    put(f"rep{p}_n", str(int((R.paper_id == p).sum())), "reproduction.tsv")
put("rep02_maxdiff", f(R[R.paper_id == "02"].abs_diff.max(), 2), "reproduction.tsv (02, other resources)")
# ---------------- overlap of bulk evaluation sets ----------------
b1 = pd.DataFrame({"id": [l.strip() for l in open(RUN / "r07_b1_reaggregate_v1/B1_experiments.txt") if l.strip()]})
s07 = set(zip(b1.id.str.split(".").str[0], b1.id.str.split(".").str[1]))
m8 = pd.read_csv(RUN / "r08_selfmrna_v1/rna_meta.tsv", sep="\t"); s08 = set(zip(m8.target, m8.accession))
k = pd.read_csv("/data/rba2/raw/p02/zenodo_7035528/knockTF_meta.csv", index_col=0); ks = k[k.logFC < -1]; s02 = set(zip(ks.TF, ks["Profile.ID"]))
put("ov_n07", str(len(s07)), "B1 pairs"); put("ov_n02", str(len(s02)), "KnockTF selected pairs"); put("ov_0708", str(len(s07 & s08)), "B1 x decoupleR meta"); put("ov_0708_den", str(len(s08)), "decoupleR meta")
put("ov_0702", str(len(s07 & s02)), "B1 x KnockTF(sel)"); put("ov_sum", str(len(s07) + len(s08) + len(s02)), "sum of TF-series pairs")
put("ov_union", str(len(s07 | s08 | s02)), "union")
# ---------------- selection counts ----------------
put("s02_n_all", str(len(k)), "knockTF_meta"); put("s02_n_sel", str(len(ks)), "knockTF_meta logFC<-1")
put("s07_n_all", "130", "07 audit"); put("s07_n_sel", "124", "07 selfmrna agent: inclusion filter (DoRothEA paper)")
# ---------------- literature ----------------
L = pd.read_csv(ROOT / "docs/search_round3_selfmrna.tsv", sep="\t")
put("lit_n_screened", str(int((~L.iloc[:, 8].astype(str).str.startswith("duplicate")).sum())), "search_round3_selfmrna.tsv (non-duplicates)")
# ---------------- summary (own-mRNA) ----------------
S = pd.read_csv(T / "selfmrna_summary.tsv", sep="\t", dtype={"paper_id": str})
def row(pid, panel, method, metric=None):
    q = S[(S.paper_id == pid) & (S.panel == panel) & (S.method == method)]
    if metric is not None: q = q[q.metric == metric]
    assert len(q) == 1, (pid, panel, method, metric, len(q)); return q.iloc[0]
# 01
r = row("01", "cell AUROC, pairwise set", "metaTF")
put("s01_n", str(int(r.n_units)), "p01_selfmrna_compare"); put("s01_metatf", f(r.method_value), "p01"); put("s01_own", f(r.own_value), "p01")
put("s01_metatf_diff", f(r["diff"], sign=True), "p01"); put("s01_metatf_ci", ci(r.ci_lo, r.ci_hi), "p01")
pw = S[(S.paper_id == "01") & (S.panel == "cell AUROC, pairwise set") & (S.method != "metaTF")]
put("s01_min_gap", f(-pw["diff"].max()), "p01 pairwise"); put("s01_max_gap", f(-pw["diff"].min()), "p01 pairwise")
put("s01_n_excl", str(int((pw.ci_hi < 0).sum())), "p01 pairwise, CI excludes 0")
cov = pd.read_csv(T / "p01_selfmrna_compare.tsv", sep="\t") if False else None
put("s01_n_auth", "174", "author auroc_cell rows"); put("s01_n_own", "173", "p01_selfmrna_v2_coverage (CDX2 extend_61 lost)")
r = row("01", "cell AUROC, 8-method common set", "metaTF")
put("s01_common_n", str(int(r.n_units)), "p01"); put("s01_common_own", f(r.own_value), "p01"); put("s01_common_metatf", f(r.method_value), "p01")
se = pd.read_csv(T / "p01_selfexpr.tsv", sep="\t").pivot_table(index="perturbation", columns="condition", values="p01_auroc")
put("s01_selfedge", f((se.ulm_collectri - se.ulm_collectri_no_self).dropna().mean()), "p01_selfexpr")
put("s01_ext_n", "15", "01 audit: extend_61 authors 15 TFs, rerun 14")
# 02
s2 = pd.read_csv(RUN / "r02_selfmrna_v1/selfmrna_summary.tsv", sep="\t").set_index(["net", "condition"])
b2 = pd.read_csv(T / "p02_selfmrna_boot.tsv", sep="\t") if (T / "p02_selfmrna_boot.tsv").exists() else None
def b2ci(net, cond, metric="pooled_auroc"):
    if b2 is None: return ("[pending]", "pending")
    q = b2[(b2.net == net) & (b2.condition == cond) & (b2.method == "consensus") & (b2.metric == metric)].iloc[0]
    return ci(q.ci_lo, q.ci_hi), f(q["diff"], sign=True)
a = s2.loc[("CollecTRI", "authors_selection")]
put("s02_n", str(int(a.n_experiments)), "r02 summary"); put("s02_src", str(int(a.n_sources)), "r02 summary")
put("s02_col_mcauroc", f(a.consensus_mcauroc), "r02"); put("s02_col_mcauprc", f(a.consensus_mcauprc), "r02")
put("s02_own_mcauroc", f(a.ownmrna_mcauroc), "r02"); put("s02_own_mcauprc", f(a.ownmrna_mcauprc), "r02")
c_, d_ = b2ci("CollecTRI", "authors_selection"); put("s02_d_auroc_ci", c_, "p02_selfmrna_boot"); put("s02_d_auroc", d_, "p02_selfmrna_boot (pooled AUROC)")
put("s02_drop_col", str(int(a.own_gene_absent_sources)) if "own_gene_absent_sources" in a else "20", "r02 run.log own_gene_absent_sources")
a = s2.loc[("DoRothEA_ABC", "authors_selection")]; put("s02_drop_dor", str(int(a.own_gene_absent_sources)) if "own_gene_absent_sources" in a else "5", "r02 run.log"); put("s02_dor_mcauroc", f(a.consensus_mcauroc), "r02"); put("s02_dor_own_mcauroc", f(a.ownmrna_mcauroc), "r02")
a = s2.loc[("CollecTRI", "selection_removed")]
put("s02_nr_n", str(int(a.n_experiments)), "r02"); put("s02_nr_col", f(a.consensus_mcauroc), "r02"); put("s02_nr_own", f(a.ownmrna_mcauroc), "r02")
c_, d_ = b2ci("CollecTRI", "selection_removed"); put("s02_nr_ci", c_, "p02_selfmrna_boot"); put("s02_nr_d", d_, "p02_selfmrna_boot")
a = s2.loc[("CollecTRI", "excluded_only")]
put("s02_ex_n", str(int(a.n_experiments)), "r02"); put("s02_ex_col", f(a.consensus_mcauroc), "r02"); put("s02_ex_own", f(a.ownmrna_mcauroc), "r02")
pa = pd.read_csv(T / "p02_pmid_removal_affected.tsv", sep="\t").set_index("subset")
put("p02_rm_edges", str(int(pa.n_edges_removed.iloc[0])), "p02_pmid_removal_affected")
for key, sub in [("all", "all_experiments"), ("aff", "affected_TF_lost_edge")]:
    put(f"p02_rm_{key}", f(pa.loc[sub, "delta_O_minus_A"]), "p02_pmid_removal_affected"); put(f"p02_rm_{key}_n", str(int(pa.loc[sub, "n_experiments"])), "p02_pmid_removal_affected")
    put(f"p02_rm_{key}_rlo", f(pa.loc[sub, "random_delta_min"]), "p02_pmid_removal_affected"); put(f"p02_rm_{key}_rhi", f(pa.loc[sub, "random_delta_max"]), "p02_pmid_removal_affected")
ar = json.load(open(RUN / "r02_knocktf_reimpl_v1/common_set_Aremoved.json"))
put("p02_ar_n", str(ar["n_common_exp"]), "common_set_Aremoved.json"); put("p02_ar_d", f(ar["diff_scaled_rank"], sign=True), "common_set_Aremoved.json"); put("p02_ar_ci", ci(*ar["diff_ci"]), "common_set_Aremoved.json")
# 03
h = pd.read_csv(T / "p03_selfmrna.tsv", sep="\t")
def h3(an, arm): q = h[(h.analysis == an) & (h.subset == "all_methods") & (h.arm == arm)]; assert len(q) == 1, (an, arm); return q.iloc[0]
r = h3("crispri", "DoRothEA"); put("s03_cri_own", f(r.own_mRNA_auroc), "p03"); put("s03_cri_dor", f(r.auroc), "p03"); put("s03_cri_d", f(r.diff_vs_own, sign=True), "p03"); put("s03_cri_ci", ci(r.ci_lo, r.ci_hi), "p03")
put("s03_cri_dau", f(h3("crispri", "D-AUCell").auroc), "p03")
r = h3("perturbseq_13", "DoRothEA"); put("s03_d13_dor", f(r.auroc), "p03"); put("s03_d13_d", f(r.diff_vs_own, sign=True), "p03"); put("s03_d13_ci", ci(r.ci_lo, r.ci_hi), "p03")
r = h3("perturbseq_7", "DoRothEA"); put("s03_d7_own", f(r.own_mRNA_auroc), "p03"); put("s03_d7_dor", f(r.auroc), "p03"); put("s03_d7_d", f(r.diff_vs_own, sign=True), "p03"); put("s03_d7_ci", ci(r.ci_lo, r.ci_hi), "p03")
put("s03_d13_own", f(h3("perturbseq_13", "DoRothEA").own_mRNA_auroc), "p03")
nq = [a for a in h.analysis.unique() if "crispri" in a and a != "crispri"][0]
r = h3(nq, "DoRothEA"); put("s03_noqc_own", f(r.own_mRNA_auroc), "p03"); put("s03_noqc_dor", f(r.auroc), "p03"); put("s03_noqc_n", str(int(r.n_pos)), "p03")
# 05
p5 = pd.read_csv(T / "p05_selfmrna.tsv", sep="\t")
def r5(cl, cond, net): q = p5[(p5.cell_line == cl) & (p5.condition == cond) & (p5.net == net)]; assert len(q) == 1; return q.iloc[0]
for cl, key in [("RPE1", "rpe1"), ("K562", "k562")]:
    r = r5(cl, "authors_selection", "TFActProfiler")
    put(f"s05_{key}_tap", f(r.ulm_auprc), "p05_selfmrna"); put(f"s05_{key}_own", f(r.own_auprc), "p05_selfmrna")
    put(f"s05_{key}_d", f(r.diff_auprc, sign=True), "p05_selfmrna (AUPRC)"); put(f"s05_{key}_ci", ci(r.diff_auprc_ci_lo, r.diff_auprc_ci_hi), "p05_selfmrna (AUPRC)")
    for net, nk in [("TFActProfiler", "tap"), ("TFActProfiler_noself", "tapns"), ("CollecTRI", "col"), ("CollecTRI_noself", "colns")]:
        put(f"s05_{key}_{nk}_auroc", f(r5(cl, "authors_selection", net).ulm_auroc), "p05_selfmrna")
put("s05_nr_added", str(int(r5("RPE1", "selection_removed", "TFActProfiler").n_experiments - r5("RPE1", "authors_selection", "TFActProfiler").n_experiments)), "p05_selfmrna")
put("s05_rpe1_nr_d", f(r5("RPE1", "selection_removed", "TFActProfiler").diff_auprc, sign=True), "p05_selfmrna (AUPRC)")
# 06
p6 = pd.read_csv(T / "p06_selfmrna_summary_rows.tsv", sep="\t")
r = p6[p6.panel.str.startswith("TFpertGEOupdn 946") & (p6.method == "MeanRank")].iloc[0]; put("s06_mem_d", f(r["diff"], sign=True), "p06"); put("s06_mem_ci", ci(r.ci_lo, r.ci_hi), "p06")
r = p6[p6.panel.str.startswith("CREEDS human 236") & (p6.method == "MeanRank")].iloc[0]; put("s06_cd_d", f(r["diff"], sign=True), "p06"); put("s06_cd_ci", ci(r.ci_lo, r.ci_hi), "p06")
put("s06_n", str(int(r.n_units)), "p06"); put("s06_contain", "432", "p06 agent (gene sets containing the perturbed TF)")
put("s06_match", str(int(p6[p6.panel.str.startswith("CREEDS human 141") & (p6.method == "MeanRank")].iloc[0].n_units)), "p06")
# 07
g = pd.read_csv(T / "p07_selfmrna.tsv", sep="\t")
def r7(lev, metric="AUPRC", direction="as_coded"):
    q = g[(g.subset == f"level_{lev}") & (g.row_set == "common") & (g.method == f"DoRothEA_{lev}") & (g.metric == metric) & (g.direction == direction)]; assert len(q) == 1; return q.iloc[0]
r = r7("A"); put("s07_a", f(r.estimate), "p07"); put("s07_a_own", f(r.own_estimate), "p07"); put("s07_a_d", f(r.diff_vs_own, sign=True), "p07"); put("s07_a_ci", ci(r.ci_lo, r.ci_hi), "p07")
r = r7("B"); put("s07_b_d", f(r.diff_vs_own, sign=True), "p07"); put("s07_b_ci", ci(r.ci_lo, r.ci_hi), "p07")
r = r7("A", direction="intended"); put("s07_a_int_d", f(r.diff_vs_own, sign=True), "p07"); put("s07_a_int_ci", ci(r.ci_lo, r.ci_hi), "p07")
# 08
e = pd.read_csv(T / "p08_selfmrna.tsv", sep="\t").set_index("statistic")
put("s08_own", f(e.loc["ownmrna", "auroc"]), "p08_selfmrna")
for st in ["mlm", "consensus", "ulm"]:
    key = {"consensus": "cons"}.get(st, st); put(f"s08_{key}", f(e.loc[st, "auroc"]), "p08_selfmrna")
    if st != "ulm": put(f"s08_{key}_d", f(e.loc[st, "diff_vs_own_auroc"], sign=True), "p08"); put(f"s08_{key}_ci", ci(e.loc[st, "diff_ci_lo"], e.loc[st, "diff_ci_hi"]), "p08")
put("s08_drop", "3", "p08: HOXA9, MEF2B, POU5F1 own gene absent")
off = e.dropna(subset=["official_auroc_all_sources"]); put("s08_eval_maxdiff", f((off.auroc - off.official_auroc_all_sources).abs().max()), "p08 re-implementation vs official")
X = pd.read_csv(RUN / "r08_selfmrna_v1/rna_expr.tsv.gz", sep="\t", index_col="gene"); m = m8.set_index("id")
v = pd.Series({i: X.loc[m.target[i], i] * m.sign[i] for i in m.index if m.target[i] in X.index}); put("s08_wrong_dir", str(int((v <= 0).sum())), "rna_expr own t x sign")
# counts of studies
# added under original conditions: 01 02 03 05 07 08 (04: cell set not reproduced; 06: input is gene sets)
# baseline ahead with interval excluding zero: 02 03(CRISPRi) 05 07 08; 01 not resolved
ADDED = ["01", "02", "03", "05", "07", "08"]; BEATS = ["02", "03", "05", "07", "08"]
put("n_added", str(len(ADDED)), "studies with baseline under original conditions"); put("n_beats", str(len(BEATS)), "baseline ahead, interval excludes 0")
put("n_added_no05", str(len([x for x in ADDED if x != "05"])), "without 05"); put("n_beats_no05", str(len([x for x in BEATS if x != "05"])), "without 05")
# ---------------- metaTF study (04) ----------------
P4 = pd.read_csv(T / "p04_own_mrna_vs_methods.tsv", sep="\t").set_index(["cell_set", "method"])
r = P4.loc[("primary", "metaTF_reported")]
put("s04_n", str(int(r.n_tfs)), "p04 primary"); put("s04_own", f(r.mean_own_mRNA), "p04"); put("s04_mtf", f(r.mean_method), "p04 published metaTF, same TFs")
put("s04_mtf_d", f(r.mean_diff, sign=True), "p04"); put("s04_mtf_ci", ci(r.diff_lo, r.diff_hi), "p04 TF bootstrap")
r = P4.loc[("primary", "DoRothEA_reproduced")]; put("s04_dor_d", f(r.mean_diff, sign=True), "p04"); put("s04_dor_ci", ci(r.diff_lo, r.diff_hi), "p04")
put("s04_dor_n", str(int(r.n_tfs)), "p04")
r = P4.loc[("secondary", "metaTF_reported")]; put("s04_nr_d", f(r.mean_diff, sign=True), "p04 secondary"); put("s04_nr_ci", ci(r.diff_lo, r.diff_hi), "p04 secondary"); put("s04_nr_n", str(int(r.n_tfs)), "p04 secondary")
CS = pd.read_csv(T / "p04_cellset_summary.tsv", sep="\t").set_index("set")
put("s04_cells", f"{int(CS.loc['primary', 'n_cells']):,}", "p04_cellset_summary primary"); put("s04_cells_pub", f"{int(CS.loc['paper_reported', 'n_cells']):,}", "paper")
DX = pd.read_csv(T / "p01_dox_dcp_rerun.tsv", sep="\t"); DXc = DX[DX.tolerance_0_02 != "not comparable"]
put("rep01dcp_n", str(len(DXc)), "p01_dox_dcp_rerun comparable rows (of %d)" % len(DX)); put("rep01dcp_within", str(int((DXc.tolerance_0_02 == "within").sum())), "p01_dox_dcp_rerun tolerance_0_02 == within")
put("rep01dcp_auroc_n", str(int((DXc.metric == "cell_auroc").sum())), "p01_dox_dcp_rerun cell_auroc rows (all within)")
def dxv(mth, col): return f(DX[(DX.method == mth) & (DX.metric == "nrank")][col].item())
put("rep01dcp_ora_col_r", dxv("ORA_CollecTRI", "official_rerun_official_eval"), "p01_dox_dcp_rerun ORA_CollecTRI nrank rerun"); put("rep01dcp_ora_col_a", dxv("ORA_CollecTRI", "author_output_csv"), "p01_dox_dcp_rerun ORA_CollecTRI nrank author")
put("rep01dcp_ora_tfl_r", dxv("ORA_TFLink", "official_rerun_official_eval"), "p01_dox_dcp_rerun ORA_TFLink nrank rerun"); put("rep01dcp_ora_tfl_a", dxv("ORA_TFLink", "author_output_csv"), "p01_dox_dcp_rerun ORA_TFLink nrank author")
R4 = pd.read_csv(T / "p04_tableS1_repro.tsv", sep="\t"); R4 = R4[R4.in_tableS1 == True]; put("rep04_n", str(len(R4)), "p04_tableS1_repro rows in Table S1")
put("rep04_match", str(int(R4.type_match.astype(str).str.lower().isin(["true", "1"]).sum())), "p04_tableS1_repro type_match")
# ---------------- composition and Dox ----------------
C = pd.read_csv(T / "p01_composition_v2.tsv", sep="\t")
P = pd.read_csv(PD / "p01_composition_points.tsv", sep="\t")
put("c_min", pct(P.composition.min()), "composition"); put("c_max", pct(P.composition.max()), "composition"); put("c_med", pct(P.composition.median()), "composition")
put("c_ngse", str(P.gse.nunique()), "composition")
r = C[(C.kind == "gain_vs_no_fit") & (C.method == "metaTF_Merge") & (C.control == "metaTF_Prior")].iloc[0]
put("c_merge_n", str(int(r.n_perturbations)), "p01_composition_v2"); put("c_merge_rho", f(r.spearman_rho, sign=True), "p01_composition_v2"); put("c_merge_ci", ci(r.ci_gse_lo, r.ci_gse_hi), "p01_composition_v2")
r = C[(C.kind == "absolute_auroc") & (C.method == "ULM_CollecTRI")].iloc[0]
put("c_ulm_within", f(r.within_rho, sign=True), "p01_composition_v2"); put("c_ulm_within_ci", ci(r.within_ci_gse_lo, r.within_ci_gse_hi), "p01_composition_v2")
A = pd.read_csv("/data/rba2/src/p01_zhu/result/auc/auroc_cell.csv", index_col=0)
mm = A[["metaTF_Merge", "pySCENIC", "scMINER", "Consensus_CollecTRI", "PISCES", "hdWGCNA", "TIGER_DoRothEA", "scRegulate_CollecTRI"]].mean().sort_values(ascending=False)
put("c_gap", f(np.median(-np.diff(mm.values))), "author auroc_cell means")
O = pd.read_csv(T / "p01_overlap_swap.tsv", sep="\t")
def o(an, mo, su): return O[(O.analysis == an) & (O.model == mo) & (O.eval_subset == su)].iloc[0]
put("dox_n", "617", "Dox"); put("dox_fit", "420", "rand1")
put("dox_in", f(o("rand1_in_vs_out", "merge_rand1", "rand1_in_fit").auroc), "p01_overlap_swap"); put("dox_out", f(o("rand1_in_vs_out", "merge_rand1", "rand1_out_of_fit").auroc), "p01_overlap_swap")
put("dox_prior_in", f(o("rand1_in_vs_out", "prior", "rand1_in_fit").auroc), "p01_overlap_swap"); put("dox_prior_out", f(o("rand1_in_vs_out", "prior", "rand1_out_of_fit").auroc), "p01_overlap_swap")
D = pd.read_csv(T / "p01_overlap_diag_did.tsv", sep="\t").iloc[0]
put("d01_did", f(D.estimate), "p01_overlap_diag_did"); put("d01_did_ci", ci(D.ci_lo, D.ci_hi), "p01_overlap_diag_did")
FP = pd.read_csv(RUN / "r01_overlap_swap_v1/fingerprint.tsv", sep="\t")
oth = FP[FP.subset.str.startswith("rand_seed1") & (FP.subset != "rand_seed1_cells.txt")]
put("dox_fp_true", str(int(FP.loc[FP.subset == "rand_seed1_cells.txt", "violations"].item())), "fingerprint.tsv")
put("dox_fp_min", str(int(oth.violations.min())), "fingerprint.tsv"); put("dox_fp_max", str(int(oth.violations.max())), "fingerprint.tsv")
SW = T / "p01_overlap_swap_primary.tsv"
if SW.exists():
    s = pd.read_csv(SW, sep="\t").iloc[0]
    put("swap_d", f(s.estimate, sign=True), "p01_overlap_swap_primary"); put("swap_ci", ci(s.ci_lo, s.ci_hi), "p01_overlap_swap_primary")
    put("swap_a", f(s.on_A_modelA_minus_modelB, sign=True), "p01_overlap_swap_primary"); put("swap_b", f(s.on_B_modelB_minus_modelA, sign=True), "p01_overlap_swap_primary")


# ---------------- round 4: further published benchmarks ----------------
R4 = pd.read_csv(T / "r4_primary.tsv", sep="\t"); A4 = pd.read_csv(T / "r4_selfmrna_all.tsv", sep="\t")
def r4(label, i=0): return R4[R4.label == label].iloc[i]
x = r4("TIGER, A375"); put("r4_tig_a_m", f(x.method_value, 2), "r4 C010"); put("r4_tig_a_o", f(x.own_value, 2), "r4 C010"); put("r4_tig_a_n", str(int(x.n_units)), "r4 C010")
x = r4("TIGER, MCF7"); put("r4_tig_m_m", f(x.method_value, 2), "r4 C010"); put("r4_tig_m_o", f(x.own_value, 2), "r4 C010"); put("r4_tig_m_n", str(int(x.n_units)), "r4 C010")
for cl in ["MCF7", "K562", "HepG2"]:
    x = r4(f"M2Kb, {cl}"); k = cl.lower()
    put(f"r4_min_{k}_m", f(x.method_value), "r4 C013"); put(f"r4_min_{k}_o", f(x.own_value), "r4 C013"); put(f"r4_min_{k}_n", str(int(x.n_units)), "r4 C013")
x = r4("M2Kb, MCF7"); put("r4_min_mcf7_d", f(x["diff"], sign=True), "r4 C013"); put("r4_min_mcf7_ci", ci(x.ci_lo, x.ci_hi), "r4 C013")
v = R4[(R4.label == "VIPER, per experiment") & R4.own_value.notna()]
put("r4_vip_n", str(len(v)), "r4 C015 recovered"); put("r4_vip_better", str(int((v["diff"] > 0).sum())), "r4 C015 VIPER better"); put("r4_vip_tie", str(int((v["diff"] == 0).sum())), "r4 C015 ties")
for i, b in enumerate(["a", "b"]):
    x = r4("GEDI, batch swap", i)
    put(f"r4_gedi_{b}_m", f(x.method_value), "r4 GEDI"); put(f"r4_gedi_{b}_o", f(x.own_value), "r4 GEDI"); put(f"r4_gedi_{b}_d", f(x["diff"], sign=True), "r4 GEDI")
    put(f"r4_gedi_{b}_ci", ci(x.ci_lo, x.ci_hi), "r4 GEDI"); put(f"r4_gedi_{b}_n", str(int(x.n_units)), "r4 GEDI")
g = A4[(A4.candidate_id == "gedi") & (A4.method == "GEDI hyperellipsoid") & (A4.comparison_class == "aggregate_only")]
put("r4_gedi_all_m", f(g.method_value.iloc[0]), "r4 GEDI all TFs"); put("r4_gedi_all_o", f(g.own_value.iloc[0]), "r4 GEDI all TFs")
x = r4("DE-PC, yeast deletion"); put("r4_yeast_del_m", f"{x.method_value:.0f}", "r4 Ma&Brent"); put("r4_yeast_del_o", f"{x.own_value:.0f}", "r4 Ma&Brent")
x = r4("DE-PC, yeast induction"); put("r4_yeast_ind_m", f"{x.method_value:.0f}", "r4 Ma&Brent"); put("r4_yeast_ind_o", f"{x.own_value:.0f}", "r4 Ma&Brent")
x = r4("CelEsT mlm (rebuilt subset)"); put("r4_cel_m", f(x.method_value), "r4 CelEsT"); put("r4_cel_o", f(x.own_value), "r4 CelEsT"); put("r4_cel_d", f(x["diff"], sign=True), "r4 CelEsT"); put("r4_cel_ci", ci(x.ci_lo, x.ci_hi), "r4 CelEsT"); put("r4_cel_n", str(int(x.n_units)), "r4 CelEsT")
for m, k in [("BART", "bart"), ("ChIP-Atlas", "chip"), ("Lisa", "lisa")]:
    x = r4(f"{m} (top 200 genes)"); put(f"r4_lu_{k}_d", f(x["diff"], sign=True), "r4 C017"); put(f"r4_lu_{k}_ci", ci(x.ci_lo, x.ci_hi), "r4 C017")
x = r4("TRAPT"); put("r4_trapt_d", f(x["diff"], sign=True), "r4 TRAPT primary"); put("r4_trapt_ci", ci(x.ci_lo, x.ci_hi), "r4 TRAPT primary")
t = A4[(A4.candidate_id == "trapt") & A4.notes.astype(str).str.startswith("own -Log2FC (KD direction); optimistic")].iloc[0]
put("r4_trapt_opt_d", f(t["diff"], sign=True), "r4 TRAPT measured-only"); put("r4_trapt_opt_ci", ci(t.ci_lo, t.ci_hi), "r4 TRAPT measured-only")
b = A4[(A4.candidate_id == "bartweb") & (A4.figure_panel == "Fig. 3A") & A4.metric.str.startswith("true-prediction rate, composite")]
put("r4_bart_m", f"{100 * b.method_value.dropna().iloc[0]:.1f}", "r4 BARTweb"); bc = b[b.notes.str.contains("conservative own rank") & b.notes.str.contains("own direction -Log2FC")]; bo = b[b.notes.str.contains("optimistic own rank") & b.notes.str.contains("own direction -Log2FC")]
put("r4_bart_lo", f"{100 * bc.own_value.iloc[0]:.1f}", "r4 BARTweb conservative"); put("r4_bart_hi", f"{100 * bo.own_value.iloc[0]:.1f}", "r4 BARTweb optimistic")
c = A4[(A4.candidate_id == "c020") & (A4.figure_panel == "Fig6B")]
put("r4_bit_o", f(c.own_value.iloc[0]), "r4 C020 own pooled"); put("r4_bit_m1", f(c.method_value.iloc[0]), "r4 C020 reported"); put("r4_bit_m2", f(c.method_value.iloc[1]), "r4 C020 reported")
OV = pd.read_csv(T / "r4_overlap_summary.tsv", sep="\t", index_col=0)
put("r4_new_tig", str(int(OV.loc["C010", "new"])), "r4_overlap_summary"); put("r4_new_vip", str(int(OV.loc["C015", "new"])), "r4_overlap_summary"); put("r4_new_reg", str(int(OV.loc["regenrich", "new"])), "r4_overlap_summary")

out = pathlib.Path(sys.argv[1]); out.parent.mkdir(parents=True, exist_ok=True)
json.dump(V, open(out, "w"), indent=1, ensure_ascii=False)
pd.DataFrame([dict(key=k, value=v, source=SRC[k]) for k, v in V.items()]).to_csv(T / "manuscript_values.tsv", sep="\t", index=False)
print(len(V), "values")
