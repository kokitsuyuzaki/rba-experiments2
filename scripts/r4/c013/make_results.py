"""C013: assemble results/tables/r4_c013_{selfmrna,repro}.tsv and results/plot_data/r4_c013_per_unit.tsv from the run directory.

    /data/conda/envs/rba2-dcp/bin/python scripts/r4/c013/make_results.py RUNDIR
"""
import sys, json, ast
import numpy as np, pandas as pd

RUN = sys.argv[1]
ZT = "/data/rba2/raw/r4/c013/zenodo_13861224/2-plot_decoupler_comparison_benchmark_across_cells/{}_comparison_benchmark.tsv"
NETS = ["S2Mb", "M2Kb", "S100Kb", "M100Kb", "ChIP-Atlas", "CollecTri", "Dorothea", "RegNet", "TRRUST"]
TEXT = {("K562", "CollecTri", "mcauprc"): 0.63, ("MCF7", "CollecTri", "mcauprc"): 0.81, ("HepG2", "ChIP-Atlas", "mcauprc"): 0.87,
        ("K562", "M2Kb", "mcauprc"): 0.55, ("MCF7", "M2Kb", "mcauprc"): 0.65, ("HepG2", "M2Kb", "mcauprc"): 0.83,
        ("MCF7", "ChIP-Atlas", "mcauprc"): 0.71}
PRIMARY_TOP = {"K562": "CollecTri", "MCF7": "CollecTri", "HepG2": "ChIP-Atlas"}

summ = pd.read_csv(f"{RUN}/bench/summary.tsv", sep="\t")
boot = pd.read_csv(f"{RUN}/bench/boot_summary.tsv", sep="\t")

# ---------------- reproduction table
rep = []
for cell in ["K562", "MCF7", "HepG2"]:
    z = pd.read_csv(ZT.format(cell.lower()), sep="\t")
    z = z[z.method == "consensus_estimate"].groupby(["net", "metric"]).score.mean()
    try:
        rr = pd.read_csv(f"{RUN}/repro/{cell.lower()}_comparison_benchmark_rerun.tsv.gz", sep="\t")
        rr = rr[rr.method == "consensus_estimate"].groupby(["net", "metric"]).score.mean()
    except FileNotFoundError:
        rr = None
    for net in NETS:
        s = summ[(summ.cell == cell) & (summ.condition == "authors_selection") & (summ.net == net)].iloc[0]
        for k in ["mcauprc", "mcauroc", "auroc", "auprc"]:
            orig = float(z.loc[(net, k)])
            replay = float(s[f"original__consensus__{k}"])
            rerun = float(rr.loc[(net, k)]) if rr is not None else np.nan
            d = abs((rerun if not np.isnan(rerun) else replay) - orig)
            rep.append(dict(candidate_id="C013", figure_panel="Fig2C" if k == "mcauprc" else ("FigS5D/S6E/S7E" if k == "mcauroc" else "not_shown"),
                            cell_line=cell, net=net, method="consensus_estimate", metric=k + ("_mean_of_1000_MC" if k.startswith("mc") else "_pooled"),
                            original_value=orig, original_source="Zenodo 13861224 *_comparison_benchmark.tsv (= Fig 2C bars)",
                            text_value=TEXT.get((cell, net, k), np.nan), reproduced_official_rerun=rerun, reproduced_replay=replay,
                            n_exp=int(s.n_exp_original), n_src=int(s.n_src_original),
                            abs_diff=d, tolerance=0.005, status="reproduced" if d <= 0.005 else "not_reproduced"))
rep = pd.DataFrame(rep)
rep.to_csv("results/tables/r4_c013_repro.tsv", sep="\t", index=False)

# ---------------- own-mRNA comparison table
def ci_of(b, unit, k):
    c = b.get(f"ci_{unit}_diff_{k}") if isinstance(b, dict) else None
    if c is None or (isinstance(c, float) and np.isnan(c)):
        return np.nan, np.nan
    c = ast.literal_eval(c) if isinstance(c, str) else c
    return float(c[0]), float(c[1])

rows = []
for _, s in summ[summ.net != "ALL_COMMON"].iterrows():
    if s.net == "CollecTri_z8192729":
        role_note = "sensitivity (d): 02's CollecTRI release (Zenodo 8192729) restricted to the same common TFs"
    else:
        role_note = ""
    common = summ[(summ.cell == s.cell) & (summ.condition == s.condition) & (summ.net == "ALL_COMMON")]
    n_all = int(common.n_exp_pair.iloc[0]) if len(common) else np.nan
    b = boot[(boot.cell == s.cell) & (boot.condition == s.condition) & (boot.net == s.net)]
    b = b.iloc[0].to_dict() if len(b) else {}
    for k in ["mcauprc", "mcauroc"]:
        mv, ov = s.get(f"pair__consensus__{k}"), s.get(f"pair__ownmrna__{k}")
        if pd.isna(mv):
            continue
        lo, hi = ci_of(b, "study", k)
        n_units = b.get("n_units_study", b.get("n_study", np.nan))
        primary = (s.net == "M2Kb") and s.condition == "authors_selection"
        tag = "primary" if primary else ("secondary_top" if s.net == PRIMARY_TOP[s.cell] and s.condition == "authors_selection" else
              ("secondary_selection_removed" if s.net in ("M2Kb", PRIMARY_TOP[s.cell]) and s.condition == "selection_removed" else "other"))
        notes = [f"comparison={tag}", f"condition={s.condition}", f"cell_line={s.cell}", f"net={s.net}",
                 f"original_all_candidates_value={s.get(f'original__consensus__{k}'):.4f}" if not pd.isna(s.get(f'original__consensus__{k}')) else "original_all_candidates_value=NA",
                 f"n_src_original={int(s.n_src_original)}", f"n_src_pair={int(s.n_src_pair)}", f"own_gene_absent_sources={int(s.n_src_own_absent)}",
                 f"frac_exact_zero_own={s.frac_exact_zero_own:.3f}"]
        if b:
            notes += [f"zero_excluded_method={b.get(f'zero_excl_method_{k}', np.nan):.4f}", f"zero_excluded_own={b.get(f'zero_excl_own_{k}', np.nan):.4f}"]
            plo, phi = ci_of(b, "Profile.ID", k)
            if not np.isnan(plo):
                notes.append(f"ci_ProfileID_unit=[{plo:.4f},{phi:.4f}] (n={int(b.get('n_units_Profile.ID'))})")
        if role_note:
            notes.append(role_note)
        if not np.isnan(n_units) and n_units < 5:
            notes.append("fewer than 5 source studies: no interval; see results/plot_data/r4_c013_per_unit.tsv")
        rows.append(dict(candidate_id="C013", paper="Minaeva et al. 2025 NAR Genom Bioinform (lqae178)",
                         figure_panel="Fig2C" if k == "mcauprc" else "FigS5D/S6E/S7E", panel_role="main" if k == "mcauprc" else "supp",
                         task="TF identification (KnockTF experiments x common candidate TFs, pooled)", metric=k.upper() + "_mean1000MC",
                         eval_unit="experiment x candidate TF (pooled); MC negative down-sampling", n_units=int(s.n_exp_pair), method=f"{s.net} (consensus_estimate)",
                         method_value=mv, own_value=ov, diff=mv - ov, ci_lo=lo, ci_hi=hi,
                         resample_unit="source study (PMID; ENCODE pooled as one)" if b else "none", n_resample_units=n_units if b else np.nan,
                         comparison_class="direct_full", run_type="additional_condition",
                         repro_status=("reproduced" if (rep[(rep.cell_line == s.cell) & (rep.net == s.net)].status == "reproduced").all() else "partially_reproduced") if s.net in NETS else "sensitivity",
                         n_original=int(s.n_exp_original), n_pair_common=int(s.n_exp_pair), n_all_common=n_all, notes="; ".join(notes)))
for _, b in boot[boot.net.str.startswith("ALL_COMMON")].iterrows():
    for k in ["mcauprc", "mcauroc"]:
        lo, hi = ci_of(b.to_dict(), "study", k)
        rows.append(dict(candidate_id="C013", paper="Minaeva et al. 2025 NAR Genom Bioinform (lqae178)",
                         figure_panel="Fig2C" if k == "mcauprc" else "FigS5D/S6E/S7E", panel_role="main" if k == "mcauprc" else "supp",
                         task="TF identification, all-method-common set", metric=k.upper() + "_mean1000MC", eval_unit="experiment x candidate TF (pooled)",
                         n_units=int(b.n_exp), method=b.net.replace("ALL_COMMON:", "") + " (consensus_estimate)", method_value=b[f"method_{k}"], own_value=b[f"own_{k}"],
                         diff=b[f"method_{k}"] - b[f"own_{k}"], ci_lo=lo, ci_hi=hi, resample_unit="source study (PMID; ENCODE pooled as one)",
                         n_resample_units=b.get("n_units_study", b.n_study), comparison_class="direct_full", run_type="additional_condition",
                         repro_status="reproduced_inputs", n_original=np.nan, n_pair_common=np.nan, n_all_common=int(b.n_exp),
                         notes=f"comparison=all_method_common; condition={b.condition}; cell_line={b.cell}; n_src={int(b.n_src)}"))
out = pd.DataFrame(rows)
out.to_csv("results/tables/r4_c013_selfmrna.tsv", sep="\t", index=False)
# per-unit plot data
ps = pd.read_csv(f"{RUN}/bench/per_study.tsv", sep="\t"); ps["unit_type"] = "source_study_pooled"
pe = pd.read_csv(f"{RUN}/bench/per_experiment_ranks.tsv", sep="\t"); pe["unit_type"] = "experiment_scaled_rank"
pd.concat([ps, pe], ignore_index=True).to_csv("results/plot_data/r4_c013_per_unit.tsv", sep="\t", index=False)
print(rep.groupby(["cell_line", "status"]).size())
print(out[out.notes.str.contains("comparison=primary|secondary")][["metric", "method", "method_value", "own_value", "diff", "ci_lo", "ci_hi", "n_resample_units", "notes"]].to_string())
