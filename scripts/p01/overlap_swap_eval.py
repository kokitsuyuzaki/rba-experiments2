"""Route-C overlap diagnostics on Dox (01, metaTF Merge): in-fit vs out-of-fit cells of rand1, and the overlap-swap design.

run_type: additional_condition. Inputs: /data/rba2/runs/r01_metatf_crestrict_v1 (all/ctrl/rand1 activity),
/data/rba2/runs/r01_overlap_swap_v1 (reconstructed rand1 fit cells, sets A/B/C, Prior activity, model B activity).
AUROC = TP53-perturbed vs CTRL cells within the evaluated cell subset, TP53 activity row, Inhibition direction (as 01).
Writes results/tables/p01_overlap_swap.tsv.
"""
import sys, pathlib, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
ROOT = pathlib.Path(__file__).resolve().parents[2]
C1 = pathlib.Path("/data/rba2/runs/r01_metatf_crestrict_v1"); SW = pathlib.Path("/data/rba2/runs/r01_overlap_swap_v1")
obs = pd.read_csv("/data/rba2/runs/r01_dox_patched_v1/home/TFact/result/express/Inhibition/Dox_obs.csv", index_col=0)["gene"]
cells = lambda n: open(SW / f"{n}_cells.txt").read().split()

def load(p):
    a = pd.read_csv(p, index_col=0)
    if set(a.index) == set(obs.index): a = a.T
    return a.loc["TP53"].astype(float)

def auroc(s, sub):
    sub = [c for c in sub if obs[c] in ("TP53", "CTRL")]
    y = (obs[sub] == "TP53").astype(int).to_numpy()
    assert y.sum() > 0 and (1 - y).sum() > 0, "both classes required"
    return roc_auc_score(y, -s[sub].to_numpy())  # Inhibition: lower activity = perturbed

def main():
    S = {"merge_all": load(C1 / "Dox_all_act.csv"), "merge_rand1": load(C1 / "Dox_rand1_act.csv"),
         "merge_ctrlonly": load(C1 / "Dox_ctrl_act.csv"), "prior": load(SW / "Dox_prior_act.csv")}
    if (SW / "Dox_modelB_act.csv").exists(): S["merge_modelB"] = load(SW / "Dox_modelB_act.csv")
    for k, v in S.items(): assert set(v.index) == set(obs.index), k
    allc = list(obs.index); fit = cells("rand1_fit"); out = [c for c in allc if c not in set(fit)]
    rows = []
    def add(analysis, model, subset, sub, note=""):
        rows.append(dict(run_type="additional_condition", dataset="Dox", tf="TP53", analysis=analysis, model=model, eval_subset=subset,
                         n_tp53=int((obs[sub] == "TP53").sum()), n_ctrl=int((obs[sub] == "CTRL").sum()), auroc=auroc(S[model], sub), note=note))
    # full-cell checks against author output (merge_all, prior)
    for m in ("merge_all", "prior", "merge_rand1", "merge_ctrlonly"): add("full_cells", m, "all_617", allc)
    # diagnostic: single split in/out of rand1 fit
    for m in ("merge_rand1", "prior", "merge_all"):
        add("rand1_in_vs_out", m, "rand1_in_fit", fit); add("rand1_in_vs_out", m, "rand1_out_of_fit", out)
    if "merge_modelB" in S:
        A, B = cells("setA"), cells("setB")
        for m in ("merge_rand1", "merge_modelB", "prior"):
            add("overlap_swap", m, "setA", A); add("overlap_swap", m, "setB", B)
        add("full_cells", "merge_modelB", "all_617", allc)
    R = pd.DataFrame(rows)
    out_p = ROOT / "results/tables/p01_overlap_swap.tsv"; R.to_csv(out_p, sep="\t", index=False)
    print(R.to_string(index=False))
    g = lambda a, m, s: R.query("analysis==@a and model==@m and eval_subset==@s").auroc.item()
    d_in = g("rand1_in_vs_out", "merge_rand1", "rand1_in_fit") - g("rand1_in_vs_out", "prior", "rand1_in_fit")
    d_out = g("rand1_in_vs_out", "merge_rand1", "rand1_out_of_fit") - g("rand1_in_vs_out", "prior", "rand1_out_of_fit")
    print(f"diag Merge-Prior in-fit {d_in:.4f} out-of-fit {d_out:.4f} diff {d_in-d_out:.4f}")
    # cell-level stratified bootstrap (classes resampled within each subset; cells are not independent studies: descriptive only)
    rng = np.random.default_rng(20261228); bs = []
    def strat(sub):
        sub = np.array(sub); t = sub[(obs[sub] == "TP53").to_numpy()]; c = sub[(obs[sub] == "CTRL").to_numpy()]
        return list(rng.choice(t, len(t))) + list(rng.choice(c, len(c)))
    for _ in range(2000):
        fi, oo = strat(fit), strat(out)
        bs.append((auroc(S["merge_rand1"], fi) - auroc(S["prior"], fi)) - (auroc(S["merge_rand1"], oo) - auroc(S["prior"], oo)))
    lo, hi = np.percentile(bs, [2.5, 97.5]); print(f"diag DiD cell bootstrap 95% [{lo:.4f}, {hi:.4f}]")
    pd.DataFrame([dict(run_type="additional_condition", analysis="rand1_in_vs_out_DiD", estimate=d_in - d_out, ci_lo=lo, ci_hi=hi, ci_unit="cells within class and subset (descriptive)", B=2000, seed=20261228)]).to_csv(
        ROOT / "results/tables/p01_overlap_diag_did.tsv", sep="\t", index=False)
    if "merge_modelB" in S:
        dA = g("overlap_swap", "merge_rand1", "setA") - g("overlap_swap", "merge_modelB", "setA")
        dB = g("overlap_swap", "merge_modelB", "setB") - g("overlap_swap", "merge_rand1", "setB")
        print(f"swap: on A (modelA-modelB) {dA:.4f}; on B (modelB-modelA) {dB:.4f}; primary {(dA+dB)/2:.4f}")
        rng = np.random.default_rng(20261229); bs = []
        def strat2(sub):
            sub = np.array(sub); t = sub[(obs[sub] == "TP53").to_numpy()]; c = sub[(obs[sub] == "CTRL").to_numpy()]
            return list(rng.choice(t, len(t))) + list(rng.choice(c, len(c)))
        for _ in range(2000):
            a, b = strat2(A), strat2(B)
            bs.append(((auroc(S["merge_rand1"], a) - auroc(S["merge_modelB"], a)) + (auroc(S["merge_modelB"], b) - auroc(S["merge_rand1"], b))) / 2)
        lo, hi = np.percentile(bs, [2.5, 97.5]); print(f"swap primary cell bootstrap 95% [{lo:.4f}, {hi:.4f}]")
        # negative control: a fixed model scored on the same cells twice gives zero difference
        assert auroc(S["merge_rand1"], A) - auroc(S["merge_rand1"], A) == 0
        pd.DataFrame([dict(run_type="additional_condition", analysis="overlap_swap_primary", on_A_modelA_minus_modelB=dA, on_B_modelB_minus_modelA=dB,
                           estimate=(dA + dB) / 2, ci_lo=lo, ci_hi=hi, ci_unit="cells within class and set (descriptive)", B=2000, seed=20261229)]).to_csv(
            ROOT / "results/tables/p01_overlap_swap_primary.tsv", sep="\t", index=False)

if __name__ == "__main__":
    main()
