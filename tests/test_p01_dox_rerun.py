"""Edge cases of the 01 evaluator (NRank ties, zero control variance, missing values, denominator), the
official-vs-reimplementation agreement on toy data, and the reproduction judgement used in Supplementary Table S1d."""
import os, pathlib, shutil, subprocess, sys
import numpy as np, pandas as pd, pytest
ROOT = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "scripts"))
from rba2.p01_eval import evaluate
from rba2.repro import tolerance_class, abs_diff

def toy():
    # 4 TFs x 6 cells: 2 perturbed (TF_A), 3 controls, 1 perturbed TF_B; TF_D constant in controls; tie between TF_B and TF_C
    cells = ["p1", "p2", "c1", "c2", "c3", "q1"]
    act = pd.DataFrame({
        "p1": [-3.0, 0.0, 0.0, 5.0], "p2": [-1.0, 1.0, 1.0, 5.0],
        "c1": [0.0, 0.0, 0.0, 5.0], "c2": [1.0, 1.0, 1.0, 5.0], "c3": [2.0, 2.0, 2.0, 5.0],
        "q1": [0.0, -2.0, 0.0, 4.0]}, index=["TF_A", "TF_B", "TF_C", "TF_D"])[cells]
    obs = pd.Series(["TF_A", "TF_A", "CTRL", "CTRL", "CTRL", "TF_B"], index=cells)
    return act, obs

def hand_nrank_tfA():
    # control mean 1, sd 1 for A,B,C; D has sd 0 -> NaN, excluded from ranking but kept in denominator (Ntf = 4)
    # p1: z = A -4, B -1, C -1 -> ascending ranks A=1 ; p2: z = A -2, B 0, C 0 -> A=1
    return np.mean([1 / 4, 1 / 4])

def test_nrank_zero_variance_and_denominator():
    act, obs = toy(); e = evaluate(act, obs, "Inhibition").set_index("tf")
    assert e.loc["TF_A", "p01_nrank"] == pytest.approx(hand_nrank_tfA())
    assert e.loc["TF_A", "n_tf_rows"] == 4

def test_nrank_ties_average():
    act, obs = toy(); e = evaluate(act, obs, "Inhibition").set_index("tf")
    # q1: z = A -1, B -3, C -1 (D NaN) -> B rank 1
    assert e.loc["TF_B", "p01_nrank"] == pytest.approx(1 / 4)
    act2 = act.copy(); act2.loc["TF_B", "q1"] = 0.0  # now B ties with A and C at z = -1 -> average rank 2
    e2 = evaluate(act2, obs, "Inhibition").set_index("tf")
    assert e2.loc["TF_B", "p01_nrank"] == pytest.approx(2 / 4)

def test_any_nan_drops_tf_row():
    act, obs = toy(); act.loc["TF_C", "c1"] = np.nan
    e = evaluate(act, obs, "Inhibition").set_index("tf")
    assert e.loc["TF_A", "n_tf_rows"] == 3  # TF_C row dropped entirely (auc.py:38)

def test_cell_auroc_inhibition():
    act, obs = toy(); e = evaluate(act, obs, "Inhibition").set_index("tf")
    assert e.loc["TF_A", "p01_auroc"] == pytest.approx(1.0)  # perturbed -3, -1 below all controls 0, 1, 2

OFFICIAL = pathlib.Path(os.environ.get("RBA2_DATA_ROOT", "/data/rba2")) / "runs/r01_dox_patched_v1/home/TFact/result/auc/auc.py"

@pytest.mark.skipif(not OFFICIAL.exists(), reason="official auc.py not available")
@pytest.mark.parametrize("variant", ["base", "tie", "nan"])
def test_official_evaluator_matches_reimplementation(tmp_path, variant):
    act, obs = toy()
    if variant == "tie": act.loc["TF_B", "q1"] = 0.0
    if variant == "nan": act.loc["TF_C", "c1"] = np.nan
    h = tmp_path / "TFact/result"; (h / "auc/rank").mkdir(parents=True); (h / "x/Inhibition").mkdir(parents=True); (h / "express/Inhibition").mkdir(parents=True)
    act.to_csv(h / "x/Inhibition/T_m_act.csv"); obs.rename("gene").to_frame().to_csv(h / "express/Inhibition/T_obs.csv")
    for f in ["auroc_cell", "auprc_cell", "au_rank", "au_coverages", "au_epr"]:
        pd.DataFrame(columns=["random"]).to_csv(h / f"auc/{f}.csv")
    shutil.copy(OFFICIAL, h / "auc/auc.py")
    r = subprocess.run([sys.executable, str(h / "auc/auc.py"), "--fold", "x", "--method", "m", "--type", "Inhibition", "--name", "T"],
                       env={**os.environ, "HOME": str(tmp_path)}, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-500:]
    e = evaluate(act, obs, "Inhibition").set_index("tf")
    for f, k in [("auroc_cell", "p01_auroc"), ("auprc_cell", "p01_ap"), ("au_rank", "p01_nrank"), ("au_epr", "p01_ep")]:
        o = pd.read_csv(h / f"auc/{f}.csv", index_col=0)
        for tf in e.index:
            assert o.loc[f"{tf}__T", "m"] == pytest.approx(e.loc[tf, k], abs=1e-12), (variant, f, tf)

def test_tolerance_boundary_and_missing():
    assert tolerance_class(0.50, 0.52) == "within"          # exactly 0.02 counts as within
    assert tolerance_class(0.50, 0.5200001) == "outside"
    assert tolerance_class(0.52, 0.50) == "within"          # symmetric
    assert tolerance_class(np.nan, 0.5) == "not comparable"  # missing is never zero
    assert tolerance_class(0.5, None) == "not comparable"
    assert abs_diff(np.nan, np.nan) is None

TABLE = ROOT / "results/tables/p01_dox_dcp_rerun.tsv"

@pytest.mark.skipif(not TABLE.exists(), reason="table not built")
def test_rerun_table_counts():
    d = pd.read_csv(TABLE, sep="\t")
    assert len(d) == 144 and not d.duplicated(["method", "metric"]).any()
    assert d.groupby(["scoring_method", "resource"]).ngroups == 36
    miss = d[d.tolerance_0_02 == "not comparable"]
    assert len(miss) == 8 and set(miss.method) == {"MLM_TFLink", "MLM_ChIP-Atlas"} and miss.missing_reason.str.len().gt(0).all()
    c = d[d.tolerance_0_02 != "not comparable"]
    assert len(c) == 136 and (c.abs_diff_vs_author < 0.001).sum() == 131 and (c.tolerance_0_02 == "within").sum() == 134
    assert set(c[c.tolerance_0_02 == "outside"].method) == {"ORA_CollecTRI", "ORA_TFLink"}
    assert (c[c.metric == "cell_auroc"].tolerance_0_02 == "within").all() and (c.metric == "cell_auroc").sum() == 34
    assert (c.official_rerun_official_eval - c.official_rerun_reimpl_eval).abs().max() < 1e-12
