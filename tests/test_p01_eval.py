"""01 evaluator re-implementation vs hand-computed toy (synthetic only)."""
import numpy as np, pandas as pd, pytest
from rba2.p01_eval import evaluate

def toy():
    cells = [f"c{i}" for i in range(8)]
    obs = pd.Series(["T1"] * 3 + ["T2"] * 2 + ["CTRL"] * 3, index=cells)
    act = pd.DataFrame([[5, 4, 3, 0, 0, 1, 0, 0], [0, 0, 0, 6, 5, 0, 1, 0], [1] * 8],
                       index=["T1", "T2", "T3"], columns=cells, dtype=float)
    return act, obs

def test_activation_toy_matches_hand_values():
    act, obs = toy()
    e = evaluate(act, obs, "Activation").set_index("tf")
    assert e.loc["T1", "p01_auroc"] == 1.0 and e.loc["T1", "p01_ap"] == 1.0
    # T3 has zero control SD -> NaN z, dropped from ranking but Ntf stays 3: best NRank = 1/3
    assert e.loc["T1", "p01_nrank"] == pytest.approx(1 / 3)
    assert e.loc["T1", "rba2_scaled_rank"] == 1.0        # K=2 non-NaN candidates, r=1
    assert e.loc["T1", "p01_ep"] == 1.0
    assert e.attrs["coverage"] == 2

def test_inhibition_ep_as_coded_ignores_direction():
    act, obs = toy()
    e = evaluate(-act, obs, "Inhibition").set_index("tf")
    assert e.loc["T1", "p01_auroc"] == 1.0
    assert e.loc["T1", "rba2_ep_directional"] == 1.0
    assert e.loc["T1", "p01_ep"] < 1.0                     # nlargest on raw activity
