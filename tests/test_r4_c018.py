import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "r4" / "c018"))
from selfmrna_c018 import base_id, own_stats  # noqa: E402


def test_base_id_strips_numeric_suffixes():
    assert base_id("AAATCAACTCAGGT_ph14d_B5-1") == "AAATCAACTCAGGT_ph14d_B5"
    assert base_id("AAACATACGCTACA_p7d_A1-0-0") == "AAACATACGCTACA_p7d_A1"
    assert base_id("AAACATACGCTACA_p7d_A1") == "AAACATACGCTACA_p7d_A1"


def test_own_stats_direction_and_missing():
    x = np.array([0.0, 0.0, 0.1, 1.0, 1.2, 0.9, 1.1])
    kd = np.array([1, 1, 1, 0, 0, 0, 0], bool)
    st = own_stats(x, kd, ~kd)
    assert st["auroc"] == 1.0  # lower in KD = perturbed-looking
    assert st["delta"] < 0 and st["lfc"] < 0
    st0 = own_stats(np.r_[np.zeros(3), x[3:]], kd, ~kd)
    assert np.isnan(st0["lfc"])  # zero KD mean -> NaN, never a filled value
