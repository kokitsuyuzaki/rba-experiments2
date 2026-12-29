"""C010 (TIGER) round-4 checks: own-mRNA ranks in the results table are reproducible from the saved normalised input,
and the TIGER/own summary rows match the per-unit table. Skipped when the run directory is absent."""
import os
import numpy as np
import pandas as pd
import pytest

from rba2.selfmrna import own_score_matrix, rank_of_true

RUN = os.environ.get("RBA2_DATA_ROOT", "/data/rba2") + "/runs/r4_c010_v1"
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
pytestmark = pytest.mark.skipif(not os.path.exists(RUN + "/score/unit_ranks.tsv"), reason="C010 run not available")


@pytest.mark.parametrize("cl", ["A375", "MCF7"])
def test_own_ranks_recomputed(cl):
    inp = pd.read_csv(f"{RUN}/methods/{cl}_input_candidates.tsv", sep="\t", index_col=0)
    cands = open(f"{RUN}/methods/{cl}_candidates.txt").read().split()
    units = open(f"{RUN}/methods/{cl}_units.txt").read().split()
    own = own_score_matrix(inp[units], cands)
    U = pd.read_csv(f"{RUN}/score/unit_ranks.tsv", sep="\t")
    U = U[(U.set == cl) & (U.method == "TIGER")].set_index("unit")
    for u in units:
        t = u.split("_")[-1] if cl == "A375" else u
        assert rank_of_true(own[u], t, -1)["rank"] == U.loc[u, "own_rank"]


def test_summary_rows_match_units():
    T = pd.read_csv(f"{REPO}/results/tables/r4_c010_selfmrna.tsv", sep="\t")
    U = pd.read_csv(f"{RUN}/score/unit_ranks.tsv", sep="\t")
    for cl, pan in [("A375", "Fig3a"), ("MCF7", "Fig3b")]:
        g = U[(U.set == cl) & (U.method == "TIGER")]
        r = T[(T.figure_panel == pan) & (T.method == "TIGER")].iloc[0]
        assert np.isclose(r.method_value, g.method_rank.mean(), atol=1e-3)
        assert np.isclose(r.own_value, g.own_rank.mean(), atol=1e-3)
        assert np.isclose(r["diff"], (g.own_rank - g.method_rank).mean(), atol=1e-3)
