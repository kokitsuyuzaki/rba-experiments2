"""Hand-computed toy cases (synthetic; never mixed with real data).
Toy universe: 2 studies (S1,S2), 3 TFs (T1,T2,T3), few cells. Expected values written by hand."""
import math
import numpy as np
import pytest
from rba2 import exposure, metrics, intersect, provenance, routes

# ---------- exposure bounds ----------
def test_bounds_example_from_spec():
    # 4 experiments: confirmed 1, unknown 2, refuted 1 -> lower .25 upper .75 tracked .5
    b = exposure.bounds_from_states(["confirmed", "unknown", "unknown", "refuted"])
    assert b["lower"] == 0.25 and b["upper"] == 0.75 and b["tracked"] == 0.5
    assert math.isnan(b["point"])

def test_bounds_all_unknown_and_empty():
    b = exposure.bounds(0, 3, 3)
    assert (b["lower"], b["upper"], b["tracked"]) == (0.0, 1.0, 0.0)
    e = exposure.bounds(0, 0, 0)
    assert all(math.isnan(e[k]) for k in ("lower", "upper", "tracked", "point"))

def test_not_applicable_excluded_structural_zero_counts():
    b = exposure.bounds_from_states(["not_applicable", "structural_zero", "confirmed"])
    assert b["n"] == 2 and b["lower"] == 0.5 and b["upper"] == 0.5 and b["point"] == 0.5

# ---------- provenance / identity ----------
def test_alias_same_experiment_is_one_source():
    # 'S1_GSE1' and 'PerturBase:Dox' are the same GSM set (alias); S2 is different
    m = provenance.source_experiments(["S1_GSE1", "PerturBase:Dox", "S2_GSE2"],
                                      [("S1_GSE1", "PerturBase:Dox")])
    assert m["S1_GSE1"] == m["PerturBase:Dox"] != m["S2_GSE2"]
    assert len(set(m.values())) == 2

def test_overlap_classes():
    ev = dict(samples={"g1", "g2"}, control_samples={"c1"}, contrast=None, study="S1", tf="T1")
    # shared control only
    assert provenance.classify_overlap(ev, dict(samples={"g9"}, control_samples={"c1"})) == "control_only"
    # same TF independent experiment (different samples, both known) -> refuted for A (goes to B)
    assert provenance.classify_overlap(ev, dict(samples={"g7"}, control_samples={"c7"}, tf="T1")) == "refuted"
    # unknown provenance (no samples): same TF only -> lead, not confirmed
    assert provenance.classify_overlap(ev, dict(tf="T1")) == "lead_same_tf_or_study"
    assert provenance.classify_overlap(ev, dict(study="S1")) == "same_study_contrast_unclear"
    assert provenance.classify_overlap(ev, dict(samples={"g1"}, control_samples={"c1"})) == "confirmed_same_contrast"
    assert provenance.classify_overlap(ev, dict()) == "unknown"

def test_contrast_id_stable():
    kw = dict(study="S1", experiment="E1", cell_system="K562", tf="T1", direction="KD",
              timepoint="d7", treatment="none", control_group="NT1")
    assert provenance.contrast_id(**kw) == provenance.contrast_id(**kw)
    assert provenance.contrast_id(**kw) != provenance.contrast_id(**{**kw, "control_group": "NT2"})

# ---------- B route: edge with multiple supports ----------
def test_edge_supported_by_two_sources_survives_single_removal():
    edges = {("T1", "g1"): {"KD_S1": "perturbation", "PMID9": "literature"},
             ("T1", "g2"): {"KD_S1": "perturbation"},
             ("T2", "g1"): {"ChIP_S2": "binding"}}
    rem = routes.remove_evidence(edges, {"KD_S1"})
    assert set(rem) == {("T1", "g1"), ("T2", "g1")}
    b = routes.b_route_fraction(edges, "T1")
    assert b == dict(n_targets=2, frac_any_pert=1.0, frac_only_pert=0.5)

# ---------- C route: GRN fit containing evaluation cells; shared controls ----------
def test_fit_overlap():
    o = routes.fit_overlap(eval_pert={"p1", "p2"}, eval_ctrl={"c1", "c2"},
                           fit_cells={"p1", "c1", "c2", "x1"}, tf_cells_all={"p1", "p2", "p3"})
    assert o["frac_eval_pert_in_fit"] == 0.5
    assert o["frac_eval_ctrl_in_fit"] == 1.0
    assert o["frac_fit_is_eval"] == 0.75
    assert o["other_tf_cells_in_fit"] == 0   # p3 not in fit

# ---------- intersections ----------
def test_intersection_drop_e2_gives_empty_and_na():
    sets = {"m1": {"e1", "e2"}, "m2": {"e2", "e3"}}
    assert len(intersect.common(sets)) == 1
    sets2 = {"m1": {"e1"}, "m2": {"e2", "e3"}}
    assert len(intersect.common(sets2)) == 0
    vals, I = intersect.common_metric({"m1": {"e1": .9}, "m2": {"e2": .7, "e3": .6}}, sets2)
    assert I == set() and all(math.isnan(v) for v in vals.values())

def test_intersection_path_bounds():
    sets = {"m1": {"e1", "e2", "e3", "e4"}, "m2": {"e1", "e2", "e3"}, "m3": {"e1", "e2", "e3", "e5"}}
    p = intersect.intersection_path(sets, confirmed={"e1"}, unknown={"e2"})
    assert p == dict(all_methods=3, minus_confirmed=2, minus_confirmed_and_unknown=1,
                     independent_lower=1, independent_upper=2)
    assert intersect.leave_one_out(sets) == {"m1": 3, "m2": 3, "m3": 3}
    assert intersect.pairwise(sets)[("m1", "m2")] == 3
    assert sorted(intersect.k_subset_sizes(sets, 2)) == [3, 3, 3]

# ---------- metrics ----------
def test_auroc_order_ties_reverse_and_sign_flip():
    y = [1, 1, 0, 0]
    assert metrics.auroc(y, [4, 3, 2, 1]) == 1.0
    assert metrics.auroc(y, [1, 1, 1, 1]) == 0.5
    assert metrics.auroc(y, [1, 2, 3, 4]) == 0.0
    # inhibition: perturbed cells have LOWER activity; orient with direction=-1
    assert metrics.auroc(y, metrics.signed([1, 2, 3, 4], -1)) == 1.0
    assert math.isnan(metrics.auroc([1, 1], [1, 2]))

def test_auroc_matches_sklearn():
    from sklearn.metrics import roc_auc_score
    rng = np.random.default_rng(0)
    y = rng.integers(0, 2, 50); s = rng.integers(0, 5, 50)  # many ties
    assert metrics.auroc(y, s) == pytest.approx(roc_auc_score(y, s))

def test_ap_not_trapezoid():
    # y sorted by score desc: 1,0,1 -> AP = (1/1 + 2/3)/2 = 0.8333
    assert metrics.average_precision([1, 0, 1], [3, 2, 1]) == pytest.approx((1 + 2 / 3) / 2)

def test_scaled_rank():
    sc = {"T1": 3.0, "T2": 2.0, "T3": 1.0}
    assert metrics.scaled_rank(sc, "T1") == 1.0
    assert metrics.scaled_rank(sc, "T3") == 0.0
    assert metrics.scaled_rank(sc, "T2") == 0.5
    assert metrics.scaled_rank(sc, "T3", direction=-1) == 1.0       # inhibition
    assert metrics.scaled_rank({"T1": 1.0, "T2": 1.0, "T3": 1.0}, "T1") == 0.5  # all tied
    assert math.isnan(metrics.scaled_rank({"T1": 1.0}, "T1"))        # K=1
    assert math.isnan(metrics.scaled_rank(sc, "T9"))

def test_delta_sign():
    assert metrics.delta(0.8, 0.6) == pytest.approx(0.2)    # drop -> positive
    assert metrics.delta(0.6, 0.8) == pytest.approx(-0.2)   # improvement -> negative
