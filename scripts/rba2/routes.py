"""Route B (edge evidence) and route C (fit/eval overlap) helpers."""
from __future__ import annotations


def fit_overlap(eval_pert: set, eval_ctrl: set, fit_cells: set, tf_cells_all: set | None = None) -> dict:
    """C-route quantities for one evaluation contrast.

    frac_eval_pert_in_fit: |eval_pert ∩ fit| / |eval_pert|
    frac_eval_ctrl_in_fit: |eval_ctrl ∩ fit| / |eval_ctrl|
    frac_fit_is_eval:      |fit ∩ (eval_pert ∪ eval_ctrl)| / |fit|
    other_tf_cells_in_fit: cells perturbed for the same TF but not in this evaluation that are in fit
    """
    ep, ec, f = set(eval_pert), set(eval_ctrl), set(fit_cells)
    def frac(a, b):
        return len(a & b) / len(a) if a else float("nan")
    out = dict(frac_eval_pert_in_fit=frac(ep, f), frac_eval_ctrl_in_fit=frac(ec, f),
               frac_fit_is_eval=(len(f & (ep | ec)) / len(f)) if f else float("nan"))
    if tf_cells_all is not None:
        out["other_tf_cells_in_fit"] = len((set(tf_cells_all) - ep) & f)
    return out


def remove_evidence(edges: dict, drop_sources: set) -> dict:
    """edges: (tf,target) -> {source_id: evidence_type}. Drop the given sources; keep an edge
    if any other source supports it. Returns surviving edges with remaining support."""
    out = {}
    for e, sup in edges.items():
        rem = {s: t for s, t in sup.items() if s not in drop_sources}
        if rem:
            out[e] = rem
    return out


def b_route_fraction(edges: dict, tf: str, perturb_types=("perturbation",)) -> dict:
    """For the regulon of `tf`: fraction of targets with any independent perturbation evidence,
    fraction supported ONLY by perturbation evidence. edges as in remove_evidence."""
    reg = {e: s for e, s in edges.items() if e[0] == tf}
    n = len(reg)
    if n == 0:
        return dict(n_targets=0, frac_any_pert=float("nan"), frac_only_pert=float("nan"))
    anyp = sum(any(t in perturb_types for t in s.values()) for s in reg.values())
    onlyp = sum(all(t in perturb_types for t in s.values()) for s in reg.values())
    return dict(n_targets=n, frac_any_pert=anyp / n, frac_only_pert=onlyp / n)
