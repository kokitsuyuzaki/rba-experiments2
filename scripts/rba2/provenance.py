"""Experiment identity: contrast ids and alias clustering into source experiments."""
from __future__ import annotations
import hashlib

CONTRAST_FIELDS = ("study", "experiment", "cell_system", "tf", "direction", "timepoint",
                   "treatment", "control_group")


def contrast_id(**kw) -> str:
    missing = [f for f in CONTRAST_FIELDS if f not in kw]
    if missing:
        raise ValueError(f"missing fields {missing}")
    key = "|".join(str(kw[f]) for f in CONTRAST_FIELDS)
    return "c_" + hashlib.sha1(key.encode()).hexdigest()[:12]


class UnionFind:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


def source_experiments(records, same_as_pairs) -> dict:
    """records: ids; same_as_pairs: (id1,id2) pairs with PRIMARY evidence of identity
    (same GSM set, same file hash ...). Returns id -> source_experiment_id (min member)."""
    uf = UnionFind()
    for r in records:
        uf.find(r)
    for a, b in same_as_pairs:
        uf.union(a, b)
    return {r: uf.find(r) for r in records}


def classify_overlap(eval_rec: dict, res_rec: dict) -> str:
    """Classify the A-route overlap between one evaluation contrast and one resource record.

    Fields (each may be None = unknown): samples (set of GSM), control_samples (set),
    contrast (hashable perturbation-vs-control id), study (GSE/PMID), tf.
    Returns one of: confirmed_same_contrast, eval_samples_only, control_only, same_study_contrast_unclear,
    lead_same_tf_or_study, refuted, unknown.
    Only shared samples AND shared contrast (or identical contrast id) are 'confirmed'.
    """
    es, rs = eval_rec.get("samples"), res_rec.get("samples")
    ec, rc = eval_rec.get("contrast"), res_rec.get("contrast")
    ecs, rcs = eval_rec.get("control_samples"), res_rec.get("control_samples")
    if ec is not None and rc is not None and ec == rc:
        return "confirmed_same_contrast"
    if es is not None and rs is not None:
        pert_shared = bool(set(es) & set(rs))
        ctrl_shared = bool(ecs and rcs and set(ecs) & set(rcs))
        if pert_shared and ctrl_shared:
            return "confirmed_same_contrast"
        if pert_shared:
            return "eval_samples_only"
        if ctrl_shared:
            return "control_only"
        return "refuted"
    if eval_rec.get("study") and eval_rec.get("study") == res_rec.get("study"):
        return "same_study_contrast_unclear"
    if eval_rec.get("tf") and eval_rec.get("tf") == res_rec.get("tf"):
        return "lead_same_tf_or_study"
    return "unknown"
