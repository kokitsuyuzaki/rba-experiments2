"""Round 4, nonhuman_mabrent: Ma & Brent 2021 (yeast) Fig. 2A + own-mRNA baseline.

Inputs (author-published, GitHub BrentLab/TFA-evaluation ca1795c):
  Paper_Inputs/S{5,6,11,12,17,18,23,24}_* : 50-TF x 180-sample TFA matrices (author output) + TF labels
  Paper_Inputs/sample_labels.csv           : 180 column labels (179 perturbed TF ORFs + WT)
  NetworkConstruction/input/{kemmerenKO,zev15min}ExpressionMatrixTrimmed.csv : genes x 180 log2FC (WT col = 0),
      the expression input the methods receive (TF genes are removed by the authors before the 2nd fit).

Reproduction mirrors evaluateTFA.py (rankTFs / countDirected). Own-mRNA mirrors the same ranking rule:
  z-score of each candidate TF gene's log2FC across the 180 samples, rank within sample
  (KO: lower = perturbed, ZEV: higher = perturbed) with scipy percentileofscore (kind='rank').
Run: PYTHONPATH=scripts nice -n 10 /data/conda/envs/rba2-dcp/bin/python -I scripts/r4/nonhuman/mabrent.py
(-I ignores PYTHONPATH, so the script inserts scripts/ itself.)
"""
from __future__ import annotations
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import percentileofscore

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "scripts"))
from rba2.selfmrna import label_permutation_invariant  # noqa: E402

SRC = Path("/data/rba2/raw/r4/nonhuman/mabrent_github")
RUN = Path("/data/rba2/runs/r4_nonhuman_v1/mabrent")
RUN.mkdir(parents=True, exist_ok=True)

# Supplementary-file IDs -> (network, training data, evaluation data)
SETS = {
    "S5": ("ChIP-CC", "TFKO", "ZEV"), "S6": ("ChIP-CC", "ZEV", "TFKO"),
    "S11": ("ChIP-PC", "TFKO", "ZEV"), "S12": ("ChIP-PC", "ZEV", "TFKO"),
    "S17": ("DE-PC", "TFKO", "ZEV"), "S18": ("DE-PC", "ZEV", "TFKO"),
    "S23": ("PWM-PC", "TFKO", "ZEV"), "S24": ("PWM-PC", "ZEV", "TFKO"),
}
# Fig. 2A values stated in the text (two-direction averages)
REPORTED = {("ChIP-CC", "direction"): 0.66, ("ChIP-CC", "median_rank_pct"): 76.5,
            ("ChIP-PC", "median_rank_pct"): 92.0, ("DE-PC", "median_rank_pct"): 96.0}
EXPR_FILE = {"TFKO": "kemmerenKOexpressionMatrixTrimmed.csv", "ZEV": "zev15minExpressionMatrixTrimmed.csv"}
PDIR = {"TFKO": 0, "ZEV": 2}  # evaluateTFA -p flag: 0 decreased, 2 increased


def read_list(p):
    return [x.strip().strip('"').lstrip("﻿") for x in Path(p).read_text().split()]


def tfa_file(sid):
    return next((SRC / "Paper_Inputs").glob(f"{sid}_unlabeled_*.csv"))


def expectation(tfs, samples, pflag):
    lab = [s.split("_") for s in samples]
    return np.array([[pflag if t in l else 1 for l in lab] for t in tfs], dtype=float)


def zscore_rows(m: np.ndarray, log: bool) -> np.ndarray:
    out = m.copy().astype(float)
    for i in range(len(m)):
        v = [math.log(x + 0.0001, 2) for x in m[i]] if log else list(m[i].astype(float))
        out[i] = [(x - np.average(v)) / np.std(v) for x in v]
    return out


def rank_pcts(std: np.ndarray, expv: np.ndarray, tfs, samples):
    """Same loop as evaluateTFA.rankTFs on an already standardised matrix; returns per-unit records."""
    recs = []
    for j in range(expv.shape[1]):
        for i in np.where(expv[:, j] == 0)[0]:
            col = std[:, j] * -1
            recs.append(dict(tf=tfs[i], sample=samples[j], rank_pct=percentileofscore(col, col[i])))
        for i in np.where(expv[:, j] == 2)[0]:
            col = std[:, j]
            recs.append(dict(tf=tfs[i], sample=samples[j], rank_pct=percentileofscore(col, col[i])))
    return pd.DataFrame(recs)


def directed(vals: np.ndarray, expv: np.ndarray, tfs, wt=-1):
    recs = []
    for i in range(len(vals)):
        for j in range(vals.shape[1]):
            if expv[i, j] == 0:
                recs.append(dict(tf=tfs[i], correct=bool(vals[i, wt] > vals[i, j])))
            elif expv[i, j] == 2:
                recs.append(dict(tf=tfs[i], correct=bool(vals[i, wt] < vals[i, j])))
    return pd.DataFrame(recs)


def own_matrix(expr: pd.DataFrame, tfs):
    """candidates x samples own log2FC; NaN rows for unmeasured candidates (never zero-filled)."""
    return pd.DataFrame({t: (expr.loc[t] if t in expr.index else pd.Series(np.nan, index=expr.columns))
                         for t in tfs}).T


def main():
    samples = read_list(SRC / "Paper_Inputs/sample_labels.csv")
    expr = {k: pd.read_csv(SRC / "NetworkConstruction/input" / f, index_col=0) for k, f in EXPR_FILE.items()}
    for k, e in expr.items():
        assert list(e.columns) == samples, k
    per_unit, summ, own_desc = [], [], []
    for sid, (net, train, ev) in SETS.items():
        tfs = read_list(SRC / f"Paper_Inputs/{sid}_TF_labels.csv")
        tfa = np.genfromtxt(tfa_file(sid), delimiter=",")
        assert tfa.shape == (len(tfs), len(samples)), (sid, tfa.shape)
        expv = expectation(tfs, samples, PDIR[ev])
        # --- method (reproduction of evaluateTFA) ---
        m_rank = rank_pcts(zscore_rows(tfa, log=True), expv, tfs, samples)
        m_dir = directed(tfa, expv, tfs)
        # --- own mRNA (built from expression + candidate list only; no labels) ---
        build = lambda e, c: own_matrix(e, c)  # noqa: E731
        truth = {s: s for s in samples if s != "WT"}
        assert label_permutation_invariant(build, expr[ev], tfs, truth)
        own = own_matrix(expr[ev], tfs)
        n_unmeasured = int(own.isna().all(axis=1).sum())
        assert n_unmeasured == 0, f"{sid}: {n_unmeasured} unmeasured candidates (handle explicitly)"
        o = own.values.astype(float)
        o_rank = rank_pcts(zscore_rows(o, log=False), expv, tfs, samples)
        o_rank_raw = rank_pcts(o, expv, tfs, samples)  # sensitivity (a): no standardisation
        o_dir = directed(o, expv, tfs)
        u = (m_rank.rename(columns={"rank_pct": "method_rank_pct"})
             .merge(o_rank.rename(columns={"rank_pct": "own_rank_pct"}), on=["tf", "sample"])
             .merge(o_rank_raw.rename(columns={"rank_pct": "own_rank_pct_rawlfc"}), on=["tf", "sample"])
             .merge(m_dir.rename(columns={"correct": "method_dir_correct"}), on="tf")
             .merge(o_dir.rename(columns={"correct": "own_dir_correct"}), on="tf"))
        # own value in the perturbed sample (describe deletion/induction behaviour)
        u["own_log2fc"] = [float(expr[ev].loc[t, t]) for t in u.tf]
        u.insert(0, "supp_file", sid); u.insert(1, "network", net); u.insert(2, "train", train)
        u.insert(3, "eval", ev)
        per_unit.append(u)
        summ.append(dict(supp_file=sid, network=net, train=train, eval=ev, n_tf=len(tfs), n_units=len(u),
                         n_unmeasured=n_unmeasured,
                         method_median_rank_pct=float(np.median(m_rank.rank_pct)),
                         own_median_rank_pct=float(np.median(o_rank.rank_pct)),
                         own_median_rank_pct_rawlfc=float(np.median(o_rank_raw.rank_pct)),
                         method_direction=float(m_dir.correct.mean()), own_direction=float(o_dir.correct.mean())))
    pu = pd.concat(per_unit, ignore_index=True)
    sm = pd.DataFrame(summ)
    # sensitivity (b): own-mRNA alone over all 179 measured TF candidates (no method counterpart)
    allr = []
    for ev in ("TFKO", "ZEV"):
        tfs = [s for s in samples if s != "WT"]
        own = own_matrix(expr[ev], tfs)
        meas = [t for t in tfs if not own.loc[t].isna().all()]
        o = own.loc[meas].values.astype(float)
        r = rank_pcts(zscore_rows(o, log=False), expectation(meas, samples, PDIR[ev]), meas, samples)
        allr.append(dict(eval=ev, n_candidates=len(meas), n_unmeasured=len(tfs) - len(meas), n_units=len(r),
                         own_median_rank_pct_179=float(np.median(r.rank_pct)),
                         own_frac_rank1=float((r.rank_pct >= 100 - 1e-9).mean())))
    pu.to_csv(RUN / "per_unit.tsv", sep="\t", index=False)
    sm.to_csv(RUN / "summary_by_direction.tsv", sep="\t", index=False)
    pd.DataFrame(allr).to_csv(RUN / "own_all179.tsv", sep="\t", index=False)
    print(sm.to_string()); print(pd.DataFrame(allr).to_string())
    return pu, sm


if __name__ == "__main__":
    main()
