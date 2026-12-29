"""GEDI R2 cross-check (faster): decoupler-py 2.1.1 ulm / mlm on the evaluation batch, same signatures as 02_eval_decoupler.R.
python rba2-dcp (-I). Output eval_decoupler_scores_py.tsv.gz (same layout as the R output)."""
import numpy as np, pandas as pd, scipy.io, decoupler as dc
RUN = "/data/rba2/runs/r4_gedi_v1"
L = scipy.io.mmread(f"{RUN}/logcounts_all.mtx").tocsc()
genes = open(f"{RUN}/genes.txt").read().split(); cells = open(f"{RUN}/cells.txt").read().split()
meta = pd.read_csv(f"{RUN}/cells.tsv", sep="\t", dtype={"batch": str})
sig = pd.read_csv(f"{RUN}/train_signatures.tsv", sep="\t", dtype={"train_batch": str})
out = []
for tb in ["1", "2"]:
    eb = "2" if tb == "1" else "1"
    idx = np.where(meta.batch.values == eb)[0]
    X = pd.DataFrame(L[:, idx].T.toarray(), index=[cells[i] for i in idx], columns=genes)
    net = sig[(sig.train_batch == tb) & np.isfinite(sig.cohen)].rename(columns={"tf": "source", "gene": "target", "cohen": "weight"})[["source", "target", "weight"]]
    for m in ["ulm", "mlm"]:
        kw = dict(tmin=5)
        if m == "wmean": kw.update(times=100, seed=42)
        r = getattr(dc.mt, m)(data=X, net=net, verbose=False, **kw)
        es = r[0] if isinstance(r, tuple) else r
        if m == "wmean" and isinstance(r, tuple) and len(r) > 2: pass
        long = es.stack().reset_index(); long.columns = ["condition", "source", "score"]
        long["method"], long["train_batch"], long["eval_batch"] = m, tb, eb
        out.append(long)
        print(tb, m, es.shape, flush=True)
pd.concat(out)[["method", "train_batch", "eval_batch", "source", "condition", "score"]].to_csv(f"{RUN}/eval_decoupler_scores_py.tsv.gz", sep="\t", index=False)
