"""C020: BITFAM TF_used (deterministic part of BITFAM(), no model fit): TFs in all_TFs.txt that are among the input genes
and have > 10 GTRD targets among the input genes. Also records whether each TF's own gene is in its own target list (self-edge)."""
import os
import pandas as pd
RUN = "/data/rba2/runs/r4_c020_v1"; EXT = "/data/rba2/raw/r4/c020/code_unzip/BITFAM/inst/extdata/human"
genes = [g.upper() for g in open(f"{RUN}/hvg5000.txt").read().split()]
gs = set(genes)
allTF = open(f"{EXT}/all_TFs.txt").read().split()
rows = []
for t in [g for g in genes if g in set(allTF)]:
    tg = set(x.upper() for x in open(f"{EXT}/{t}").read().split())
    rows.append(dict(tf=t, n_targets_in_input=len(tg & gs), self_target=t in tg, used=len(tg & gs) > 10))
cells = pd.read_csv(f"{RUN}/cells.tsv", sep="\t")
pert = set(cells.tf) - {"Scramble"}
D = pd.DataFrame(rows)
D["perturbed_in_data"] = D.tf.isin(pert)
D.to_csv(f"{RUN}/bitfam_tf_used.tsv", sep="\t", index=False)
print("TF in input", len(D), "TF_used", D.used.sum(), "perturbed & used", (D.used & D.perturbed_in_data).sum())
print("perturbed TFs with a GTRD file:", sum(os.path.exists(f"{EXT}/{t}") for t in pert), "/", len(pert))
print(D[D.perturbed_in_data].to_string())
