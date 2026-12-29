"""C013 (Minaeva et al. 2025): build the 9 regulons per cell line exactly as benchmark/benchmark_with_decoupler_{cell}_comparison.py.

    /data/conda/envs/rba2-c013-dcp15/bin/python scripts/r4/c013/prep_nets.py OUTDIR

Inputs: Zenodo 13861224 regulons.zip (md5 87983b1c...) -> {cell}_regulon.tsv (columns as the script's
TF_target_mapping_filtered_merged_{cell}_..._cleaned.tsv), ChIP-Atlas_target_genes_{cell}.tsv, regnet_human.tsv, trrust_rawdata.human.tsv.
CollecTRI / DoRothEA: dc.get_collectri(split_complexes=False) / dc.get_dorothea() from the current OmniPath (version difference from 2024 recorded).
Only env changes vs. the original: input paths; regulon edge lists are saved (source, target) per cell line for run_benchmark.py.
"""
import sys, os, json, hashlib
import pandas as pd
import decoupler as dc

OUT = sys.argv[1]
R = "/data/rba2/raw/r4/c013/zenodo_13861224/regulons/"
CELL_FILE = {"K562": "K562", "MCF7": "MCF7", "HepG2": "HepG2"}
COLS = ["tf", "gene_symbol", "is_S2Mb", "is_M2Kb", "is_S100Kb", "is_M100Kb", "is_pls", "is_pels", "is_dels"]


def boolcol(s):
    # original: pandas read_table parses TRUE/FALSE as bool; MCF7/HepG2 fillna(False) for S100Kb/M100Kb
    if s.dtype == bool:
        return s
    return s.map({True: True, False: False, "TRUE": True, "FALSE": False, "True": True, "False": False}).fillna(False).astype(bool)


os.makedirs(OUT, exist_ok=True)
collectri = dc.get_collectri(organism="human", split_complexes=False)
dorothea = dc.get_dorothea(organism="human")
collectri.to_csv(f"{OUT}/collectri_omnipath_now.tsv", sep="\t", index=False)
dorothea.to_csv(f"{OUT}/dorothea_omnipath_now.tsv", sep="\t", index=False)
regnet = pd.read_table(R + "regnet_human.tsv", sep="\t", header=None).iloc[:, [0, 2]].drop_duplicates(); regnet.columns = ["source", "target"]
trrust = pd.read_table(R + "trrust_rawdata.human.tsv", sep="\t", header=None).iloc[:, 0:2].drop_duplicates(); trrust.columns = ["source", "target"]
summary = {"collectri_edges": len(collectri), "collectri_tfs": collectri.source.nunique(),
           "dorothea_edges": len(dorothea), "dorothea_tfs": dorothea.source.nunique(), "dorothea_levels": sorted(dorothea.confidence.unique().tolist())}
for cell, f in CELL_FILE.items():
    data = pd.read_table(R + f"{f}_regulon.tsv", sep="\t", usecols=COLS, low_memory=False)
    for c in COLS[2:]:
        data[c] = boolcol(data[c])
    cc = data.is_pls | data.is_pels | data.is_dels
    own = {}
    for name, col in [("S2Mb", "is_S2Mb"), ("M2Kb", "is_M2Kb"), ("S100Kb", "is_S100Kb"), ("M100Kb", "is_M100Kb")]:
        d = data.loc[data[col] & cc, ["tf", "gene_symbol"]].drop_duplicates(["tf", "gene_symbol"]); d.columns = ["source", "target"]; own[name] = d
    chip = pd.read_table(R + f"ChIP-Atlas_target_genes_{cell}.tsv", sep="\t").drop_duplicates(); chip.columns = ["source", "target"]
    tfs = set.intersection(set(collectri.source), set(own["M2Kb"].source), set(regnet.source), set(trrust.source), set(chip.source), set(dorothea.source))
    nets = {**own, "ChIP-Atlas": chip, "CollecTri": collectri, "Dorothea": dorothea, "RegNet": regnet, "TRRUST": trrust}
    for k, n in nets.items():
        n = n[n.source.isin(tfs)][["source", "target"]]
        n.to_csv(f"{OUT}/{cell}__{k}.tsv.gz", sep="\t", index=False)
        summary[f"{cell}__{k}_edges"] = len(n); summary[f"{cell}__{k}_tfs"] = n.source.nunique()
    summary[f"{cell}_common_tfs"] = len(tfs)
    pd.Series(sorted(tfs)).to_csv(f"{OUT}/{cell}__common_tfs.txt", index=False, header=False)
    print(cell, len(tfs), flush=True)
json.dump(summary, open(f"{OUT}/nets_summary.json", "w"), indent=1, default=int)
print(json.dumps(summary, indent=1, default=int))
