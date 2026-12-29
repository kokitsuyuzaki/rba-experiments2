"""C013: overlap map of the KnockTF experiments (K562, MCF7, HepG2) -> results/tables/r4_c013_sources.tsv.

    /data/conda/envs/rba2-dcp/bin/python scripts/r4/c013/make_sources.py RUNDIR

One row per KnockTF experiment (DataSet ID) of the three cell lines. Flags: in the authors' selection (TF logFC < -1),
in paper 02's 388 (same file and rule), in 02's CollecTRI-evaluated 279 (TF is a CollecTRI 8192729 source with >= 5 targets in
the matrix), evaluated by C013's M2Kb pair-common set (from RUNDIR long tables), present in the KnockTF 2.0 website table
(ProfileID + TF + Biosample; literature/04 download 2026-12-27).
"""
import sys, os
import pandas as pd

RUN = sys.argv[1]
Z = "/data/rba2/raw/p02/zenodo_7035528/"
META = pd.read_csv(Z + "knockTF_meta.csv", index_col=0)
genes = pd.read_csv(Z + "knockTF_expr.csv", index_col=0, nrows=0).columns
ct = pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv")
ct = ct[ct.target.isin(genes)].groupby("source").size(); ct_src = set(ct[ct >= 5].index)
kt2 = pd.read_csv("/data/rba2/raw/literature/04/knocktf2_human_datasets_20261227.tsv", sep="\t")
kt2_keys = set(zip(kt2.ProfileID.astype(str), kt2.TF, kt2.Biosample))
rows = []
for cell in ["K562", "MCF7", "HepG2"]:
    m = META[META["Biosample.Name"] == cell]
    ev = {}
    for cond in ["authors_selection", "selection_removed"]:
        f = f"{RUN}/long_{cell}_{cond}_M2Kb.tsv.gz"
        ev[cond] = set(pd.read_csv(f, sep="\t", usecols=["experiment"]).experiment) if os.path.exists(f) else set()
    for e, r in m.iterrows():
        pm = str(r["Pubmed.ID"])
        study = "ENCODE" if r["Data.Source"] == "ENCODE" else (r["Profile.ID"] if pm == "-" else f"PMID:{pm}")
        sel = r["logFC"] < -1
        notes = ";".join([f"authors_selection={'yes' if sel else 'no'}", f"TF_own_logFC={r['logFC']:.3f}",
                          f"in_02_388={'yes' if sel else 'no'}", f"in_02_collectri279={'yes' if (sel and r['TF'] in ct_src) else 'no'}",
                          f"c013_M2Kb_pair_eval_authors={'yes' if e in ev['authors_selection'] else 'no'}",
                          f"c013_M2Kb_pair_eval_selection_removed={'yes' if e in ev['selection_removed'] else 'no'}",
                          f"in_knocktf2_web_table={'yes' if (str(r['Profile.ID']), r['TF'], cell) in kt2_keys else 'no'}",
                          f"resample_study={study}", f"PMID={pm}", f"platform={r['Platform']}",
                          "05_overlap=05 used KnockTF 2.0 (website download; human FC<0.25 supplementary comparison) - its sample list is not available locally (unconfirmed)"])
        rows.append(dict(candidate_id="C013", figure_panel="Fig2C", source_study=r["Data.Source"], accession=r["Profile.ID"],
                         samples_or_cells=f"KnockTF:{e}", control="as in KnockTF2 (per-dataset control; not re-derived)", tf=r["TF"],
                         perturbation_type=r["Knock.Method"], timepoint="NA (not in KnockTF meta)", contrast_id=e, cell_line=cell, notes=notes))
out = pd.DataFrame(rows)
out.to_csv("results/tables/r4_c013_sources.tsv", sep="\t", index=False)
print(out.groupby("cell_line").size(), out.notes.str.contains("in_knocktf2_web_table=yes").groupby(out.cell_line).mean())
