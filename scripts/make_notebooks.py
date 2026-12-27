"""Generate notebooks/<ID>_<name>.ipynb (one per paper). Each notebook documents the run commands and reloads results/tables to
show the reproduction, route exposure and intervention numbers for that paper. Heavy computation lives in scripts/ and run dirs.
Usage: python scripts/make_notebooks.py && jupyter nbconvert --execute --inplace notebooks/*.ipynb"""
import pathlib, nbformat as nbf
ROOT = pathlib.Path(__file__).resolve().parents[1]; NB = ROOT / "notebooks"; NB.mkdir(exist_ok=True)
P = {
 "01": ("zhu2026", "Zhu et al. 2026 — single-cell TFA benchmark (8 methods, 17 datasets)",
        ["bash scripts/p01/pipeline_parallel.sh   # patched filter.py + self-expression arms, per dataset",
         "python scripts/p01/reaggregate.py; python scripts/p01/intersections.py; python scripts/p01/compare_ulm.py",
         "Rscript scripts/p01/metatf_merge_crestrict.R <expr> <TFs> <prior> <ctrl_cells> all|ctrl|rand1 <out>   # env rba2-metatf",
         "python scripts/p01/eval_metatf_arms.py"],
        ["p01_reaggregate.tsv", "p01_ulm_repro.tsv", "p01_common_set_claims.tsv", "p01_own_mrna_baseline.tsv"]),
 "02": ("collectri", "Müller-Dott et al. 2023 — CollecTRI",
        ["python scripts/p02/official_benchmark_v120_all.py   # env rba2-dcp12 (decoupler 1.2.0)",
         "python scripts/p02/intervention_pmid.py <out> 20; python scripts/p02/sign_rule_split.py <out>",
         "python scripts/p02/common_set.py <out>; python scripts/p02/common_set.py <out> Aremoved"],
        ["p02_official_v120_median_all.csv"]),
 "03": ("holland2020", "Holland et al. 2020 — footprint methods on scRNA-seq",
        ["python scripts/zip_partial_fixoffset.py <zenodo output.zip> /data/rba2/raw/p03 'in_vitro_benchmark/'",
         "Rscript scripts/p03/reaggregate_fig3a.R   # env rba2-r"],
        ["p03_fig3a_vs_reported.tsv", "p03_fig3a_bootstrap.tsv"]),
 "04": ("metatf", "Hu et al. 2025 — metaTF/scATFR",
        ["# audited through 01 (metaTF as a compared method); scATFR 0.1.9 release installed in env rba2-metatf (patch 01/0003)"], []),
 "05": ("tfactprofiler", "TFActProfiler",
        ["python scripts/p01/added_comparators.py   # TFActProfiler regulons scored on 01 data"], []),
 "06": ("chea3", "Keenan et al. 2019 — ChEA3",
        ["python scripts/p06/chea3_bench.py <out>"], []),
 "07": ("dorothea", "Garcia-Alonso et al. 2019 — DoRothEA",
        ["python scripts/zip_partial_fixoffset.py <zenodo data.zip> /data/rba2/raw/p07 <patterns>",
         "Rscript scripts/p07/b1_reaggregate.R B1 <out>; python scripts/p07/b1_pmid_overlap.py",
         "python scripts/p07/b1_selection_split.py 200 20 as_coded|intended"],
        ["p07_b1_levels_vs_reported.tsv", "p07_b1_pmid_overlap.tsv"]),
 "08": ("decoupler", "Badia-i-Mompel et al. 2022 — decoupleR",
        ["cd /data/rba2/runs/r08_official_rna_v1/repo && Rscript --vanilla R/process/run_rna_bench.R   # env rba2-r, decoupleRBench 0.1.0 + patches/08"],
        ["p08_rna_official_vs_reported.tsv"]),
}
for pid, (name, title, cmds, tables) in P.items():
    nb = nbf.v4.new_notebook(); c = nb.cells
    c.append(nbf.v4.new_markdown_cell(f"# {pid} {title}\n\nAudit notes: `docs/audits/{pid}.md`; literature note: `docs/literature/{pid}.md`.\n\n"
                                      "Run commands (executed outside the notebook; outputs in `$RBA2_DATA_ROOT/runs`):\n\n```\n" + "\n".join(cmds) + "\n```"))
    c.append(nbf.v4.new_code_cell("import pandas as pd, pathlib\npd.set_option('display.width', 200)\nT = pathlib.Path('../results/tables')"))
    c.append(nbf.v4.new_markdown_cell("## Reproduction of reported values"))
    c.append(nbf.v4.new_code_cell(f"R = pd.read_csv(T/'reproduction.tsv', sep='\\t', dtype={{'paper_id': str}})\nr = R[R.paper_id == '{pid}']\n"
                                  "print(r.status.value_counts().to_string() if len(r) else 'no reproduced values yet')\nr.head(40)"))
    c.append(nbf.v4.new_markdown_cell("## Route exposure (bounds)"))
    c.append(nbf.v4.new_code_cell(f"E = pd.read_csv(T/'exposure.tsv', sep='\\t', dtype={{'paper_id': str}})\nE[E.paper_id == '{pid}'][['method_or_resource','route','N','lower','upper','tracked','evidence']]"))
    c.append(nbf.v4.new_markdown_cell("## Paired interventions and claims"))
    c.append(nbf.v4.new_code_cell(f"Pd = pd.read_csv(T/'paired.tsv', sep='\\t', dtype={{'paper_id': str}})\ndisplay(Pd[Pd.paper_id == '{pid}'])\n"
                                  f"C = pd.read_csv(T/'claims.tsv', sep='\\t', dtype={{'paper_id': str}})\nC[C.paper_id == '{pid}']"))
    for t in tables:
        c.append(nbf.v4.new_markdown_cell(f"### `{t}`"))
        c.append(nbf.v4.new_code_cell(f"pd.read_csv(T/'{t}', sep='\\t' if '{t}'.endswith('.tsv') else ',').head(30)"))
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    nbf.write(nb, NB / f"{pid}_{name}.ipynb")
print("written", len(P))
