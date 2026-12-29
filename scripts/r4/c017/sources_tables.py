"""Overlap maps (results/tables/r4_{c017,bartweb,trapt}_sources.tsv) for the KnockTF v1 experiments used by the three papers.
Usage: python -I sources_tables.py <c017 run dir> <bartweb run dir> <trapt TF-panel experiment list source: SD6 xlsx> <SD1 xlsx> <repo>
"""
import sys

import pandas as pd

ktrun, bwrun, sd6p, sd1p, repo = sys.argv[1:6]
meta = pd.read_csv(f"{ktrun}/kt_meta.tsv", sep="\t")
sel02 = meta["logFC_02"] < -1  # 02 (CollecTRI) selection rule on its own (Zenodo 7035528) meta table


def rows(df, cid, panel, extra):
    out = []
    for _, r in df.iterrows():
        src = r.resample_pmid.replace("PMID:", "PMID ") if isinstance(r.resample_pmid, str) else ""
        out.append(dict(candidate_id=cid, figure_panel=panel, source_study=src, accession=r.ProfileID,
                        samples_or_cells=f"case n={r.Case}; control n={r.Control} (TRAPT Supplementary Data 5)",
                        control="matched control samples of the same series (KnockTF v1 contrast)", tf=r.tf,
                        perturbation_type=r["Knock.Method"], timepoint="not recorded", contrast_id=f"KnockTFv1:{r.sample_id}",
                        cell_line=r.BiosampleName,
                        notes=(f"02-format ID {r.id_02_format} (Zenodo 7035528); in 02 logFC<-1 selection: {bool(r.logFC_02 < -1)}; "
                               f"identical table to: {r.dup_group if isinstance(r.dup_group, str) and r.dup_group else "none"}; " + extra(r))))
    return pd.DataFrame(out)


c017 = rows(meta, "c017", "Fig. 6 (all 570)", lambda r: f"ranking-list column {r.column_id}")
c017.to_csv(f"{repo}/results/tables/r4_c017_sources.tsv", sep="\t", index=False)

bw = pd.read_csv(f"{bwrun}/bartweb_512.tsv", sep="\t")
m_bw = meta[meta.sample_id.isin(bw.sample_id)].merge(bw[["sample_id", "tf_in_bartweb_lib"]], on="sample_id")
b = rows(m_bw, "bartweb", "Fig. 3A (512 lists; 354 with TF in BARTweb library)", lambda r: f"TF in BARTweb 918-TR library: {r.tf_in_bartweb_lib}")
b.to_csv(f"{repo}/results/tables/r4_bartweb_sources.tsv", sep="\t", index=False)

sd1 = pd.read_excel(sd1p, header=2)
s = sd1["TR Sample"].astype(str)
TF = set(s.str.split("@").str[0][s.str.contains("Sample")])
sd6 = pd.read_excel(sd6p, header=2)
m_t = meta[meta.sample_id.isin(sd6.DatasetID)].copy()
m_t["tf_panel"] = m_t.tf.isin(TF)
t = rows(m_t, "trapt", "Fig. 2a (570; TF panel = 400)", lambda r: f"TRAPT TF panel: {r.tf_panel}; TRAPT re-ran DE itself (input sets not public)")
t.to_csv(f"{repo}/results/tables/r4_trapt_sources.tsv", sep="\t", index=False)
print(len(c017), len(b), len(t), int(sel02.sum()), "in 02 selection among 570")
