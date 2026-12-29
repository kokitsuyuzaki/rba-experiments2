"""Write docs/search_round4_selfmrna.tsv and docs/search_round4_selfmrna_preprints.tsv (search4).
Decisions were made from titles/abstracts/full text and code only; no own-mRNA result was computed or read."""
import csv, json, sys
REPO = sys.argv[1]; RAW = "/data/rba2/raw/r4/search4/run1"; RUN = "/data/rba2/runs/r4_search4_v1"
D = "2026-12-28"
cols = ["search_date", "source", "query", "n_hits_examined", "candidate_id", "citation", "doi", "figure_panel", "url", "first_decision", "reason"]
rows = []
pq = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(f"{RUN}/per_query_counts.tsv")}
E = {}
for q in ["E1","E2","E3","E4","E5","E6","E7","E8","E9","E10","E11"]:
    recs = [json.loads(l) for l in open(f"{RAW}/epmc_{q}.jsonl")]
    E[q] = (recs[0]["query"] if recs else None, recs[0]["hitCount"] if recs else 0)
E["E3"] = ('Genga AND "TF perturbations"', 0)
for q, (qs, hc) in E.items():
    n, npf = (pq[q][1], pq[q][2]) if q in pq else ("0", "0")
    rows.append([D, "EuropePMC REST (full-text search)", f"{q}: {qs}", f"{hc} hits; {n} unique records retrieved; {npf} passed title/abstract TF-activity filter and were title-screened",
                 f"Q-{q}", "", "", "", "https://www.ebi.ac.uk/europepmc/webservices/rest/search", "query_record", "Search record; candidate rows below"])
cbe = {}; cbo = {}
for l in open(f"{RAW}/epmc_citedby.jsonl"):
    r = json.loads(l); cbe[r["seed"]] = (r["seed_doi"], r["seed_pmid"], r["n_citing_total"], r["hitCount"], r["query"])
for l in open(f"{RAW}/openalex_citedby_kw.jsonl"):
    r = json.loads(l); cbo[r["seed"]] = (r["seed_doi"], r["wid"], r["n_citing_total"], r["count"], r["search"])
for s, (doi, pmid, tot, hc, q) in cbe.items():
    npf = pq.get(f"CBE_{s}", ["", "0", "0"])[2]
    rows.append([D, "EuropePMC REST cited-by (CITES:<pmid>_MED + keyword clause)", q, f"{tot} citing records in Europe PMC; {hc} matched keyword clause and were retrieved; {npf} passed TF-activity filter (title-screened)",
                 f"Q-CBE-{s}", f"seed {s}", doi, "", "https://www.ebi.ac.uk/europepmc/webservices/rest/search", "query_record", "Citing-paper search"])
for s, (doi, wid, tot, hc, q) in cbo.items():
    npf = pq.get(f"CBO_{s}", ["", "0", "0"])[2]
    got = pq.get(f"CBO_{s}", ["", "0", "0"])[1]
    rows.append([D, "OpenAlex API cited-by (filter=cites:<W> + search)", f"cites:{wid} AND search='{q}'", f"{tot} citing works; {hc} keyword matches; top {got} by relevance retrieved (cap 200/seed); {npf} title-screened",
                 f"Q-CBO-{s}", f"seed {s}", doi, "", "https://api.openalex.org/works", "query_record", "Citing-paper search; OpenAlex returns no abstract in this call, titles only. Cap of 200 per seed is a recall limit"])
rows.append([D, "Crossref API", "works/10.21203/rs.3.rs-11948893/v1; works/10.1101/gr.281171.125; title query for GRETA", "3", "Q-CR", "", "", "", "https://api.crossref.org/works", "query_record", "Metadata only (version/relationship checks)"])
rows.append([D, "bioRxiv API", "details/biorxiv/10.64898/2026.11.02.763749; 10.64898/2026.07.10.737848; 10.1101/2024.12.20.629764", "3", "Q-BX", "", "", "", "https://api.biorxiv.org/details/biorxiv/", "query_record", "Version/published-status checks; bioRxiv full-text XML blocked (HTTP 520 Cloudflare)"])
C = [
 # Task 2
 ["C044", "Ren L, Duren Z. Resolving how genetic perturbations act through gene regulatory paths (REGA-perturb). bioRxiv 10.64898/2026.11.02.763749 v1 2026-11-03, v2 2026-12-08; Research Square 10.21203/rs.3.rs-11948893/v1 (2026-12-17; status 'In Review', Nature Biotechnology, editorial decision 'revise' 2026-12-09)", "10.64898/2026.11.02.763749", "Fig. 4a-c (main); Suppl. Fig. 6a-c (AUROC)", "https://www.researchsquare.com/article/rs-11948893/v1", "include",
  "NOT peer-reviewed -> listed in separate preprint table. Task = perturbed vs control cell discrimination for 35/262/41 'unseen' TFs (K562 essential, K562 GWPS, HepG2) by regulon activity = mean expression of top-200 predicted targets; competitors PCC, GRNBoost2, CellOracle; no own-mRNA competitor in Fig. 4 (TF's own expression appears only as a direction-agreement check in Fig. 5e, a different task). AUPR ratio = max over ascending/descending ranking (direction chosen post hoc per TF); a fixed-direction (KD: lower=perturbed) value is not reported. Whether the top-200 regulon can contain the TF itself, and whether evaluation is on metacells or single cells, unconfirmed (Methods silent). Per-TF values not found in the PDF; code at github.com/Durenlab/REGA-perturb (not inspected)"],
 ["R301", "Deng Y et al., 2026, Genome Res 36(4):785, NeighbourNet (preprint bioRxiv 10.1101/2025.03.27.645629 merged)", "10.1101/gr.281171.125", "Fig. 2G (main; Papalexi 2021 THP-1 CRISPR, 5 TFs); Suppl. Fig. S1 (Dixit 2016 Perturb-seq D7/D13, smaller batch clusters, AUCell variant)", "https://doi.org/10.1101/gr.281171.125", "already_compared",
  "Fig. 2G legend: 'TF expression was served as a baseline'; Results: CoETAS outperformed ETAS and raw TF expression on average. Supplemental code (Zenodo 10.5281/zenodo.18591810, record 18591811): baseline = log-normalised RNA 'data' slot of the perturbed TF; cells = perturbed + control; pROC::roc default direction='auto' (direction chosen per predictor per TF, so every AUC >= 0.5) for all predictors incl. expression. The Dixit (D7/D13) code also computes a 'TF Expression' column next to ETAS/CoETAS; whether Suppl. Fig. S1 displays it is unconfirmed (Supplemental_Material.pdf not retrievable: PMC/cshlp HTTP 403/429). Per-TF AUC values only in figures (not in code outputs). n=5 TFs -> report per-TF only. Reproduction class, not a new own-mRNA addition"],
 ["C049", "Badia-i-Mompel P et al., Comparison and evaluation of methods to infer gene regulatory networks from multimodal single-cell data (GRETA). bioRxiv 10.1101/2024.12.20.629764 v1 2024-12-21, v2 2025-02-13 (no published version found via bioRxiv API/Crossref)", "10.1101/2024.12.20.629764", "TF-activity 'mechanistic' metric (workflow/scripts/anl/metrics/mech/tfa.py)", "https://github.com/saezlab/greta", "supplementary",
  "GRN benchmark, not a TFA-method claim. TF-activity metric: KnockTF experiments filtered to matched tissue AND own logFC < -0.5 (own-mRNA inclusion filter); per experiment ULM of the GRN regulon of the perturbed TF only; TP = score<0 & FDR<0.05; precision/recall/F0.1. Not a ranking among TFs, so an own-mRNA competitor is structurally degenerate (all included experiments have own logFC<-0.5 by construction). Zenodo 17872739 hg38_prt_knocktf_mat/meta: 907 x 21,985, values and metadata identical (max|diff|=0) to paper-02 Zenodo 7035528 knockTF_expr/meta (35.1% exact zeros; unmeasured genes not distinguishable from 0). Not an independent substitute for 02's matrix; C013 uses decoupler's KnockTF benchmark (same Zenodo source likely; not verified by search4)"],
 # registered (other agents)
 ["C010", "Chen C et al., 2024, npj Syst Biol Appl (TIGER)", "10.1038/s41540-024-00386-w", "Fig. 3a,b", "", "include", "Registered in round-4 README; handled by agent c010; not analysed by search4. Hit by E1/E5 and cited-by P03/P07/P08/VIPER"],
 ["C013", "Minaeva M et al., 2025, NAR Genom Bioinform", "10.1093/nargab/lqae178", "Fig. 2", "", "include", "Registered; agent c013; not analysed. Hit by cited-by P02/P06/P07/P08/Replogle"],
 ["C015", "Alvarez MJ et al., 2016, Nat Genet (VIPER)", "10.1038/ng.3593", "Fig. 1e, Table 2", "", "include", "Registered; agent c015; not analysed. Hit by E2 ('silenced gene' AND VIPER AND ranking) and E6"],
 ["C018", "Zandigohar M et al., 2025, Bioinformatics (scRegulate; preprint 10.1101/2025.04.17.649372 merged)", "10.1093/bioinformatics/btaf638", "Fig. 3B (conditional)", "", "supplementary", "Registered; agent c018; not analysed"],
 ["C020", "Gao S et al., 2021, Genome Res (BITFAM)", "10.1101/gr.265595.120", "Fig. 6B", "", "include", "Registered; agent c020; not analysed. Hit by E1/E4/E8"],
 ["GEDI", "Madrigal et al. (GEDI)", "", "Suppl. Fig. 11", "", "include", "Registered; agent gedi; not analysed. Not retrieved by the search4 queries (recall gap: no TF-activity wording in title/abstract)"],
 ["RegEnrich", "Tao W et al., 2022, Commun Biol (RegEnrich)", "10.1038/s42003-021-02991-5", "Table 1", "", "include", "Registered; agent regenrich; not analysed. Hit by E2"],
 ["CelEst", "Perez MF, 2025, Genetics (CelEst; preprint 10.1101/2024.06.26.597625 merged)", "10.1093/genetics/iyae189", "main", "", "include", "Registered (non-human, separate aggregate); agent nonhuman"],
 ["MaBrent", "Ma CZ & Brent MR, 2021, Bioinformatics", "10.1093/bioinformatics/btaa947", "main", "", "include", "Registered (non-human); agent nonhuman"],
 ["HollandMouse", "Holland CH et al., 2020, BBA Gene Regul Mech (preprint bioRxiv 10.1101/532739 merged)", "10.1016/j.bbagrm.2019.194431", "main", "", "include", "Registered (non-human); agent nonhuman"],
 ["C017", "Lu Z et al., 2024, Brief Bioinform", "10.1093/bib/bbae366", "main", "", "different_input", "Registered; agent c017"],
 ["BARTweb", "BARTweb", "", "main", "", "different_input", "Registered; agent bartweb. Not retrieved by search4 queries"],
 ["TRAPT", "Zhang G et al., 2025, Nat Commun (TRAPT)", "10.1038/s41467-025-58921-0", "main", "", "different_input", "Registered; agent trapt. Hit by E1/E6/E7"],
 # new screened (abstract / full text)
 ["S401", "Tudose C, Bond J, Ryan CJ, 2023, NAR Cancer", "10.1093/narcan/zcad056", "main", "", "exclude", "Different task: predicting CRISPR dependency (essentiality) from inferred regulatory activity vs mRNA abundance; mRNA reported better. Not perturbed-TF identification; noted as related evidence only"],
 ["S402", "Wu M et al., 2025, arXiv 2410.03380 (causal differential networks; perturbation-target identification)", "10.48550/arxiv.2410.03380", "", "", "exclude", "Identifies intervened genes of any type (not TF activity); outside RBA2 scope (TFA estimation)"],
 ["S403", "Schwartz L et al., 2026, bioRxiv (ExPert)", "10.64898/2026.11.02.762549", "", "", "exclude", "Perturbation retrieval from cell state (any gene); not TFA"],
 ["S404", "Fernandez-Lozano C, 2026, Research Square", "10.21203/rs.3.rs-11961451/v1", "", "", "exclude", "GRN/transfer prediction of KO expression response (expression prediction, not TFA); preprint"],
 ["S405", "Uddin MM et al., 2026, bioRxiv (BioSensor-X)", "10.64898/2026.11.22.768397", "", "", "exclude", "E. coli TF prioritisation for biosensor ligands; not genetic TF perturbation identification"],
 ["S406", "Siahpirani AF et al., 2025, bioRxiv (MERLIN+P+TFA)", "10.1101/2025.06.09.658650", "", "", "exclude", "TFA used for GRN edge inference; evaluated on GRN quality (abstract); no perturbed-TF identification claim found in abstract"],
 ["S407", "Trescher S, Münchmeyer J, Leser U, 2017, BMC Syst Biol", "10.1186/s12918-017-0419-z", "", "", "exclude", "Full text (PMC5369021): framework comparison of optimisation-based TFA models; TF own expression is a model switch term (input), not a competitor on a perturbation-identification metric. Successor C012 (2019) already_compared"],
 ["S408", "Mahajan G, Mande SC, 2015, PLoS One", "10.1371/journal.pone.0142147", "", "", "different_input", "TF enrichment from a DEG list (set input); full text PMC4642966 has no own-expression comparison"],
 ["S409", "Tjärnberg A et al., 2024, Genome Biol (SupirFactor)", "10.1186/s13059-023-03134-1", "", "", "exclude", "Full text PMC10797903: TFA vs TF RNA shown for yeast cell cycle/rapamycin (descriptive), GRN evaluation; no perturbed-TF identification benchmark"],
 ["S410", "Meshcheryakov GA et al., 2026 (MARADONER)", "10.1145/3822521.3822537", "", "", "unresolved", "Abstract only (motif activity response analysis); full text not accessed; no evidence of a TF-perturbation benchmark in abstract"],
 ["S411", "Trauernicht M et al., 2026, Mol Syst Biol (preprint 10.64898/2026.01.05.697632 merged)", "10.1038/s44320-026-00240-7", "", "", "exclude", "ATAC-seq-inferred TFA vs reporter assays under signalling perturbations; not RNA-based, no genetic TF perturbation ranking"],
 ["S412", "Berchtold E, Csaba G, Zimmer R, 2016, PLoS One", "10.1371/journal.pone.0164513", "", "", "exclude", "Consistency score (i-score) for TFA results; not perturbation-label evaluation"],
 ["S413", "Morin A et al., 2023, Genome Res", "10.1101/gr.277273.122", "", "", "exclude", "TR-target ranking (edge level) from ChIP + perturbation data"],
 ["S414", "Huang C et al., 2026, Nat Commun (scDNS)", "10.1038/s41467-026-71507-8", "", "", "exclude", "Network-divergence gene prioritisation; not TFA benchmark with known TF perturbations (abstract)"],
 ["S415", "Azofeifa JG et al., 2018, Genome Res (eRNA TFEA)", "10.1101/gr.225755.117", "", "", "different_input", "Nascent-transcription/eRNA motif colocalisation; stimuli rather than TF knockdown"],
 ["S416", "Sousa A et al., 2023, Mol Syst Biol", "10.15252/msb.202110631", "", "", "exclude", "Pan-cancer kinase/TF activity landscape; no new perturbation benchmark claim (abstract)"],
 ["S417", "Osmanbeyoglu HU et al., 2019, Nat Commun (PSIONIC)", "10.1038/s41467-019-12291-6", "", "", "exclude", "Validation by drug sensitivity correlation, not TF perturbation identification"],
 ["S418", "Carrino C et al., 2025, NAR Genom Bioinform", "10.1093/nargab/lqaf068", "", "", "exclude", "Patient-specific TF activity in LUAD; no perturbation benchmark"],
 ["S419", "Rogers S et al., 2007; Li Z et al., 2006; Zacher B et al., 2012; Chen W et al., 2010 (early TFA models)", "10.1186/1471-2105-8-s2-s2", "", "", "exclude", "Synthetic data / yeast-E. coli time courses; no knockdown-ranking claim (abstracts). Grouped row (4 papers): 10.1093/bioinformatics/btk034, 10.1093/bioinformatics/bts257, 10.1109/iembs.2010.5627641"],
 ["S420", "Andrews E et al., 2017, PLoS Comput Biol (icTAIR)", "10.1371/journal.pcbi.1005340", "", "", "exclude", "Target refinement / prognosis; no perturbation benchmark (abstract)"],
 ["S421", "Jiménez S et al., 2023, Cell Rep Methods (FateCompass)", "10.1016/j.crmeth.2023.100512", "", "", "exclude", "Lineage regulator identification (in silico + differentiation)"],
 ["S422", "Guo S et al., 2026, Nucleic Acids Res (GPSAdb 2.0)", "10.1093/nar/gkaf1077", "", "", "exclude", "Database of knockdown transcriptomes; no TFA method comparison"],
 ["S423", "Thatikonda V et al., 2024, Cell Rep", "10.1016/j.celrep.2024.114175", "", "", "exclude", "TF activity vs genetic dependency associations"],
 ["S424", "Faroque O et al., 2026, bioRxiv (TNBC CRISPRi GRN)", "10.64898/2026.11.20.768082", "", "", "exclude", "GRN reconstruction; edge-level"],
 ["S425", "Olbei M et al., 2026, mSystems (SalmonAct)", "10.1128/msystems.01239-25", "", "", "unresolved", "Salmonella TF regulon resource (non-human); whether a TF-mutant benchmark is included unconfirmed (Europe PMC full text empty)"],
 ["S426", "Lopez-Dominguez R et al., 2021, Life (SLE TFA)", "10.3390/life11040299", "", "", "exclude", "Disease stratification; no perturbation benchmark"],
 ["S427", "Kendiukhov I, 2026 (Sci Rep; BMC Bioinformatics)", "10.1038/s41598-026-81854-7", "", "", "exclude", "GRN evaluation-protocol audits (edge level); related audits C056/C057/R303 already recorded. Second DOI 10.1186/s12859-026-06764-x"],
 ["S428", "Fu Y et al., 2011 BMC Bioinformatics; Yang YL et al., 2005 BMC Genomics; Everett LJ et al., 2011 NAR; Tchourine K et al., 2018 Cell Rep; MacNeil LT et al., 2015 Cell Syst", "10.1186/1471-2105-12-233", "", "", "exclude", "Non-human (E. coli/yeast/C. elegans) GRN or TFA modelling without a knockdown-ranking comparison (abstracts). Grouped row; DOIs 10.1186/1471-2164-6-90, 10.1093/nar/gkr172, 10.1016/j.celrep.2018.03.048, 10.1016/j.cels.2015.08.003"],
]
for c in C:
    rows.append([D, "screening (title/abstract; full text/code where stated)", "see Q- rows", "", *c])
with open(f"{REPO}/docs/search_round4_selfmrna.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(cols); w.writerows(rows)
pcols = cols + ["review_status", "metric_direction_rule", "fixed_direction_available", "per_unit_values_available"]
prow = [D, "Research Square PDF v1 + bioRxiv API", "REGA-perturb", "1", *C[0], "not peer-reviewed (Research Square 'In Review' at Nature Biotechnology; decision 'revise' 2026-12-09; bioRxiv v2 2026-12-08)",
        "AUPR ratio = max(AUPR ratio ascending, AUPR ratio descending) per unseen TF (Fig. 4 legend; Suppl. Fig. 6 AUROC same rule)", "no (not reported)", "no in PDF (violin plots; means 2.07/2.08/2.04 vs baselines 1.38-1.62); code/outputs not inspected"]
with open(f"{REPO}/docs/search_round4_selfmrna_preprints.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(pcols); w.writerow(prow)
print(len(rows), "rows")
