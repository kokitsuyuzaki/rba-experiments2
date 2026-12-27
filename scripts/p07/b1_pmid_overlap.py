"""07 B1: map each experiment's GEO series/dataset to PubMed IDs (NCBI E-utilities, gds db) and count DoRothEA (database_20180915)
edges of the perturbed TF whose curated evidence cites (a) the experiment's own study PMID (route A candidate: same study,
contrast unclear) or (b) any other B1 study PMID. Writes results/tables/p07_b1_pmid_overlap.tsv and the accession->PMID map."""
import json, os, re, time, pathlib, requests, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]
B = "/data/rba2/raw/p07/data/regulons_QC/B1_perturbations/contrasts/TF_perturbation_confidence.csv"
CACHE = "/data/rba2/raw/p07/b1_geo_pmids.json"
E = pd.read_csv(B); E["acc"] = E.id.str.split(".").str[-1].str.split("-").str[0]
pm = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
U = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
for a in sorted(set(E.acc) - set(pm)):
    q = f"{a}[ACCN] AND ({'gds' if a.startswith('GDS') else 'gse'}[ETYP])"
    ids = requests.get(U + "esearch.fcgi", params=dict(db="gds", term=q, retmode="json"), timeout=60).json()["esearchresult"]["idlist"]; time.sleep(0.4)
    p = []
    if ids:
        s = requests.get(U + "esummary.fcgi", params=dict(db="gds", id=",".join(ids), retmode="json"), timeout=60).json()["result"]
        for i in ids: p += [str(x) for x in s[i].get("pubmedids", [])]
        time.sleep(0.4)
    pm[a] = sorted(set(p))
json.dump(pm, open(CACHE, "w"), indent=0)
D = pd.read_csv("/data/rba2/raw/p07/data/TF_target_sources/omnipath_scores/database_20180915.csv")
D["pms"] = D.pubmedID_from_curated_resources.fillna("-").astype(str).map(lambda s: frozenset(x for x in re.split(r"[^0-9]+", s) if x))
allB1 = frozenset().union(*map(frozenset, pm.values()))
rows = []
for r in E.itertuples():
    own = frozenset(pm.get(r.acc, [])); e = D[D.TF == r.tf]
    for lv in "ABCDE":
        el = e[e.score <= lv]   # cumulative levels A..E
        own_hit = el.pms.map(lambda s: bool(s & own)); oth_hit = el.pms.map(lambda s: bool(s & (allB1 - own)))
        only_own = el.pms.map(lambda s: bool(s) and s <= own)
        rows.append(dict(experiment=r.id, tf=r.tf, accession=r.acc, study_pmids=";".join(own), level=lv, n_edges=len(el),
                         n_edges_citing_own_study=int(own_hit.sum()), n_edges_only_own_study=int(only_own.sum()),
                         n_edges_citing_other_B1_study=int(oth_hit.sum())))
R = pd.DataFrame(rows); R.to_csv(ROOT / "results/tables/p07_b1_pmid_overlap.tsv", sep="\t", index=False)
x = R[R.level == "E"]
print("experiments", len(x), "| no PMID:", (x.study_pmids == "").sum(), "| own study cited for same TF (any level):", (x.n_edges_citing_own_study > 0).sum(),
      "| other B1 study cited:", (x.n_edges_citing_other_B1_study > 0).sum())
print(R.groupby("level").apply(lambda g: pd.Series(dict(exp_with_own=(g.n_edges_citing_own_study > 0).sum(), edges_own=g.n_edges_citing_own_study.sum(),
      edges_only_own=g.n_edges_only_own_study.sum(), exp_with_other=(g.n_edges_citing_other_B1_study > 0).sum(), tfs_scorable=(g.n_edges >= 5).sum()))).to_string())
