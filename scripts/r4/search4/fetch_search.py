"""Round-4 search (search4): Europe PMC keyword queries + OpenAlex cited-by of seed papers.
Writes raw JSON-lines to /data/rba2/raw/r4/search4/<run>/ . No scoring."""
import json, os, sys, time, urllib.parse, urllib.request
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
UA = {"User-Agent": "rba2-literature-audit/0.1"}
def get(url):
    time.sleep(1)
    for k in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                return json.load(r)
        except Exception as e:
            time.sleep(30 * (k + 1)); err = e
    raise err
EPMC = {
 "E1": '"transcription factor activity" AND (knockdown OR knockout OR CRISPRi) AND (rank OR AUROC)',
 "E2": '"silenced gene" AND VIPER AND ranking',
 "E3": 'Genga AND "TF perturbations"',
 "E4": '("TF activity" OR "transcription factor activity" OR "regulon activity") AND ("Perturb-seq" OR CRISPRi OR "CRISPR screen") AND (AUROC OR AUPRC OR "area under")',
 "E5": '("TF activity" OR "transcription factor activity") AND ("TF expression" OR "mRNA expression of the TF" OR "expression of the TF itself") AND (knockdown OR knockout OR perturbation) AND (benchmark OR AUROC OR rank)',
 "E6": '("master regulator" OR "regulator activity" OR "upstream regulator") AND (knockdown OR knockout OR silencing) AND (rank OR AUROC) AND (benchmark OR "gold standard")',
 "E7": '(knockTF OR "KnockTF") AND (activity OR benchmark)',
 "E8": 'Genga AND ("transcription factor activity" OR "TF activity") AND (perturbation OR CRISPRi)',
 "E9": '("TF expression" OR "expression of the perturbed TF" OR "own expression") AND baseline AND ("TF activity" OR "transcription factor activity") AND (Perturb-seq OR knockdown OR knockout)',
 "E11": 'TITLE:("transcription factor activity" OR "transcription factor activities" OR "TF activity" OR "TF activities" OR "regulon activity" OR "regulator activity") AND (TITLE:(benchmark OR benchmarking OR evaluation OR evaluating OR comparison OR comparative OR accurate OR inference OR infer OR estimating OR estimation))',
 "E10": '("regulon activity" OR "TF activity" OR "transcription factor activity") AND ("unseen" OR "held-out") AND (perturbation) AND (AUPR OR AUROC OR AUPRC)',
}
for qid, q in EPMC.items():
    fn = f"{OUT}/epmc_{qid}.jsonl"
    if os.path.exists(fn): continue
    with open(fn + ".part", "w") as f:
            cursor, n = "*", 0
            while True:
                url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
                    {"query": q, "format": "json", "resultType": "core", "pageSize": 200, "cursorMark": cursor}))
                d = get(url)
                res = d.get("resultList", {}).get("result", [])
                for r in res:
                    f.write(json.dumps({"qid": qid, "query": q, "hitCount": d.get("hitCount"),
                        "doi": r.get("doi"), "pmid": r.get("pmid"), "pmcid": r.get("pmcid"), "title": r.get("title"),
                        "year": r.get("pubYear"), "journal": (r.get("journalInfo") or {}).get("journal", {}).get("title") or r.get("bookOrReportDetails", {}).get("publisher"),
                        "src": r.get("source"), "authors": r.get("authorString"), "abstract": r.get("abstractText", "")}) + "\n")
                n += len(res)
                nc = d.get("nextCursorMark")
                if not res or not nc or nc == cursor or n >= 3000: break
                cursor = nc
            print(qid, d.get("hitCount"), n, flush=True)
    os.rename(fn + ".part", fn)
if os.environ.get("SKIP_OA"): sys.exit(0)
SEEDS = {"P01": "10.1093/bib/bbag513", "P02": "10.1093/nar/gkad841", "P03": "10.1186/s13059-020-1949-z",
 "P04": "10.1002/advs.202410745", "P05": "10.1093/nar/gkag897", "P06": "10.1093/nar/gkz446",
 "P07": "10.1101/gr.240663.118", "P08": "10.1093/bioadv/vbac016", "VIPER": "10.1038/ng.3593",
 "Priori": "10.1016/j.isci.2024.109124", "Trescher": "10.1038/s41598-019-46053-7",
 "NNet": "10.1101/gr.281171.125", "Holland_BBA": "10.1016/j.bbagrm.2019.194431"}
def inv(ix):
    if not ix: return ""
    pos = sorted((p, w) for w, ps in ix.items() for p in ps)
    return " ".join(w for _, w in pos)
with open(f"{OUT}/openalex_citedby.jsonl", "w") as f, open(f"{OUT}/openalex_refs.jsonl", "w") as g:
    for sid, doi in SEEDS.items():
        w = get(f"https://api.openalex.org/works/doi:{doi}")
        wid = w["id"].rsplit("/", 1)[1]
        # backward refs
        g.write(json.dumps({"seed": sid, "doi": doi, "wid": wid, "referenced_works": w.get("referenced_works", [])}) + "\n")
        cursor, n = "*", 0
        while cursor:
            url = ("https://api.openalex.org/works?" + urllib.parse.urlencode({"filter": f"cites:{wid}", "per-page": 200,
                   "cursor": cursor, "select": "id,doi,display_name,publication_year,type,primary_location,abstract_inverted_index"}))
            d = get(url)
            for r in d["results"]:
                f.write(json.dumps({"seed": sid, "seed_doi": doi, "id": r["id"], "doi": (r.get("doi") or "").replace("https://doi.org/", ""),
                    "title": r.get("display_name"), "year": r.get("publication_year"), "type": r.get("type"),
                    "venue": ((r.get("primary_location") or {}).get("source") or {}).get("display_name"),
                    "abstract": inv(r.get("abstract_inverted_index"))}) + "\n")
            n += len(d["results"])
            cursor = d["meta"].get("next_cursor")
            if not d["results"]: break
        print(sid, wid, w.get("cited_by_count"), n, flush=True)
