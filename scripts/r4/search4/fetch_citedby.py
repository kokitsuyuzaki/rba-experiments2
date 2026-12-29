"""Cited-by search (search4): Europe PMC CITES:<pmid>_MED restricted by a keyword clause, and OpenAlex cites:<W> with
the same keyword search (title/abstract/fulltext) to reduce calls. Raw JSONL to OUT. No scoring."""
import json, os, sys, time, urllib.parse, urllib.request
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
UA = {"User-Agent": "rba2-literature-audit/0.1"}
def get(url, tries=5):
    err = None
    for k in range(tries):
        time.sleep(1.5)
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90) as r:
                return json.load(r)
        except Exception as e:
            err = e; print("retry", k, repr(e)[:120], flush=True); time.sleep(20 * (k + 1))
    raise err
SEEDS = {"P01": "10.1093/bib/bbag513", "P02": "10.1093/nar/gkad841", "P03": "10.1186/s13059-020-1949-z",
 "P04": "10.1002/advs.202410745", "P05": "10.1093/nar/gkag897", "P06": "10.1093/nar/gkz446",
 "P07": "10.1101/gr.240663.118", "P08": "10.1093/bioadv/vbac016", "VIPER": "10.1038/ng.3593",
 "Priori": "10.1016/j.isci.2024.109124", "Trescher": "10.1038/s41598-019-46053-7",
 "NNet": "10.1101/gr.281171.125", "Holland_BBA": "10.1016/j.bbagrm.2019.194431",
 "KnockTF2": "10.1093/nar/gkad1016", "Replogle2022": "10.1016/j.cell.2022.05.013"}
KW = '(knockdown OR knockout OR CRISPRi OR "Perturb-seq" OR silencing OR siRNA OR shRNA OR perturbation) AND ("TF activity" OR "transcription factor activity" OR "regulon activity" OR "regulator activity" OR "TF activities") AND (AUROC OR AUC OR rank OR ranking OR benchmark)'
OA_KW = "transcription factor activity perturbation"
done = set()
fn_e = f"{OUT}/epmc_citedby.jsonl"; fn_o = f"{OUT}/openalex_citedby_kw.jsonl"
for fn in (fn_e, fn_o):
    if os.path.exists(fn):
        for l in open(fn): done.add((fn, json.loads(l)["seed"]))
fe = open(fn_e, "a"); fo = open(fn_o, "a")
for sid, doi in SEEDS.items():
    m = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": f'DOI:"{doi}"', "format": "json", "resultType": "lite"}))
    res = m["resultList"]["result"]; pmid = next((r.get("pmid") for r in res if r.get("pmid")), None)
    if pmid and (fn_e, sid) not in done:
        q = f"CITES:{pmid}_MED AND {KW}"; cursor, n = "*", 0
        tot = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": f"CITES:{pmid}_MED", "format": "json", "resultType": "idlist", "pageSize": 1}))["hitCount"]
        while True:
            d = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": q, "format": "json", "resultType": "core", "pageSize": 200, "cursorMark": cursor}))
            rs = d["resultList"]["result"]
            for r in rs:
                fe.write(json.dumps({"seed": sid, "seed_doi": doi, "seed_pmid": pmid, "n_citing_total": tot, "query": q, "hitCount": d["hitCount"],
                    "doi": r.get("doi"), "pmid": r.get("pmid"), "title": r.get("title"), "year": r.get("pubYear"),
                    "journal": (r.get("journalInfo") or {}).get("journal", {}).get("title") or (r.get("bookOrReportDetails") or {}).get("publisher"),
                    "abstract": r.get("abstractText", "")}) + "\n")
            n += len(rs); nc = d.get("nextCursorMark")
            if not rs or not nc or nc == cursor: break
            cursor = nc
        if n == 0:
            fe.write(json.dumps({"seed": sid, "seed_doi": doi, "seed_pmid": pmid, "n_citing_total": tot, "query": q, "hitCount": 0, "doi": None, "title": None}) + "\n")
        fe.flush(); print("EPMC", sid, pmid, "citing", tot, "kw", n, flush=True)
    if (fn_o, sid) not in done:
        try:
            w = get(f"https://api.openalex.org/works/doi:{doi}?select=id,cited_by_count")
            wid = w["id"].rsplit("/", 1)[1]
            d = get("https://api.openalex.org/works?" + urllib.parse.urlencode({"filter": f"cites:{wid}", "search": OA_KW, "per-page": 200,
                    "select": "id,doi,display_name,publication_year,type"}))
            for r in d["results"]:
                fo.write(json.dumps({"seed": sid, "seed_doi": doi, "wid": wid, "n_citing_total": w.get("cited_by_count"), "search": OA_KW, "count": d["meta"]["count"],
                    "doi": (r.get("doi") or "").replace("https://doi.org/", ""), "title": r.get("display_name"), "year": r.get("publication_year"), "type": r.get("type")}) + "\n")
            if not d["results"]:
                fo.write(json.dumps({"seed": sid, "seed_doi": doi, "wid": wid, "n_citing_total": w.get("cited_by_count"), "search": OA_KW, "count": 0, "doi": None, "title": None}) + "\n")
            fo.flush(); print("OA", sid, wid, w.get("cited_by_count"), "kw", d["meta"]["count"], "got", len(d["results"]), flush=True)
        except Exception as e:
            print("OA failed", sid, repr(e)[:200], flush=True)
