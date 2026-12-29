"""Fetch abstracts for shortlisted DOIs (Europe PMC, fallback OpenAlex). Output JSONL."""
import json, sys, time, urllib.parse, urllib.request
dois, out = sys.argv[1], sys.argv[2]
UA = {"User-Agent": "rba2-literature-audit/0.1"}
def get(u):
    time.sleep(1.2)
    with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=60) as r: return json.load(r)
with open(out, "w") as f:
    for doi in [l.strip() for l in open(dois) if l.strip()]:
        rec = {"doi": doi}
        try:
            d = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": f'DOI:"{doi}"', "format": "json", "resultType": "core"}))
            rs = d["resultList"]["result"]
            if rs:
                r = rs[0]; rec.update(title=r.get("title"), abstract=r.get("abstractText", ""), pmcid=r.get("pmcid"), journal=(r.get("journalInfo") or {}).get("journal", {}).get("title"), year=r.get("pubYear"), authors=r.get("authorString"))
        except Exception as e: rec["epmc_err"] = repr(e)[:100]
        if not rec.get("abstract"):
            try:
                w = get(f"https://api.openalex.org/works/doi:{doi}?select=display_name,abstract_inverted_index,publication_year,primary_location,authorships")
                ix = w.get("abstract_inverted_index") or {}
                rec["abstract"] = " ".join(x for _, x in sorted((p, k) for k, ps in ix.items() for p in ps))
                rec.setdefault("title", w.get("display_name")); rec.setdefault("year", w.get("publication_year"))
                rec["authors"] = rec.get("authors") or ", ".join(a["author"]["display_name"] for a in w.get("authorships", [])[:6])
            except Exception as e: rec["oa_err"] = repr(e)[:100]
        f.write(json.dumps(rec) + "\n"); f.flush()
