"""Merge search hits, dedupe by DOI/title, flag already-registered DOIs, apply a title/abstract keyword prefilter.
Output: TSV for manual title/abstract screening. No own-mRNA results are read here."""
import glob, json, re, sys, os, pandas as pd
RUN, REPO, OUT = sys.argv[1:4]
rows = []
for fn in glob.glob(f"{RUN}/epmc_E*.jsonl"):
    for l in open(fn):
        r = json.loads(l); rows.append(dict(source="EuropePMC", qid=r["qid"], doi=(r.get("doi") or "").lower(),
            title=r.get("title") or "", year=r.get("year"), venue=r.get("journal"), abstract=r.get("abstract") or "", pmid=r.get("pmid")))
fn = f"{RUN}/epmc_citedby.jsonl"
if os.path.exists(fn):
    for l in open(fn):
        r = json.loads(l)
        if not r.get("title"): continue
        rows.append(dict(source="EuropePMC_citedby", qid="CBE_" + r["seed"], doi=(r.get("doi") or "").lower(),
            title=r.get("title") or "", year=r.get("year"), venue=r.get("journal"), abstract=r.get("abstract") or "", pmid=r.get("pmid")))
fn = f"{RUN}/openalex_citedby_kw.jsonl"
if os.path.exists(fn):
    for l in open(fn):
        r = json.loads(l)
        if not r.get("title"): continue
        rows.append(dict(source="OpenAlex_citedby", qid="CBO_" + r["seed"], doi=(r.get("doi") or "").lower(),
            title=r.get("title") or "", year=r.get("year"), venue=r.get("type"), abstract="", pmid=None))
df = pd.DataFrame(rows)
print("raw records", len(df)); print(df.groupby("qid").size().to_string())
known = set()
for f in glob.glob(f"{REPO}/docs/search*.tsv"):
    known |= set(m.lower().rstrip(".,;)") for m in re.findall(r"10\.\d{4,9}/[^\s\t'\"]+", open(f).read()))
df["known"] = df["doi"].isin(known)
act = r"(?:transcription[- ]factor|\btfs?\b|regulon|regulator)\W+(?:\w+\W+){0,3}(?:activit|enrich)"
pert = r"knock[- ]?down|knock[- ]?out|crispr|perturb|silenc|sirna|shrna|overexpress"
evalr = r"benchmark|auroc|auprc|\bauc\b|area under|rank|accura|outperform|gold standard|ground truth|evaluat"
txt = (df["title"] + " " + df["abstract"]).str.lower()
df["f_act"] = txt.str.contains(act, regex=True); df["f_pert"] = txt.str.contains(pert, regex=True); df["f_eval"] = txt.str.contains(evalr, regex=True)
df["prefilter"] = df.f_act | ((df.source == "OpenAlex_citedby") & (df.f_pert | txt.str.contains(r"benchmark|activit", regex=True)))
key = df["doi"].where(df["doi"] != "", df["title"].str.lower().str.replace(r"\W+", "", regex=True))
df["key"] = key
agg = df.groupby("key").agg(doi=("doi", "first"), title=("title", "first"), year=("year", "first"), venue=("venue", "first"),
    abstract=("abstract", "first"), qids=("qid", lambda s: ",".join(sorted(set(s)))), known=("known", "max"), prefilter=("prefilter", "max")).reset_index(drop=True)
print("unique", len(agg), "known", int(agg.known.sum()), "prefilter pass", int(agg.prefilter.sum()), "prefilter&new", int((agg.prefilter & ~agg.known).sum()))
per_q = df.groupby("qid").agg(n=("key", "nunique"), n_pref=("prefilter", "sum"))
per_q.to_csv(f"{OUT}/per_query_counts.tsv", sep="\t")
agg.to_csv(f"{OUT}/merged_all.tsv", sep="\t", index=False)
s = agg[agg.prefilter].copy(); s["abstract"] = s["abstract"].str.slice(0, 1500)
s.sort_values(["known", "year"]).to_csv(f"{OUT}/screen_list.tsv", sep="\t", index=False)
