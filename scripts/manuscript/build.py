"""Build the English and Japanese manuscripts (DOCX and PDF) in the format of the first RBA manuscript (Genome Biology).

    /data/conda/envs/rba2-doc/bin/python scripts/manuscript/build.py

Sources (single master copies; DOCX and PDF are generated, never edited by hand):
  manuscript/src/RBA2_{EN,JA}.md            body; numbers are {{key}} placeholders
  manuscript/src/figure_legends_{en,ja}.md  one caption per figure ("## Figure N")
  manuscript/src/references.bib             bibliography, cited as [@key]
  manuscript/csl/springer-vancouver-brackets.csl
  manuscript/build/numbers.json             written by scripts/manuscript/ms_values.py
  manuscript/build/figures/{en,ja}/figN.png written by scripts/manuscript/figures.py
Outputs: manuscript/review/RBA2_{EN,JA}.{docx,pdf}; manuscript/build/consistency_report.txt
The build stops if any consistency or style check fails.
"""
import json, re, subprocess, sys, pathlib, collections
ROOT = pathlib.Path(__file__).resolve().parents[2]; MS = ROOT / "manuscript"; SRC = MS / "src"; B = MS / "build"; OUT = MS / "review"
DOC = "/data/conda/envs/rba2-doc/bin"; FONT_DIR = "/data/rba/fonts"
NUM = json.loads((B / "numbers.json").read_text())
NFIG = 5
errors = []

def sub(text, where):
    def f(m):
        k = m.group(1)
        if k not in NUM: errors.append(f"{where}: unknown key {{{{{k}}}}}"); return m.group(0)
        return NUM[k]
    return re.sub(r"\{\{(\w+)\}\}", f, text)

def legends(lang):
    t = (SRC / f"figure_legends_{lang}.md").read_text(); caps = {}
    for block in t.split("## Figure ")[1:]:
        n = block.split("\n", 1)[0].strip(); body = block.split("\n", 1)[1].strip().split("\n---")[0].strip()
        caps[n] = body
    return caps

def plain_caption(body, n):
    body = re.sub(r"\s+", " ", body.replace("**", "").replace("*", ""))
    return re.sub(rf"^(Figure|図)\s*{n}\s*[|｜]\s*", "", body)

def prepare(lang):
    L = lang.upper(); text = (SRC / f"RBA2_{L}.md").read_text(); caps = legends(lang.lower())
    raw = text + "\n" + "\n".join(caps.values())
    for n in range(1, NFIG + 1):
        n = str(n); png = B / "figures" / lang.lower() / f"fig{n}.png"; marker = f"<!-- FIGURE {n} -->"
        if not png.exists(): errors.append(f"{L}: missing {png}")
        if text.count(marker) != 1: errors.append(f"{L}: {marker} appears {text.count(marker)} times")
        if n not in caps: errors.append(f"{L}: no caption for figure {n}"); continue
        cap = sub(plain_caption(caps[n], n), f"{L} legend {n}")
        text = text.replace(marker, f"\n![{cap}]({png.relative_to(MS)}){{width=100%}}\n")
    text = sub(text, L)
    refs_h = "References" if lang == "EN" else "参考文献"
    out = "\n".join([text.rstrip(), "", f"## {refs_h}", "", "::: {#refs}", ":::", ""])
    (B / f"RBA2_{L}_built.md").write_text(out)
    return raw, out

raw = {}; built = {}
for L in ["EN", "JA"]:
    raw[L], built[L] = prepare(L)

# ---------------- consistency checks between EN and JA ----------------
rep = []
ph = {L: collections.Counter(re.findall(r"\{\{(\w+)\}\}", raw[L])) for L in raw}
if set(ph["EN"]) != set(ph["JA"]):
    errors.append(f"placeholder sets differ: EN-only {sorted(set(ph['EN']) - set(ph['JA']))}, JA-only {sorted(set(ph['JA']) - set(ph['EN']))}")
rep.append(f"placeholders: {len(set(ph['EN']))} distinct keys, identical sets in EN and JA: {set(ph['EN']) == set(ph['JA'])}")

def body_only(t):  # drop image file paths, URLs and code spans
    t = re.sub(r"\]\([^)]*\.png\)\{width=100%\}", "]", t)
    return re.sub(r"https?://\S+|`[^`]*`", "", t)
dec = {L: collections.Counter(re.findall(r"(?<![\w.])[−-]?\d+\.\d+", body_only(built[L]))) for L in built}
if dec["EN"] != dec["JA"]:
    errors.append(f"decimal numbers differ: EN-only {dict(dec['EN'] - dec['JA'])}, JA-only {dict(dec['JA'] - dec['EN'])}")
rep.append(f"decimal numbers in body, captions and tables: {sum(dec['EN'].values())} in EN, identical multiset in JA: {dec['EN'] == dec['JA']}")

def firsts(seq):
    seen = []
    for s in seq:
        if s not in seen: seen.append(s)
    return seen
figref = {"EN": r"Figs?\.\s*(\d)", "JA": r"図\s*(\d)"}; tabref = {"EN": r"Table\s*(\d)", "JA": r"表\s*(\d)"}
for name, pat in [("figure", figref), ("table", tabref)]:
    o = {L: firsts(re.findall(pat[L], (SRC / f"RBA2_{L}.md").read_text())) for L in built}
    if o["EN"] != o["JA"]: errors.append(f"{name} first-mention order differs: EN {o['EN']} JA {o['JA']}")
    if o["EN"] != sorted(o["EN"], key=int): errors.append(f"{name}s are not first cited in numerical order: {o['EN']}")
    rep.append(f"{name}s first cited in order {o['EN']} (EN) and {o['JA']} (JA)")
for L in built:  # each figure is placed after its first mention
    src = (SRC / f"RBA2_{L}.md").read_text()
    for n in range(1, NFIG + 1):
        m = re.search(figref[L].replace(r"(\d)", str(n)), src); k = src.find(f"<!-- FIGURE {n} -->")
        if not m or m.start() > k: errors.append(f"{L}: figure {n} is placed before its first mention")
sup = {L: firsts(re.findall(r"(?:Supplementary Table|補足表)\s*(S\d)", (SRC / f"RBA2_{L}.md").read_text().split("## Supplementary information")[0].split("## 補足資料")[0])) for L in built}
if sup["EN"] != sup["JA"] or sup["EN"] != [f"S{i}" for i in range(1, len(sup["EN"]) + 1)]:
    errors.append(f"supplementary tables not cited in order or differ: EN {sup['EN']} JA {sup['JA']}")
rep.append(f"supplementary tables first cited in order {sup['EN']} (EN and JA)")

cit = {L: collections.Counter(re.findall(r"\[@|;\s*@|(?<=@)([A-Za-z]\w+)", "")) for L in raw}
cit = {L: collections.Counter(re.findall(r"(?<![\w.])@([A-Za-z]\w+)", re.sub(r"\S+@\S+\.\w+", "", raw[L]))) for L in raw}
bib = set(re.findall(r"^@\w+\{([^,]+),", (SRC / "references.bib").read_text(), re.M))
if cit["EN"] != cit["JA"]: errors.append(f"citations differ: EN-only {dict(cit['EN'] - cit['JA'])}, JA-only {dict(cit['JA'] - cit['EN'])}")
if set(cit["EN"]) - bib: errors.append(f"cited but not in references.bib: {sorted(set(cit['EN']) - bib)}")
if bib - set(cit["EN"]): errors.append(f"in references.bib but never cited: {sorted(bib - set(cit['EN']))}")
rep.append(f"citations: {sum(cit['EN'].values())} citations of {len(set(cit['EN']))} works, identical in EN and JA; all {len(bib)} bibliography entries cited")

# ---------------- style checks ----------------
ab = built["EN"].split("## Abstract")[1].split("## Keywords")[0]
ab = re.sub(r"\*\*(Background|Results|Conclusions)\.\*\*", "", ab)
nw = len(re.findall(r"\S+", ab))
if nw > 250: errors.append(f"abstract has {nw} words (limit 250)")
rep.append(f"abstract: {nw} words (limit 250), headed Background / Results / Conclusions")
lint = [(r"\b[Ss]tudy 0\d\b|研究0\d|研究 0\d", "internal study code"), (r"\b[Rr]oute [ABC]\b|経路 ?[ABC]\b", "route letter code"),
        (r"\bH[1-4]\b", "hypothesis code"), (r"\w+\.(tsv|py|ipynb|json)\b", "file name"), (r"\{\{|\}\}", "unfilled placeholder"),
        (r"\bp0\d_\w+|\brun_type\b|reaggregated_author_output", "internal identifier")]
for L in built:
    txt = built[L].split("**Availability of data and materials.**")[0].split("**データと資料の入手方法。**")[0]
    txt = re.sub(r"\]\([^)]*\.png\)\{width=100%\}", "]", txt)
    for pat, what in lint:
        for m in re.finditer(pat, txt): errors.append(f"{L}: {what}: '{txt[max(0, m.start() - 30):m.end() + 30]}'")
rep.append("style: no internal study codes, route letters, hypothesis codes, file names or identifiers in the text (checked)")

(B / "consistency_report.txt").write_text("\n".join(rep + ([""] + ["ERRORS:"] + errors if errors else ["", "OK"])) + "\n")
print("\n".join(rep))
if errors:
    print("\nERRORS:\n" + "\n".join(errors)); sys.exit(1)

# ---------------- render ----------------
PRE_EN = """// Figures and tables may split across a page boundary instead of being overprinted.
#show figure: set block(breakable: true)
#show figure.where(kind: table): set block(breakable: false)
#set table(inset: 4pt)
#show table: set par(justify: false)
#show table: set text(size: 0.8em)
#show figure.caption: set text(size: 0.9em)
#show figure.caption: set par(justify: true, leading: 0.55em)
#show figure.caption: set align(left)
#set par(justify: true)
"""
PRE_JA = """#set text(font: ("Noto Sans JP", "DejaVu Sans"), lang: "ja")
#show strong: set text(stroke: 0.022em)
#show heading: set text(stroke: 0.03em)
""" + PRE_EN
(B / "preamble_en.typ").write_text(PRE_EN); (B / "preamble_ja.typ").write_text(PRE_JA)
COMMON = ["--from=markdown+tex_math_dollars+pipe_tables", "--citeproc", f"--bibliography={SRC / 'references.bib'}",
          f"--csl={MS / 'csl/springer-vancouver-brackets.csl'}", "--metadata=link-citations:true", f"--resource-path={MS}"]
env = {"PATH": f"{DOC}:/usr/bin:/bin"}
OUT.mkdir(exist_ok=True)
for L in ["EN", "JA"]:
    src = str(B / f"RBA2_{L}_built.md"); lang = ["--metadata=lang:" + ("en" if L == "EN" else "ja")]
    subprocess.run([f"{DOC}/pandoc", *COMMON, *lang, "--toc", "--toc-depth=2", "-o", str(OUT / f"RBA2_{L}.docx"), src], check=True, env=env, cwd=MS)
    # PDF only: keep each table caption on the same page as its table (typst sticky block)
    pdfsrc = B / f"RBA2_{L}_pdf.md"
    pdfsrc.write_text(re.sub(r"^\*\*((?:Table|表) \d+ \| [^*\n]+)\*\*$", lambda m: "```{=typst}\n#block(sticky: true)[*" + m.group(1) + "*]\n```",
                             (B / f"RBA2_{L}_built.md").read_text(), flags=re.M))
    src = str(pdfsrc)
    subprocess.run([f"{DOC}/pandoc", *COMMON, *lang, "--pdf-engine=typst", f"--pdf-engine-opt=--font-path={FONT_DIR}",
                    f"--include-in-header={B / ('preamble_' + L.lower() + '.typ')}", "-V", "margin.x=22mm", "-V", "margin.y=22mm",
                    "-V", "fontsize=10pt", "-V", "papersize=a4", "-V", "mainfont=" + ("Libertinus Serif" if L == "EN" else "Noto Sans JP"), "--wrap=none", "-o", str(OUT / f"RBA2_{L}.pdf"), src], check=True, env=env, cwd=MS)
print("written:", ", ".join(sorted(p.name for p in OUT.glob("RBA2_*.*") if p.suffix in (".docx", ".pdf"))), "(the supplementary workbook is written by supplementary.py)")
