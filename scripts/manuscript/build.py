"""Build the English and Japanese manuscripts from manuscript/src/RBA2_{EN,JA}.md.
Steps: (1) values (ms_values.py) and figures (figures.py) are produced beforehand into manuscript/build/;
(2) {{key}} placeholders are substituted from build/numbers.json, {{TABLE:exposure}} is generated from results/tables/exposure.tsv;
(3) consistency checks between languages (placeholder sets, every decimal number, figure/table references, citations);
(4) pandoc -> DOCX and pandoc+typst -> PDF into manuscript/review/. Usage: python scripts/manuscript/build.py"""
import re, json, sys, subprocess, pathlib, collections, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]; MS = ROOT / "manuscript"; B = MS / "build"; RV = MS / "review"; RV.mkdir(exist_ok=True)
BIN = pathlib.Path("/data/conda/envs/rba2-doc/bin"); FONTS = "/data/rba/fonts"
V = json.load(open(B / "numbers.json"))
M = "−"
def fx(x, d=2): return f"{x:.{d}f}".replace("-", M)
def exposure_table(lang):
    E = pd.read_csv(ROOT / "results/tables/exposure.tsv", sep="\t", dtype={"paper_id": str})
    E = E[~((E.structural_zero == E.N) & (E.route.isin(["A", "B"])) & (E.paper_id == "01"))]  # 01 de novo A/B structural zeros summarised in text
    hd = {"en": ["Study", "Method / resource", "Route", "Unit", "N", "c", "u", "Refuted", "Struct. zero", "[c/N, (c+u)/N]", "(N−u)/N"],
          "ja": ["研究", "手法・資源", "経路", "単位", "N", "確証 c", "不明 u", "否定", "構造的ゼロ", "[c/N, (c+u)/N]", "(N−u)/N"]}[lang]
    unit = {"en": {}, "ja": {"perturbation": "摂動", "experiment": "実験", "dataset": "データセット", "query": "クエリ", "sample_set": "試料集合"}}[lang]
    w = [2, 8, 2, 4, 2, 2, 2, 2, 2, 4, 3]
    rows = ["| " + " | ".join(hd) + " |", "|" + "|".join("-" * (3 * x) for x in w) + "|"]
    key = ["paper_id", "route", "unit", "N", "confirmed", "unknown", "refuted", "structural_zero", "lower", "upper", "tracked"]
    G = E.groupby(key, sort=True).method_or_resource.apply(lambda m: ", ".join(sorted(m))).reset_index().sort_values(["paper_id", "route"])
    for r in G.itertuples():
        rows.append(f"| {r.paper_id} | {r.method_or_resource} | {r.route} | {unit.get(r.unit, r.unit)} | {r.N} | {r.confirmed} | {r.unknown} | {r.refuted} | {r.structural_zero} | "
                    f"[{fx(r.lower)}, {fx(r.upper)}] | {fx(r.tracked)} |")
    return "\n".join(rows)
def render(lang):
    src = (MS / "src" / f"RBA2_{lang.upper()}.md").read_text()
    keys = re.findall(r"\{\{([A-Za-z0-9_:]+)\}\}", src)
    miss = [k for k in keys if not k.startswith("TABLE:") and k not in V]
    if miss: sys.exit(f"[{lang}] missing values: {sorted(set(miss))}")
    out = re.sub(r"\{\{TABLE:exposure\}\}", lambda m: exposure_table(lang), src)
    out = re.sub(r"\{\{([A-Za-z0-9_]+)\}\}", lambda m: V[m.group(1)], out)
    (B / f"RBA2_{lang.upper()}.md").write_text(out)
    return src, out, keys
res = {l: render(l) for l in ["en", "ja"]}
# ---------------- consistency checks ----------------
problems = []
ken, kja = collections.Counter(res["en"][2]), collections.Counter(res["ja"][2])
if set(ken) != set(kja): problems.append(f"placeholder sets differ: EN-only {sorted(set(ken) - set(kja))}, JA-only {sorted(set(kja) - set(ken))}")
def body(t): return t.split("\n# References")[0].split("\n# 参考文献")[0]
num = lambda t: collections.Counter(re.findall(r"[+−-]?\d+\.\d+", body(t).replace("-", M)))
ne, nj = num(res["en"][1]), num(res["ja"][1])
if ne != nj: problems.append(f"decimal numbers differ: EN-only {dict(ne - nj)}, JA-only {dict(nj - ne)}")
fig = lambda t, pat: collections.Counter(re.findall(pat, body(t)))
fe, fj = fig(res["en"][1], r"Fig\. (\d)"), fig(res["ja"][1], r"図(\d)")
if set(fe) != set(fj): problems.append(f"figure references differ: {set(fe)} vs {set(fj)}")
te, tj = fig(res["en"][1], r"Table (\d)"), fig(res["ja"][1], r"表(\d)")
if set(te) != set(tj): problems.append(f"table references differ: {set(te)} vs {set(tj)}")
ce = collections.Counter(re.findall(r"\[([1-9]\d*(?:[,–-]\s?\d+)*)\]", body(res["en"][1]))); cj = collections.Counter(re.findall(r"\[([1-9]\d*(?:[,–-]\s?\d+)*)\]", body(res["ja"][1])))
if set(ce) != set(cj): problems.append(f"citations differ: EN-only {set(ce) - set(cj)}, JA-only {set(cj) - set(ce)}")
refs = lambda t: t.split("\n# References")[-1] if "\n# References" in t else t.split("\n# 参考文献")[-1]
re_en = re.findall(r"^(\d+)\. (.+)$", refs(res["en"][1]), re.M); re_ja = re.findall(r"^(\d+)\. (.+)$", refs(res["ja"][1]), re.M)
if re_en != re_ja: problems.append("reference lists differ between languages")
def expand(c):
    out = []
    for part in re.split(r",\s?", c):
        a = re.split(r"[–-]", part); out += list(range(int(a[0]), int(a[-1]) + 1))
    return out
order = [n for c in re.findall(r"\[([1-9]\d*(?:[,–-]\s?\d+)*)\]", body(res["en"][1])) for n in expand(c)]
first = list(dict.fromkeys(order))
cited = set(order)
if cited - {int(n) for n, _ in re_en}: problems.append(f"cited but not listed: {cited - {int(n) for n, _ in re_en}}")
if {int(n) for n, _ in re_en} - cited: problems.append(f"listed but not cited: {({int(n) for n, _ in re_en}) - cited}")
if first != sorted(first): problems.append(f"references not numbered in order of first citation: {first}")
for l in ["en", "ja"]:
    for p in re.findall(r"!\[[^\]]*\]\(([^)]+)\)", res[l][1]):
        if not (B / p).exists(): problems.append(f"[{l}] missing figure file {p}")
rep = B / "consistency_report.txt"
rep.write_text("\n".join(problems) if problems else f"OK: {len(ken)} placeholders, {sum(ne.values())} decimal numbers, figures {sorted(fe)}, tables {sorted(te)}, {len(re_en)} references identical in EN/JA\n")
print(rep.read_text())
if problems: sys.exit(1)
# ---------------- render ----------------
env = dict(PATH=f"{BIN}:/usr/bin:/bin")
for l in ["en", "ja"]:
    md = f"RBA2_{l.upper()}.md"
    subprocess.run([str(BIN / "pandoc"), md, "-o", str(RV / f"RBA2_{l.upper()}.docx"), "--resource-path=.", "--reference-doc", str(B / f"reference_{l}.docx")], cwd=B, env=env, check=True)
    subprocess.run([str(BIN / "pandoc"), md, "-o", str(RV / f"RBA2_{l.upper()}.pdf"), "--pdf-engine=typst", f"--pdf-engine-opt=--font-path={FONTS}",
                    "--resource-path=.", "--wrap=none", "--template", str(B / "template.typ")], cwd=B, env=env, check=True)
print("written:", *sorted(p.name for p in RV.iterdir()))
