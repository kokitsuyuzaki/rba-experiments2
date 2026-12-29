"""Convert a Europe PMC JATS fullTextXML to plain text (paragraphs, headings, captions, tables)."""
import sys, re
import xml.etree.ElementTree as ET
src, dst = sys.argv[1], sys.argv[2]
root = ET.parse(src).getroot()
out = []
def text(e):
    return re.sub(r"\s+", " ", "".join(e.itertext())).strip()
for e in root.iter():
    t = e.tag
    if t in ("title",):
        out.append("\n## " + text(e))
    elif t in ("p",):
        out.append(text(e))
    elif t in ("tr",):
        out.append(" | ".join(text(c) for c in e))
open(dst, "w").write("\n".join(out))
