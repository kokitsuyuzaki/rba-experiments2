"""Fetch selected members of a remote (Zenodo) zip via HTTP range requests; records sizes.
Usage: python zip_partial.py URL OUTDIR REGEX [REGEX...]"""
import sys, re, os
from remotezip import RemoteZip
url, out, pats = sys.argv[1], sys.argv[2], [re.compile(p) for p in sys.argv[3:]]
os.makedirs(out, exist_ok=True)
with RemoteZip(url) as z:
    sel = [i for i in z.infolist() if not i.filename.startswith("__MACOSX") and not i.is_dir() and any(p.search(i.filename) for p in pats)]
    print(len(sel), "members", round(sum(i.file_size for i in sel) / 1e6, 1), "MB", flush=True)
    for i in sel:
        dst = os.path.join(out, i.filename)
        if os.path.exists(dst) and os.path.getsize(dst) == i.file_size: continue
        for attempt in range(5):
            try:
                with RemoteZip(url) as z2: z2.extract(i.filename, out)
                if os.path.getsize(dst) == i.file_size: break
            except Exception as e:
                print("retry", attempt, i.filename, type(e).__name__, flush=True)
        else:
            print("FAILED", i.filename, flush=True)
    print("done", flush=True)
