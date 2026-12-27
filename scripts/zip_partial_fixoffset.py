"""Fetch selected members of a remote zip whose central-directory offsets are corrupted beyond 4 GiB
(observed for Zenodo 2646279 data.zip: recorded header_offset exceeds file size). For each member, candidate local-header
offsets o - k*2^32 (k=0..3) are tried; accepted only if the local header signature AND file name match.
Data are inflated with zlib (raw deflate) or copied (stored); size is checked against the central directory.
Usage: python zip_partial_fixoffset.py URL OUTDIR REGEX [REGEX...]"""
import sys, re, os, struct, zlib, requests, time
from remotezip import RemoteZip
url, out, pats = sys.argv[1], sys.argv[2], [re.compile(p) for p in sys.argv[3:]]
import threading
_tl = threading.local()
def sess():
    if not hasattr(_tl, 's'): _tl.s = requests.Session()
    return _tl.s
S = requests.Session()
total = int(S.head(url, allow_redirects=True).headers["Content-Length"])
def rng(a, b):
    for t in range(12):
        try:
            r = sess().get(url, headers={"Range": f"bytes={a}-{b}"}, timeout=120)
            if r.status_code == 206: return r.content
        except Exception: pass
        time.sleep(min(120, 10 * (t + 1)))
    raise IOError(f"range {a}-{b} failed")
with RemoteZip(url) as z:
    sel = [i for i in z.infolist() if not i.filename.startswith("__MACOSX") and not i.is_dir() and any(p.search(i.filename) for p in pats)]
print(len(sel), "members", round(sum(i.file_size for i in sel) / 1e6, 1), "MB", flush=True)
def one(i):
    dst = os.path.join(out, i.filename)
    if os.path.exists(dst) and os.path.getsize(dst) == i.file_size: return "ok"
    found = None
    for k in range(4):
        o = i.header_offset - k * 2**32
        if o < 0 or o + 30 > total: continue
        h = rng(o, o + 29 + len(i.filename.encode()))
        if h[:4] != b"PK\x03\x04": continue
        n, m = struct.unpack("<HH", h[26:30])
        if h[30:30 + n].decode(errors="replace") == i.filename:
            found = (o, n, m); break
    if not found:
        print("NOTFOUND", i.filename, flush=True); return "bad"
    o, n, m = found; start = o + 30 + n + m
    data = rng(start, start + i.compress_size - 1) if i.compress_size else b""
    raw = zlib.decompress(data, -15) if i.compress_type == 8 else data
    if len(raw) != i.file_size or (zlib.crc32(raw) & 0xffffffff) != i.CRC:
        print("CRCFAIL", i.filename, flush=True); return "bad"
    os.makedirs(os.path.dirname(dst), exist_ok=True); open(dst, "wb").write(raw); return "ok"
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
with ThreadPoolExecutor(3) as ex: c = Counter(ex.map(one, sel))
print("done", dict(c), flush=True)
