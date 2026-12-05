"""CADD v1.6 GRCh37 PHRED scores for the v2 credible-set variants.

Same single-variant strategy as precompute_cadd.py (the batch endpoint 405s),
reading credsets_v2 and writing `cadd/batch_v2_*.tsv` so the original cache
files stay intact.
"""
import glob
import html
import os
import re
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

BASE = os.environ.get("RC_ROOT", ".") + "/results/finemap"
CACHE = os.path.join(BASE, "cadd")
os.makedirs(CACHE, exist_ok=True)
URL = "https://cadd.bihealth.org/snv"
VERSION = "GRCh37-v1.6"


def query(chrom, pos, ref, alt, retries=3):
    data = urllib.parse.urlencode({"chr": str(chrom), "pos": str(pos),
                                   "ref": ref, "alt": alt,
                                   "version": VERSION}).encode()
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(URL, data=data, headers={
                "User-Agent": "Mozilla/5.0 (FLAMES re-annotation)",
                "Content-Type": "application/x-www-form-urlencoded"})
            with urllib.request.urlopen(req, timeout=120) as fh:
                page = fh.read().decode("utf8", "ignore")
            i = page.find('id="snv-data"')
            if i < 0:
                last = "no table"
            else:
                cells = {}
                for row in re.findall(r"<tr[^>]*>(.*?)</tr>", page[i:i + 12000],
                                      flags=re.S | re.I):
                    kv = re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", row, flags=re.S | re.I)
                    if len(kv) >= 2:
                        k = html.unescape(re.sub(r"<[^>]+>", "", kv[0])).strip()
                        v = html.unescape(re.sub(r"<[^>]+>", "", kv[1])).strip()
                        cells[k] = v
                if "PHRED" in cells:
                    return cells
                last = "no PHRED"
        except Exception as exc:                        # noqa: BLE001
            last = repr(exc)[:80]
        time.sleep(1 + attempt)
    raise RuntimeError(last)


def score(v):
    chrom, pos, a1, a2 = v
    first = query(chrom, pos, a2, a1)
    ref = first.get("Ref", "")
    if ref == a2:
        return v, ref, a1, first["PHRED"]
    if ref == a1:
        second = query(chrom, pos, a1, a2)
        return v, ref, a2, second["PHRED"]
    return v, ref, "", ""


variants = []
for f in sorted(glob.glob(os.path.join(BASE, "credsets_v2", "locus_*.cred1"))):
    for line in open(f):
        if line.startswith("#") or line.startswith("index") or not line.strip():
            continue
        p = line.rstrip("\n").split("\t")
        chrom, pos, alleles = p[1].split(":")
        a1, a2 = alleles.split("_")
        variants.append((chrom, pos, a1, a2))
variants = list(dict.fromkeys(variants))
print("variants in credsets_v2:", len(variants), flush=True)

done = set()
for f in glob.glob(os.path.join(CACHE, "batch_*.tsv")):
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 4:
            done.add((p[0], p[1], p[2], p[3]))
print("already cached (old + v2):", len(done), flush=True)
todo = [v for v in variants if v not in done]
print("to fetch:", len(todo), flush=True)

BATCH = 200
for start in range(0, len(todo), BATCH):
    chunk = todo[start:start + BATCH]
    rows = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        for n, (v, ref, alt, phred) in enumerate(ex.map(score, chunk), 1):
            rows.append((v[0], v[1], v[2], v[3], ref, alt, phred))
            if n % 25 == 0:
                print(f"  {start + n}/{len(todo)}", flush=True)
    path = os.path.join(CACHE, f"batch_v2_{start:05d}.tsv")
    with open(path, "w") as fh:
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"batch {start} wrote {len(rows)}", flush=True)
print("DONE")
