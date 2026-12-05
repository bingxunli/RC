"""Batch VEP (GRCh37) for the v2 credible-set variants (SuSiE full rerun).

Same endpoint as precompute_vep.py (Ensembl REST is only reachable over plain
HTTP here).  Reads credsets_v2 instead of credsets_cluster and writes
`vep/batch_v2_*.json` so the original cache files are never touched.
"""
import glob
import json
import os
import time

import requests

BASE = os.environ.get("RC_ROOT", ".") + "/results/finemap"
CACHE = os.path.join(BASE, "vep")
os.makedirs(CACHE, exist_ok=True)
URL = "http://grch37.rest.ensembl.org/vep/human/region"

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
for f in glob.glob(os.path.join(CACHE, "batch_*.json")):
    for k in json.load(open(f)):
        done.add(k)
print("already cached (old + v2):", len(done), flush=True)
todo = [v for v in variants if f"{v[0]}:{v[1]}:{v[2]}:{v[3]}" not in done]
print("to fetch:", len(todo), flush=True)

sess = requests.Session()
BATCH = 200
for i in range(0, len(todo), BATCH):
    chunk = todo[i:i + BATCH]
    body = {"variants": [f"{c} {p} {p} {a1}/{a2}" for c, p, a1, a2 in chunk]}
    res = None
    for attempt in range(4):
        try:
            r = sess.post(URL, json=body, timeout=300,
                          headers={"Content-Type": "application/json",
                                   "Accept": "application/json"})
            if r.status_code == 200:
                res = r.json()
                break
            print("HTTP", r.status_code, r.text[:150], flush=True)
        except Exception as exc:                        # noqa: BLE001
            print("retry", attempt, repr(exc)[:150], flush=True)
        time.sleep(5 * (attempt + 1))
    if res is None:
        print(f"batch {i} FAILED", flush=True)
        continue
    out = {}
    for item in res:
        key = item.get("input", "").split()
        if len(key) < 4:
            continue
        c, p, al = key[0], key[1], key[3]
        a1, a2 = al.split("/")
        out[f"{c}:{p}:{a1}:{a2}"] = item
    path = os.path.join(CACHE, f"batch_v2_{i:05d}.json")
    with open(path, "w") as fh:
        json.dump(out, fh)
    print(f"{i + len(chunk)}/{len(todo)} wrote {len(out)} -> {os.path.basename(path)}", flush=True)
print("DONE")
