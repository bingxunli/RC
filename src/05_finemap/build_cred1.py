"""Build FLAMES cred1 files from the full 127-lead SuSiE rerun (loci_v2, PIP >= 0.99)."""
import glob
import os

import pandas as pd

BASE = os.environ.get("RC_ROOT", ".") + "/results/finemap"
SRC = os.path.join(BASE, "loci_v2")
OUT = os.path.join(BASE, "credsets_v2")
ANN = os.path.join(BASE, "annots_v2")
os.makedirs(OUT, exist_ok=True)

files = sorted(glob.glob(os.path.join(SRC, "locus_*.csv")))
print("locus files:", len(files))

rows = []
total = 0
for f in files:
    idx = int(os.path.basename(f).split("_")[1].split(".")[0])
    d = pd.read_csv(f)
    lead = str(d["lead"].iloc[0]) if "lead" in d.columns and len(d) else "NA"
    hi = d[d.pip >= 0.99].sort_values("pip", ascending=False)
    if hi.empty:
        print(f"  locus {idx}: no variant with PIP >= 0.99")
        continue
    lines = [f"# locus {idx} lead {lead}",
             "# SuSiE-RSS PIP >= 0.99 high-confidence variants",
             "index\tcred1\tprob1"]
    for n, r in enumerate(hi.itertuples(), 1):
        lines.append(f"{n}\t{int(r.chr)}:{int(r.pos)}:{r.a1}_{r.a2}\t{r.pip:.6g}")
    with open(os.path.join(OUT, f"locus_{idx:03d}.cred1"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    total += len(hi)
    rows.append((idx, lead, len(hi)))

rows.sort()
with open(os.path.join(BASE, "indexfile_v2.txt"), "w") as fh:
    fh.write("Filename\tGenomicLocus\tAnnotfiles\n")
    for idx, lead, n in rows:
        fh.write(f"{OUT}/locus_{idx:03d}.cred1\t{idx}\t{ANN}/annotated_locus_{idx}.txt\n")

print("loci written:", len(rows), "variants:", total)
print("variants per locus: min %d median %d max %d" % (
    min(r[2] for r in rows), sorted(r[2] for r in rows)[len(rows) // 2], max(r[2] for r in rows)))
