"""Merge FLAMES per-locus annotation files into 250 kb genomic risk loci.

FLAMES groups by the `filename` column (FLAMES_scoring.add_into_single_df does
pd.factorize on it), so the only way to make several lead windows count as one
locus is to hand FLAMES one file per merged locus.  Files are concatenated
(header written once) and genes duplicated across the member windows are left
in place -- Flames_scoring drops duplicates on (ensg, symbol).

Usage:
    python merge_annots_250kb.py <annots_in> <annots_out> [gap_bp]

Leads are taken from RC_lead_reconcile_2026-12-02/new_leads.tsv, whose row
order is locus 1..127.
"""
import glob
import os
import sys

GAP = 250_000
LEADS = os.environ.get("RC_ROOT", ".") + "/data/leads_127.tsv"

annots_in = sys.argv[1]
annots_out = sys.argv[2]
if len(sys.argv) > 3:
    GAP = int(sys.argv[3])

leads = []
for line in open(LEADS):
    p = line.rstrip("\n").split("\t")
    if len(p) < 3:
        continue
    leads.append((p[0], int(p[1]), int(p[2])))
print("leads:", len(leads), flush=True)

order = sorted(range(len(leads)), key=lambda i: (leads[i][1], leads[i][2]))
group_of = {}
gid = 0
prev_chr, prev_pos = None, None
for i in order:
    _rs, c, pos = leads[i]
    if prev_chr != c or pos - prev_pos >= GAP:
        gid += 1
    group_of[i] = gid
    prev_chr, prev_pos = c, pos

print("merged loci:", gid, "from", len(leads), "leads", flush=True)

os.makedirs(annots_out, exist_ok=True)
groups = {}
for i, g in group_of.items():
    groups.setdefault(g, []).append(i + 1)  # 1-based locus index

written, missing = 0, []
for g in sorted(groups):
    members = sorted(groups[g])
    parts, header = [], None
    for m in members:
        f = os.path.join(annots_in, f"annotated_locus_{m}.txt")
        if not os.path.exists(f):
            missing.append(m)
            continue
        with open(f) as fh:
            h = fh.readline()
            if header is None:
                header = h
            elif h != header:
                raise SystemExit(f"header mismatch in {f}")
            parts.append(fh.read())
    if not parts:
        continue
    out = os.path.join(annots_out, f"annotated_locus_{g:03d}.txt")
    with open(out, "w") as fh:
        fh.write(header)
        for p in parts:
            fh.write(p)
    written += 1

with open(os.path.join(annots_out, "_locus_map.tsv"), "w") as fh:
    fh.write("merged_locus\tlead_index\trsid\tchr\tpos\n")
    for g in sorted(groups):
        for m in sorted(groups[g]):
            rs, c, pos = leads[m - 1]
            fh.write(f"{g}\t{m}\t{rs}\t{c}\t{pos}\n")

print("files written:", written, "missing annots:", missing, flush=True)
print("merged loci with >1 lead:", sum(1 for g in groups if len(groups[g]) > 1), flush=True)
