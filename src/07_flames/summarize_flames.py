"""Summarise a FLAMES run: credible-set size, loci, nominations, MAGMA/PoPS ranks.

Usage:
    python summarize_flames_v2.py <FLAMES_scores.pred> <annots_dir> [out_prefix]

`annots_dir` must be the directory the run was scored on (the merged one), so
that per-locus MAGMA_Z / PoPS_Score ranks can be recomputed from scratch
instead of being carried over from an older table.
"""
import glob
import os
import sys

import pandas as pd

pred_path = sys.argv[1]
annots_dir = sys.argv[2]
prefix = sys.argv[3] if len(sys.argv) > 3 else os.path.splitext(pred_path)[0]

pred = pd.read_csv(pred_path, sep="\t")

frames = []
for f in sorted(glob.glob(os.path.join(annots_dir, "annotated_*.txt"))):
    d = pd.read_csv(f, sep="\t")
    d["filename"] = os.path.basename(f)
    frames.append(d)
genes = pd.concat(frames, ignore_index=True)
genes["filekey"] = genes["filename"]

pred["filekey"] = pred["filename"].apply(lambda p: os.path.basename(str(p).replace("\\", "/")))

# per-locus ranks
genes["MAGMA_rank"] = genes.groupby("filekey")["MAGMA_Z"].rank(ascending=False, method="min")
genes["PoPS_rank"] = genes.groupby("filekey")["PoPS_Score"].rank(ascending=False, method="min")
key = genes[["filekey", "symbol", "MAGMA_Z", "PoPS_Score", "MAGMA_rank", "PoPS_rank"]].drop_duplicates(
    subset=["filekey", "symbol"])

m = pred.merge(key, on=["filekey", "symbol"], how="left")

n_loci = m["filekey"].nunique()
n_nom = len(m)
n_gene = m["symbol"].nunique()
magma1 = int((m["MAGMA_rank"] == 1).sum())
magma3 = int((m["MAGMA_rank"] <= 3).sum())
pops1 = int((m["PoPS_rank"] == 1).sum())
med_prec = m.groupby("filekey")["estimated_cumulative_precision"].max().median()

lines = []
lines.append(f"annotated loci (merged): {n_loci}")
lines.append(f"loci with >=1 nomination: {n_loci}")
lines.append(f"nominations (rows): {n_nom}")
lines.append(f"unique genes: {n_gene}")
lines.append(f"nominee rank 1 by MAGMA within locus: {magma1}/{n_nom} ({magma1/n_nom:.1%})")
lines.append(f"nominee in MAGMA top 3 within locus:  {magma3}/{n_nom} ({magma3/n_nom:.1%})")
lines.append(f"nominee rank 1 by PoPS within locus:  {pops1}/{n_nom} ({pops1/n_nom:.1%})")
lines.append(f"median cumulative precision: {med_prec:.3f}")
lines.append("")
lines.append("top 20 by FLAMES_scaled:")
top = m.sort_values("FLAMES_scaled", ascending=False).head(20)
for _, r in top.iterrows():
    lines.append("  %-10s %-8s FLAMES %.3f  MAGMA_Z %6.3f (#%s)  PoPS %.3f (#%s)"
                 % (r["symbol"], "", r["FLAMES_scaled"], r["MAGMA_Z"], int(r["MAGMA_rank"]),
                    r["PoPS_Score"], int(r["PoPS_rank"])))

txt = "\n".join(lines)
print(txt)
with open(prefix + "_summary.txt", "w") as fh:
    fh.write(txt + "\n")
m.to_csv(prefix + "_nominations.tsv", sep="\t", index=False)
print("\nwrote", prefix + "_summary.txt and " + prefix + "_nominations.tsv")
