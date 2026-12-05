"""Rebuild Fig. S4 (FLAMES) from the v2 run: corrected MAGMA + new PoPS.

Identical panel layout and styling to make_figS4.py; only the inputs change
(annots_v2_merged / RC_flames_v2_2026-12-04 / my_trait_v2.preds).
"""
import glob
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec

BASE = os.environ.get("RC_ROOT", ".") + "/results/finemap"
RUN = os.environ.get("RC_ROOT", ".") + "/results/flames"
OUT = os.environ.get("FIG_DIR", os.environ.get("RC_ROOT", ".") + "/results/figures")
os.makedirs(OUT, exist_ok=True)

ORANGE, GREY, TEAL, RED = "#D9722F", "#C6CBD1", "#2C9C9C", "#B03A2E"
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
})

raw = pd.read_csv(os.path.join(RUN, "FLAMES_scores.raw"), sep="\t")
raw["idx"] = raw.filename.str.extract(r"locus_(\d+)\.txt").astype(int)

genes = []
for f in glob.glob(os.path.join(BASE, "annots_v2_merged", "annotated_locus_*.txt")):
    idx = int(re.search(r"locus_(\d+)", os.path.basename(f)).group(1))
    d = pd.read_csv(f, sep="\t")
    if "gene_biotype" in d:
        d = d[d.gene_biotype == "protein_coding"]
    d["mrank"] = d.MAGMA_Z.rank(ascending=False, method="min")
    genes.append(d[["ensg", "symbol", "MAGMA_Z", "PoPS_Score", "mrank"]].assign(idx=idx))
genes = pd.concat(genes)
# merged loci concatenate several lead windows, so a gene shared by two of them
# shows up twice in the same merged file
genes = genes.drop_duplicates(subset=["idx", "ensg"])

locus = raw.groupby("idx").agg(max_scaled=("FLAMES_scaled", "max"),
                               max_raw=("FLAMES_raw", "max")).reset_index()
locus["ngenes"] = locus.idx.map(genes.groupby("idx").size())
nominated = set(raw.loc[raw.FLAMES_causal == 1, "idx"])
locus["nominated"] = locus.idx.isin(nominated)

pops = pd.read_csv(os.environ.get("RC_WSL_ROOT", "/home/bingxun_li") + "/pops/results/my_trait_v2.preds", sep="\t")
pops = pops.dropna(subset=["PoPS_Score"]).sort_values("PoPS_Score", ascending=False).reset_index(drop=True)
pops["pops_rank"] = np.arange(1, len(pops) + 1)
pops_rank = dict(zip(pops.ENSGID, pops.pops_rank))

# ---- panel C data: MAGMA rank of the nominated gene
pick = raw[raw.FLAMES_causal == 1][["idx", "ensg", "symbol"]]
pick = pick.merge(genes[["idx", "ensg", "mrank"]], on=["idx", "ensg"], how="left")
ranks = pick.mrank.fillna(0)
cats = [0, 1, 2, 3, 4]
counts = [int((ranks == c).sum()) for c in cats] + [int((ranks >= 5).sum())]
n_rank1, n_top3 = int((ranks == 1).sum()), int((ranks <= 3).sum())
n_pick = len(pick)

# ---- panel E data: genes killed by the scaled gate
gated = raw[(raw.FLAMES_raw > 0.134) & (raw.FLAMES_scaled <= 0.248)].copy()
gated["pops_rank"] = gated.ensg.map(pops_rank)
gated = (gated.dropna(subset=["pops_rank"]).sort_values("pops_rank")
         .drop_duplicates(subset=["symbol"]).head(8))

fig = plt.figure(figsize=(7.0, 7.0))
gs = GridSpec(2, 3, figure=fig, height_ratios=[1.0, 0.85],
              hspace=0.42, wspace=0.42, left=0.085, right=0.975, top=0.94, bottom=0.075)

# ---------------- A ----------------
axA = fig.add_subplot(gs[0, :2])
for flag, color, label, z in [(True, ORANGE, "nominated", 3), (False, GREY, "silent", 2)]:
    d = locus[locus.nominated == flag]
    axA.scatter(d.ngenes, d.max_scaled, s=26, c=color, edgecolor="white",
                linewidth=0.5, zorder=z, label=label)
axA.axhline(0.248, ls=(0, (4, 3)), lw=1.0, color=RED)
axA.set_xlabel("Number of genes annotated in the locus")
axA.set_ylabel(r"max FLAMES$_{scaled}$ in locus")
axA.set_ylim(0, 1.05)
axA.set_title("A   Score versus gene density", loc="left", fontsize=10, pad=6)
axA.legend(frameon=False, loc="upper right", handletextpad=0.3, borderpad=0.2)

labels = {"APOA1": (8, -12, "left", "APOA1/C3/A4/A5"),
          "SUGP1": (0, -14, "center", "SUGP1"),
          "GCKR": (0, -14, "center", "GCKR"),
          "FGF21": (0, -14, "center", "FGF21"),
          "CELSR2": (0, 11, "center", "CELSR2")}
lab = genes[genes.symbol.isin(labels)].merge(locus[["idx", "max_scaled", "ngenes"]], on="idx")
seen = set()
for _, r in lab.iterrows():
    if r.symbol in seen or r.max_scaled > 0.6:
        continue
    seen.add(r.symbol)
    dx, dy, ha, txt = labels[r.symbol]
    axA.annotate(txt, (r.ngenes, r.max_scaled), xytext=(dx, dy),
                 textcoords="offset points", ha=ha, fontsize=7, color="#444444")

# ---------------- B ----------------
axB = fig.add_subplot(gs[0, 2])
for flag, color, z in [(True, ORANGE, 3), (False, GREY, 2)]:
    d = locus[locus.nominated == flag]
    axB.scatter(d.max_raw, d.max_scaled, s=22, c=color, edgecolor="white", linewidth=0.5, zorder=z)
axB.axhline(0.248, ls=(0, (4, 3)), lw=1.0, color=RED)
axB.axvline(0.134, ls=":", lw=1.0, color="black")
axB.set_xlabel(r"max FLAMES$_{raw}$")
axB.set_ylabel(r"max FLAMES$_{scaled}$")
axB.set_title("B   Two sequential gates", loc="left", fontsize=10, pad=6)

# ---------------- C ----------------
axC = fig.add_subplot(gs[1, 0])
colors = [GREY, ORANGE, "#E39C6B", "#EDBB99", "#F5D5C0", "#FAE5D3"]
axC.bar(range(6), counts, color=colors, width=0.72)
axC.set_xticks(range(6))
axC.set_xticklabels(["not in\nwindow", "1", "2", "3", "4", "≥5"], fontsize=8)
axC.set_ylabel("Loci")
axC.set_xlabel("Rank of FLAMES pick\nwithin MAGMA window", fontsize=8.5)
axC.set_title("C   Agreement with MAGMA", loc="left", fontsize=10, pad=6)
for i, c in enumerate(counts):
    if c:
        axC.text(i, c + 0.8, str(c), ha="center", va="bottom", fontsize=7)

# ---------------- D ----------------
axD = fig.add_subplot(gs[1, 1])
nom = raw[raw.FLAMES_causal == 1]
oth = raw[raw.FLAMES_causal == 0]
data = [nom.rel_XGB_score, oth.rel_XGB_score, nom.rel_PoPS_Score, oth.rel_PoPS_Score]
bp = axD.boxplot(data, widths=0.55, patch_artist=True, showfliers=False,
                 medianprops=dict(color="black", lw=1.0),
                 boxprops=dict(lw=0.8), whiskerprops=dict(lw=0.8), capprops=dict(lw=0.8))
for patch, color in zip(bp["boxes"], [ORANGE, GREY, ORANGE, GREY]):
    patch.set_facecolor(color)
    patch.set_edgecolor("black")
axD.set_xticks([1, 2, 3, 4])
axD.set_xticklabels(["relXGB\nnominated", "relXGB\nother", "relPoPS\nnominated", "relPoPS\nother"], fontsize=7)
axD.set_ylabel("Within-locus relative score", fontsize=8.5)
axD.set_ylim(0, 1.05)
axD.set_title("D   Nominated versus other genes", loc="left", fontsize=10, pad=6)

# ---------------- E ----------------
axE = fig.add_subplot(gs[1, 2])
y = np.arange(len(gated))[::-1]
axE.barh(y, np.log10(gated.pops_rank), color=TEAL, height=0.62)
axE.set_yticks(y)
axE.set_yticklabels(gated.symbol, fontsize=8)
axE.set_xlabel(r"log$_{10}$ PoPS rank (lower = better)", fontsize=8.5)
axE.set_title("E   Effect of the scaled gate", loc="left", fontsize=10, pad=6)
for yy, r in zip(y, gated.pops_rank):
    axE.text(np.log10(r) + 0.06, yy, f"#{int(r)}", va="center", fontsize=6.5)
axE.set_xlim(0, max(np.log10(gated.pops_rank)) + 0.75)

fig.savefig(os.path.join(OUT, "FigS4_FLAMES_gene_dense_loci.pdf"))
fig.savefig(os.path.join(OUT, "FigS4_FLAMES_gene_dense_loci.png"), dpi=200)
fig.savefig(os.path.join(OUT, "FigS4_FLAMES_gene_dense_loci.tif"), dpi=400,
            pil_kwargs={"compression": "tiff_lzw"})

print("loci", len(locus), "nominated", len(nominated))
print("panel C counts", dict(zip(["not", "1", "2", "3", "4", ">=5"], counts)))
print(f"rank1 {n_rank1}/{n_pick} ({100*n_rank1/n_pick:.1f}%), top3 {n_top3}/{n_pick} ({100*n_top3/n_pick:.1f}%)")
print("panel E genes", gated.symbol.tolist(), gated.pops_rank.astype(int).tolist())
print("labelled in A", sorted(seen))
