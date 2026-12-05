"""Rebuild Fig. S3 (PoPS prioritisation) for the v2 results.

Panel A  top 25 genes of the v2 full-feature PoPS run, coloured by whether the
         gene is also MAGMA-significant and/or FLAMES-nominated.
Panel B  reproducibility: the published run against the re-run of the identical
         pipeline (only the MAGMA gene-level input was corrected).
Panel C  feature-set sensitivity: rank with the full feature set against rank
         with all pathway features removed.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

B = os.environ.get("RC_ROOT", ".")
RES = os.environ.get("RC_WSL_ROOT", "/home/bingxun_li") + "/pops/results/"
OLD = RES + "my_trait.preds"
NEW = RES + "my_trait_v2.preds"
NOPATH = RES + "my_trait_v2_nopathway.preds"
MAGMA = B + "/results/magma/magma.genes.out"
FLAMES = B + "/results/flames/FLAMES_scores.pred"
OUT = os.environ.get("FIG_DIR", B + "/results/figures")
os.makedirs(OUT, exist_ok=True)

N_FEATURES = 57742          # unique features in pops_features.cols.*.txt

PURPLE, TEAL, BLUE = "#8B3A8F", "#1A9E8F", "#2B6CB0"
ORANGE, RED = "#E07B39", "#C0392B"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
})

mag = pd.read_csv(MAGMA, sep=r"\s+", usecols=["GENE", "SYMBOL", "P"])
sym = dict(zip(mag.GENE, mag.SYMBOL))
sig = set(mag.loc[mag.P < 0.05 / len(mag), "GENE"])
flames = set(pd.read_csv(FLAMES, sep="\t").symbol.astype(str))

old = pd.read_csv(OLD, sep="\t")[["ENSGID", "PoPS_Score"]].dropna()
new = pd.read_csv(NEW, sep="\t")[["ENSGID", "PoPS_Score"]].dropna()
# 1,877 genes have no usable feature and score exactly 0.  They carry no rank
# information and, if kept, collapse into one tie group that draws a spurious
# horizontal line across panel C; they are dropped here (this is also what the
# published n = 18,383 corresponds to).
old = old[old.PoPS_Score != 0]
new = new[new.PoPS_Score != 0]

fig = plt.figure(figsize=(8.32, 7.90))
RECT_A = [0.130, 0.545, 0.830, 0.425]
RECT_B = [0.105, 0.075, 0.360, 0.360]
RECT_C = [0.590, 0.075, 0.375, 0.360]

# ============================== A: top 25 ==============================
axA = fig.add_axes(RECT_A)
top = new.nlargest(25, "PoPS_Score").copy()
top["SYMBOL"] = top.ENSGID.map(sym)
top = top.iloc[::-1]
cols, cats = [], []
for _, r in top.iterrows():
    if r.ENSGID in sig and r.SYMBOL in flames:
        cols.append(PURPLE); cats.append("both")
    elif r.ENSGID in sig:
        cols.append(BLUE); cats.append("magma")
    else:
        cols.append(TEAL); cats.append("pops")
y = np.arange(len(top))
axA.barh(y, top.PoPS_Score, color=cols, height=0.74)
axA.set_yticks(y)
axA.set_yticklabels(top.SYMBOL, fontsize=8)
axA.set_xlim(0, top.PoPS_Score.max() * 1.16)
axA.set_xlabel(f"PoPS score   (full feature set, {N_FEATURES:,} features, "
               f"{len(new):,} genes)", fontsize=9)
axA.set_title("A   PoPS top 25", loc="left", fontsize=10, pad=8)
axA.tick_params(axis="y", length=0, pad=3)
for yy, (_, r) in zip(y, top.iterrows()):
    axA.text(r.PoPS_Score + top.PoPS_Score.max() * 0.010, yy,
             f"{r.PoPS_Score:.2f}", va="center", fontsize=6.8)
axA.set_ylim(-0.7, len(top) - 0.3)
axA.legend(handles=[Patch(color=PURPLE, label="+ MAGMA sig. + FLAMES"),
                    Patch(color=BLUE, label="+ MAGMA sig. only"),
                    Patch(color=TEAL, label="PoPS only")],
           frameon=False, loc="lower right", fontsize=7.5, handlelength=1.1,
           handleheight=0.9, borderpad=0.2)

# ========================= B: reproducibility =========================
axB = fig.add_axes(RECT_B)
m = old.merge(new, on="ENSGID", suffixes=("_old", "_new"))
r_b = np.corrcoef(m.PoPS_Score_old, m.PoPS_Score_new)[0, 1]
axB.scatter(m.PoPS_Score_old, m.PoPS_Score_new, s=2.2, color=TEAL,
            alpha=0.35, linewidths=0, rasterized=True)
lim = [min(m.PoPS_Score_old.min(), m.PoPS_Score_new.min()) - 0.15,
       max(m.PoPS_Score_old.max(), m.PoPS_Score_new.max()) + 0.15]
axB.plot(lim, lim, ls=(0, (4, 3)), lw=0.9, color="#555555", zorder=0)
axB.set_xlim(lim); axB.set_ylim(lim)
axB.set_xlabel("Published PoPS score", fontsize=9)
axB.set_ylabel("Re-run PoPS score", fontsize=9)
axB.set_title("B   Reproducibility of PoPS", loc="left", fontsize=10, pad=8)
axB.text(0.04, 0.94, f"r = {r_b:.3f}\nn = {len(m):,}", transform=axB.transAxes,
         ha="left", va="top", fontsize=7.5, color="#333333")

# ======================= C: feature-set sensitivity =======================
axC = fig.add_axes(RECT_C)
naive = pd.read_csv(NOPATH, sep="\t")[["ENSGID", "PoPS_Score"]].dropna()
naive = naive[naive.PoPS_Score != 0]
c = new.merge(naive, on="ENSGID", suffixes=("_full", "_naive"))
c["rk_full"] = c.PoPS_Score_full.rank(ascending=False, method="min")
c["rk_naive"] = c.PoPS_Score_naive.rank(ascending=False, method="min")
c["lf"] = np.log10(c.rk_full)
c["ln"] = np.log10(c.rk_naive)
c["SYMBOL"] = c.ENSGID.map(sym)

axC.scatter(c.lf, c.ln, s=2.2, color=TEAL, alpha=0.30, linewidths=0,
            rasterized=True)
lo = min(c.lf.min(), c.ln.min()) - 0.15
hi = max(c.lf.max(), c.ln.max()) + 0.15
axC.plot([lo, hi], [lo, hi], ls=(0, (4, 3)), lw=0.9, color="#555555", zorder=0)

c = c.dropna(subset=["SYMBOL"]).drop_duplicates("SYMBOL")
# the three genes the caption discusses: the drug target that loses most of its
# support, the housekeeping artefact that rises to first, and the statin target
marks = []
for name, col, dy in (("CETP", ORANGE, 9), ("UBC", RED, 10), ("HMGCR", BLUE, 9)):
    hit = c[c.SYMBOL == name]
    if len(hit):
        marks.append((hit.iloc[0], col, dy))
for r, col, dy in marks:
    axC.scatter([r.lf], [r.ln], s=26, color=col, zorder=5, linewidths=0)
    axC.annotate(r.SYMBOL, (r.lf, r.ln), textcoords="offset points",
                 xytext=(6, dy), fontsize=7.5, color=col)

axC.set_xlim(lo, hi); axC.set_ylim(lo, hi)
axC.set_xlabel(r"$\log_{10}$ rank — full features", fontsize=9)
axC.set_ylabel(r"$\log_{10}$ rank — pathway-naive", fontsize=9)
axC.set_title("C   Feature-set sensitivity", loc="left", fontsize=10, pad=8)

fig.savefig(os.path.join(OUT, "FigS3_PoPS_prioritization.pdf"))
fig.savefig(os.path.join(OUT, "FigS3_PoPS_prioritization.png"), dpi=300)
fig.savefig(os.path.join(OUT, "FigS3_PoPS_prioritization.tif"), dpi=300,
            pil_kwargs={"compression": "tiff_lzw"})

print("A top25:", ", ".join(top.SYMBOL[::-1]))
print("A counts:", {k: cats.count(k) for k in ("both", "magma", "pops")})
print(f"B r={r_b:.4f} n={len(m)}")
print(f"C n={len(c)}")
for r, col, _ in marks:
    print(f"   {r.SYMBOL:6s} {r.rk_full:6.0f} -> {r.rk_naive:6.0f}")
print("saved", OUT)
