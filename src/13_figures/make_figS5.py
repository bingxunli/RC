"""Rebuild Fig. S5 (evidence convergence) from the 127-lead FLAMES rerun."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle

MAGMA = os.environ.get("RC_ROOT", ".") + "/results/magma/magma.genes.out"
POPS = os.environ.get("RC_WSL_ROOT", "/home/bingxun_li") + "/pops/results/my_trait_v2.preds"
FLAMES = os.environ.get("RC_ROOT", ".") + "/results/flames/FLAMES_scores.pred"
OUT = os.environ.get("FIG_DIR", os.environ.get("RC_ROOT", ".") + "/results/figures")
os.makedirs(OUT, exist_ok=True)

BLUE, ORANGE, GREY, TEAL, RED = "#3B6FB6", "#D9722F", "#D8DCE0", "#2C9C9C", "#B03A2E"
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

mag = pd.read_csv(MAGMA, sep=r"\s+")
bonf = 0.05 / len(mag)
mag["nlp"] = -np.log10(mag.P)
mag_sig = mag[mag.P < bonf].copy()

pops = pd.read_csv(POPS, sep="\t").dropna(subset=["PoPS_Score"])
pops = pops.sort_values("PoPS_Score", ascending=False).reset_index(drop=True)
pops["rank"] = np.arange(1, len(pops) + 1)

fl = pd.read_csv(FLAMES, sep="\t")
fl_ensg = set(fl.ensg)

n_mag, n_pops, n_fl = len(mag_sig), 100, len(fl_ensg)
mag_set = set(mag_sig.GENE)
pops100 = set(pops.head(100).ENSGID)

mm = mag_set & pops100
mf = mag_set & fl_ensg
pf = pops100 & fl_ensg
all3 = mag_set & pops100 & fl_ensg
print(f"MAGMA={n_mag} PoPS100={n_pops} FLAMES={n_fl}")
print(f"M&P={len(mm)} M&F={len(mf)} P&F={len(pf)} all3={len(all3)}")
print(f"only M={len(mag_set)-len(mm)-len(mf)+len(all3)} "
      f"only P={100-len(mm)-len(pf)+len(all3)} "
      f"only F={n_fl-len(mf)-len(pf)+len(all3)}")

fig = plt.figure(figsize=(9.2, 5.1))
gs = fig.add_gridspec(1, 2, width_ratios=[1.62, 1.0], wspace=0.28,
                      left=0.075, right=0.985, top=0.93, bottom=0.11)

# ---------------- A ----------------
ax = fig.add_subplot(gs[0, 0])
merged = mag.merge(pops[["ENSGID", "rank"]], left_on="GENE", right_on="ENSGID", how="inner")
notsig = merged[merged.P >= bonf]
sig = merged[merged.P < bonf]
sig_f = sig[sig.GENE.isin(fl_ensg)]

ax.scatter(np.log10(notsig["rank"]), notsig.nlp, s=1.2, c=GREY, linewidths=0, zorder=1)
ax.scatter(np.log10(sig["rank"]), sig.nlp, s=9, c=BLUE, linewidths=0, zorder=2,
           label=f"MAGMA significant (n={n_mag})")
ax.scatter(np.log10(sig_f["rank"]), sig_f.nlp, s=30, c=ORANGE, marker="^",
           linewidths=0.4, edgecolors="white", zorder=3,
           label=f"+ FLAMES nominated (n={len(mf)})")
ax.axvline(2.0, ls=(0, (4, 3)), lw=1.0, color=TEAL)
ax.axhline(-np.log10(bonf), ls=(0, (4, 3)), lw=1.0, color=RED)
ax.set_xlabel(r"log$_{10}$ PoPS rank")
ax.set_ylabel(r"$-\log_{10}P$ (MAGMA)")
ax.set_xlim(-0.12, 4.5)
ax.set_ylim(-1.2, 36)
ax.text(2.06, 34.4, "PoPS top 100", color=TEAL, fontsize=8, va="top")
ax.text(0.05, -np.log10(bonf) + 0.8, "Bonferroni", color=RED, fontsize=8)
ax.legend(frameon=False, loc="lower left", fontsize=8, handletextpad=0.4,
          borderpad=0.2, labelspacing=0.35)
ax.set_title("A   PoPS rank versus MAGMA P", loc="left", fontsize=10, pad=8)

top = sig_f.loc[sig_f.nlp.idxmax()]
ax.annotate("ALDH1A2", (np.log10(top["rank"]), top.nlp), xytext=(12, -1),
            textcoords="offset points", fontsize=8, va="center", color="#333333")

# ---------------- B ----------------
axb = fig.add_subplot(gs[0, 1])
axb.set_xlim(0, 1)
axb.set_ylim(0, 1)
axb.set_aspect("equal")
axb.axis("off")

R = 0.27
cM, cP, cF = (0.335, 0.615), (0.665, 0.615), (0.50, 0.385)
for c, col in [(cM, BLUE), (cP, TEAL), (cF, ORANGE)]:
    axb.add_patch(Circle(c, R, facecolor=col, alpha=0.20, edgecolor=col, lw=1.0))

axb.text(cM[0] - 0.03, 0.975, "MAGMA", color=BLUE, ha="center", fontsize=9)
axb.text(cM[0] - 0.03, 0.930, str(n_mag), color=BLUE, ha="center", fontsize=9)
axb.text(cP[0] + 0.03, 0.975, "PoPS top100", color=TEAL, ha="center", fontsize=9)
axb.text(cP[0] + 0.03, 0.930, str(n_pops), color=TEAL, ha="center", fontsize=9)
axb.text(cF[0], 0.062, "FLAMES", color=ORANGE, ha="center", fontsize=9)
axb.text(cF[0], 0.017, str(n_fl), color=ORANGE, ha="center", fontsize=9)

only_m = len(mag_set) - len(mm) - len(mf) + len(all3)
only_p = 100 - len(mm) - len(pf) + len(all3)
only_f = n_fl - len(mf) - len(pf) + len(all3)

axb.text(0.185, 0.655, str(only_m), ha="center", va="center", fontsize=10)
axb.text(0.815, 0.655, str(only_p), ha="center", va="center", fontsize=10)
axb.text(0.50, 0.235, str(only_f), ha="center", va="center", fontsize=10)
axb.text(0.50, 0.735, str(len(mm) - len(all3)), ha="center", va="center", fontsize=10)
axb.text(0.335, 0.445, str(len(mf) - len(all3)), ha="center", va="center", fontsize=10)
axb.text(0.665, 0.445, str(len(pf) - len(all3)), ha="center", va="center", fontsize=10)
axb.text(0.50, 0.545, str(len(all3)), ha="center", va="center", fontsize=13,
         fontweight="bold", color=RED)
axb.set_title("B   Three-way overlap", loc="left", fontsize=10, pad=8)

fig.savefig(os.path.join(OUT, "FigS5_Evidence_convergence.pdf"))
fig.savefig(os.path.join(OUT, "FigS5_Evidence_convergence.png"), dpi=200)
fig.savefig(os.path.join(OUT, "FigS5_Evidence_convergence.tif"), dpi=400,
            pil_kwargs={"compression": "tiff_lzw"})
print("saved S5")
