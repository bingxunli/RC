"""Rebuild Fig. S6 (convergent-evidence gene lists) from the 127-lead FLAMES rerun."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

MAGMA = os.environ.get("RC_ROOT", ".") + "/results/magma/magma.genes.out"
POPS = os.environ.get("RC_WSL_ROOT", "/home/bingxun_li") + "/pops/results/my_trait_v2.preds"
FLAMES = os.environ.get("RC_ROOT", ".") + "/results/flames/FLAMES_scores.pred"
OUT = os.environ.get("FIG_DIR", os.environ.get("RC_ROOT", ".") + "/results/figures")
os.makedirs(OUT, exist_ok=True)

BLUE, GREY, TEAL, RED, DARK = "#3B6FB6", "#C6CBD1", "#2C9C9C", "#B03A2E", "#333333"
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8.5,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

mag = pd.read_csv(MAGMA, sep=r"\s+")
bonf = 0.05 / len(mag)
mag_sig = mag[mag.P < bonf].copy()
mag_sig["nlp"] = -np.log10(mag_sig.P)

pops = pd.read_csv(POPS, sep="\t").dropna(subset=["PoPS_Score"])
pops = pops.sort_values("PoPS_Score", ascending=False).reset_index(drop=True)
pops["rank"] = np.arange(1, len(pops) + 1)
pops_rank = dict(zip(pops.ENSGID, pops["rank"]))
pops100 = set(pops.head(100).ENSGID)

fl = pd.read_csv(FLAMES, sep="\t").sort_values("FLAMES_scaled", ascending=False)
fl = fl.drop_duplicates(subset=["ensg"])
fl_ensg = set(fl.ensg)
fl_scaled = dict(zip(fl.ensg, fl.FLAMES_scaled))

mag_set = set(mag_sig.GENE)
triple = mag_sig[mag_sig.GENE.isin(mag_set & pops100 & fl_ensg)].copy()
dual = mag_sig[mag_sig.GENE.isin((mag_set & fl_ensg) - pops100)].copy()

triple["rank"] = triple.GENE.map(pops_rank)
triple["fsc"] = triple.GENE.map(fl_scaled)
dual["rank"] = dual.GENE.map(pops_rank)

triple = triple.sort_values("P", ascending=True).reset_index(drop=True)
dual = dual.sort_values("rank", ascending=True).reset_index(drop=True)
print("triple:", len(triple), "dual:", len(dual))

nA, nB = len(triple), len(dual)
fig = plt.figure(figsize=(9.6, 7.6))
gs = fig.add_gridspec(1, 5, width_ratios=[1.95, 0.50, 0.60, 0.28, 1.55], wspace=0.05,
                      left=0.105, right=0.975, top=0.925, bottom=0.075)

# ---------------- A: bars ----------------
axA = fig.add_subplot(gs[0, 0])
y = np.arange(nA)
axA.barh(y, triple.nlp, color=BLUE, height=0.68)
axA.set_yticks(y)
axA.set_yticklabels(triple.SYMBOL, fontsize=8)
axA.invert_yaxis()
axA.set_xlim(0, triple.nlp.max() * 1.34)
axA.set_ylim(nA - 0.5, -0.5)
axA.set_xlabel(r"$-\log_{10}P$ (MAGMA)")
axA.set_title(f"A   Triple evidence (n = {nA})", loc="left", fontsize=10, pad=8)
for yy, p, v in zip(y, triple.P, triple.nlp):
    axA.text(v + triple.nlp.max() * 0.025, yy, f"{p:.0e}", va="center", fontsize=7,
             color=DARK)
axA.tick_params(axis="y", length=0, pad=3)

# ---------------- A: PoPS rank column ----------------
axP = fig.add_subplot(gs[0, 1], sharey=axA)
axP.set_xlim(0, 1)
axP.axis("off")
axP.text(0.5, -1.0, "PoPS\nrank", ha="center", va="bottom", fontsize=8.5)
for yy, r in zip(y, triple["rank"]):
    axP.text(0.5, yy, f"#{int(r)}", ha="center", va="center", fontsize=7.5,
             color=TEAL if r <= 100 else "#555555")

# ---------------- A: FLAMES scaled column ----------------
axF = fig.add_subplot(gs[0, 2], sharey=axA)
axF.set_xlim(0, 1)
axF.axis("off")
axF.text(0.5, -1.0, "FLAMES\nscaled", ha="center", va="bottom", fontsize=8.5)
for yy, s in zip(y, triple.fsc):
    axF.text(0.5, yy, f"{s:.2f}", ha="center", va="center", fontsize=7.5, color=DARK)

# ---------------- B ----------------
axB = fig.add_subplot(gs[0, 4])
yb = np.arange(nB)
vals = np.log10(dual["rank"].astype(float))
colors = [RED if s == "HMGCR" else GREY for s in dual.SYMBOL]
axB.barh(yb, vals, color=colors, height=0.68)
axB.set_yticks(yb)
axB.set_yticklabels(dual.SYMBOL, fontsize=7.6)
axB.invert_yaxis()
axB.set_xlim(0, vals.max() * 1.30)
axB.set_ylim(nB - 0.5, -0.5)
axB.set_xlabel(r"log$_{10}$ PoPS rank")
axB.set_title(f"B   Dual evidence (n = {nB})", loc="left", fontsize=10, pad=8)
for yy, r, v in zip(yb, dual["rank"], vals):
    axB.text(v + vals.max() * 0.03, yy, f"#{int(r)}", va="center", fontsize=7,
             color=DARK)
axB.tick_params(axis="y", length=0, pad=3)
axB.spines["left"].set_visible(True)

fig.savefig(os.path.join(OUT, "FigS6_Core_gene_list.pdf"))
fig.savefig(os.path.join(OUT, "FigS6_Core_gene_list.png"), dpi=200)
fig.savefig(os.path.join(OUT, "FigS6_Core_gene_list.tif"), dpi=400,
            pil_kwargs={"compression": "tiff_lzw"})
print("saved S6")
