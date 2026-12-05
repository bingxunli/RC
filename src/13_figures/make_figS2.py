"""Rebuild Fig. S2 (gene / tissue / pathway enrichment) for the v2 results.

Panel A uses the corrected MAGMA run plus the new PoPS and FLAMES calls and is
restricted to protein-coding genes (the rebuilt annotation includes very short
lncRNAs that can inherit a whole locus signal from a handful of SNPs; a 2-SNP
lncRNA at the ANGPTL3 locus otherwise outranks every coding gene).  Panels B
and C are regenerated from the same MAGMA output files that produced the
published panels, because the tissue gene-property and competitive gene-set
analyses were not re-run.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

B = os.environ.get("RC_ROOT", ".")
MAGMA = B + "/results/magma/magma.genes.out"
POPS = os.environ.get("RC_WSL_ROOT", "/home/bingxun_li") + "/pops/results/my_trait_v2.preds"
FLAMES = B + "/results/flames/FLAMES_scores.pred"
BIOTYPE = (os.environ.get("RC_WSL_ROOT", "/home/bingxun_li") + "/FLAMES/Annotation_data/ENSG/"
           "ENSG.v102.genes.txt")
TISSUE = (os.environ.get("RC_WSL_ROOT", "/home/bingxun_li") + "/FLAMES/magma_results/"
          "magma_exp_gtex_v8_ts_avg_log2TPM.gsa.out")
SETS = os.environ.get("RC_WSL_ROOT", "/home/bingxun_li") + "/FLAMES/magma_results/magma.gsa.out"
OUT = os.environ.get("FIG_DIR", B + "/results/figures")
os.makedirs(OUT, exist_ok=True)

PURPLE, TEAL, GREY = "#8B3A8F", "#1A9E8F", "#C3CAD2"
RED, ORANGE, BLUE = "#C0392B", "#E8A87C", "#2B6CB0"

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

# MSigDB names that MAGMA truncates to 30 characters in its .gsa.out
SET_NAMES = {
    "WP_CHOLESTEROL_METABOLISM": "Cholesterol metabolism [WP]",
    "WP_METABOLIC_PATHWAY_OF_LDL_...": "Metabolic pathway of LDL, HDL and TG including diseases [WP]",
    "REACTOME_PLASMA_LIPOPROTEIN_...4": "Plasma lipoprotein assembly, remodeling and clearance [Reactome]",
    "WP_STATIN_INHIBITION_OF_CHOL...": "Statin inhibition of cholesterol production [WP]",
    "REACTOME_PLASMA_LIPOPROTEIN_...2": "Plasma lipoprotein remodeling [Reactome]",
    "GOBP_STEROL_HOMEOSTASIS": "Sterol homeostasis [GO BP]",
    "REACTOME_ASSEMBLY_OF_ACTIVE_...": "Assembly of active LPL and LIPC lipase complexes [Reactome]",
    "GOBP_LIPID_HOMEOSTASIS": "Lipid homeostasis [GO BP]",
    "GOBP_REVERSE_CHOLESTEROL_TRA...": "Reverse cholesterol transport [GO BP]",
    "GOBP_REGULATION_OF_PLASMA_LI...": "Regulation of plasma lipoprotein particle levels [GO BP]",
    "GOBP_PHOSPHOLIPID_HOMEOSTASIS": "Phospholipid homeostasis [GO BP]",
    "GOBP_STEROL_TRANSPORT": "Sterol transport [GO BP]",
    "GOCC_PROTEIN_LIPID_COMPLEX": "Protein-lipid complex [GO CC]",
    "GOBP_ACYLGLYCEROL_HOMEOSTASIS": "Acylglycerol homeostasis [GO BP]",
    "GOMF_APOLIPOPROTEIN_BINDING": "Apolipoprotein binding [GO MF]",
    "GOBP_CHOLESTEROL_EFFLUX": "Cholesterol efflux [GO BP]",
    "GOBP_REGULATION_OF_STEROL_TR...": "Regulation of sterol transport [GO BP]",
    "WP_FAMILIAL_HYPERLIPIDEMIA_T...1": "Familial hyperlipidemia type 1 [WP]",
}


def pretty_set(v):
    if v in SET_NAMES:
        return SET_NAMES[v]
    tag = ""
    for pre, t in (("WP_", " [WP]"), ("REACTOME_", " [Reactome]"),
                   ("GOBP_", " [GO BP]"), ("GOCC_", " [GO CC]"), ("GOMF_", " [GO MF]")):
        if v.startswith(pre):
            v, tag = v[len(pre):], t
            break
    return v.replace("_", " ").capitalize() + tag


mag = pd.read_csv(MAGMA, sep=r"\s+")
bonf = 0.05 / len(mag)
bio = pd.read_csv(BIOTYPE, sep="\t", usecols=["ensembl_gene_id", "gene_biotype"])
mag = mag.merge(bio, left_on="GENE", right_on="ensembl_gene_id", how="left")
mag["nlp"] = -np.log10(mag["P"])
pc = mag[mag.gene_biotype == "protein_coding"].sort_values("P")
# Display filter: a gene window holding only a handful of SNPs cannot be
# LD-adjusted (NPARAM collapses to 1, so Z_gene is just the top SNP's Z).  The
# worst case is AL138847.1, a 1.8 kb window at the ANGPTL3 locus carrying 2
# SNPs, which returns Z = 14.9 and sits on MAGMA's 1e-50 hard cap; the previous
# run of the same gene returned the 5e-10 simulation floor.  Such windows are
# omitted from the top-20 display only -- the Bonferroni count is unaffected.
pc = pc[pc.NSNPS >= 10]

pops = pd.read_csv(POPS, sep="\t").dropna(subset=["PoPS_Score"])
pops100 = set(pops.nlargest(100, "PoPS_Score").ENSGID)
flames = set(pd.read_csv(FLAMES, sep="\t").symbol.astype(str))

fig = plt.figure(figsize=(10.9, 13.7))
# explicit rects: the three panels need very different left margins because the
# y labels are gene symbols, tissue names and MSigDB set names respectively
RECT_A = [0.105, 0.762, 0.860, 0.190]
RECT_B = [0.250, 0.360, 0.715, 0.332]
RECT_C = [0.345, 0.062, 0.620, 0.238]

# ============================== A: gene level ==============================
axA = fig.add_axes(RECT_A)
top = pc.head(20).iloc[::-1]
cols, cats = [], []
for _, r in top.iterrows():
    if r.GENE in pops100 and r.SYMBOL in flames:
        cols.append(PURPLE); cats.append("both")
    elif r.GENE in pops100:
        cols.append(TEAL); cats.append("pops")
    else:
        cols.append(GREY); cats.append("magma")
y = np.arange(len(top))
axA.barh(y, top.nlp, color=cols, height=0.72)
axA.set_yticks(y)
axA.set_yticklabels(top.SYMBOL, fontsize=8.5)
axA.set_xlabel(r"$-\log_{10}P$ (MAGMA gene level)", fontsize=9)
axA.set_xlim(0, top.nlp.max() * 1.18)
axA.set_title("A   Gene level", loc="left", fontsize=10, pad=8)
axA.tick_params(axis="y", length=0, pad=3)
for yy, (_, r) in zip(y, top.iterrows()):
    axA.text(r.nlp + top.nlp.max() * 0.008, yy, f"{r.P:.1e}", va="center", fontsize=6.8)
axA.axvline(-np.log10(bonf), ls=(0, (4, 3)), lw=1.0, color=RED)
axA.text(-np.log10(bonf) + 0.2, -1.05, "Bonferroni", color=RED, fontsize=7, va="bottom")
axA.set_ylim(-1.3, len(top) - 0.3)
axA.legend(handles=[Patch(color=PURPLE, label="+ PoPS top100 + FLAMES"),
                    Patch(color=TEAL, label="+ PoPS top100"),
                    Patch(color=GREY, label="MAGMA only")],
           frameon=False, loc="lower right", fontsize=7.5, handlelength=1.1,
           handleheight=0.9, borderpad=0.2)

# ============================== B: tissue level ==============================
tis = pd.read_csv(TISSUE, sep=r"\s+", comment="#").sort_values("P")
tis["nlp"] = -np.log10(tis["P"])
tb = -np.log10(0.05 / len(tis))

axB = fig.add_axes(RECT_B)
tis_plot = tis.iloc[::-1]
cols = [RED if v == "Liver" else (ORANGE if p < 1e-3 else GREY)
        for v, p in zip(tis_plot.VARIABLE, tis_plot.P)]
yb = np.arange(len(tis_plot))
axB.barh(yb, tis_plot.nlp, color=cols, height=0.72)
axB.set_yticks(yb)
labels = [v.replace("_", " ") for v in tis_plot.VARIABLE]
labels = [l if len(l) <= 28 else l[:26] + "..." for l in labels]
axB.set_yticklabels(labels, fontsize=6.0)
axB.set_xlabel(r"$-\log_{10}P$ (MAGMA gene-property, 54 GTEx v8 tissues)", fontsize=9)
axB.set_xlim(0, tis.nlp.max() * 1.22)
axB.set_title("B   Tissue level", loc="left", fontsize=10, pad=8)
axB.tick_params(axis="y", length=0, pad=2)
axB.set_ylim(-1.2, len(tis_plot) - 0.3)
for yy, (_, r) in zip(yb, tis_plot.iterrows()):
    if r.P < 1e-3:
        txt = f"{r.P:.1e}" + (f"   \u03b2={r.BETA:.4f}" if r.VARIABLE == "Liver" else "")
        axB.text(r.nlp + tis.nlp.max() * 0.008, yy, txt, va="center", fontsize=6.4)
axB.axvline(tb, ls=(0, (4, 3)), lw=1.0, color=RED)
axB.text(tb + 0.15, 1.0, "Bonferroni\n%.1e" % (10 ** -tb), color=RED,
         fontsize=6.5, va="bottom")

# ============================== C: pathway level ==============================
st = pd.read_csv(SETS, sep=r"\s+", comment="#")
st = st[st.TYPE == "SET"].sort_values("P")
st["nlp"] = -np.log10(st["P"])
top_set = st.head(18).iloc[::-1]

axC = fig.add_axes(RECT_C)
yc = np.arange(len(top_set))
axC.barh(yc, top_set.nlp, color=BLUE, height=0.72)
axC.set_yticks(yc)
axC.set_yticklabels([pretty_set(v) for v in top_set.VARIABLE], fontsize=6.2)
axC.set_xlabel(r"$-\log_{10}P$ (MAGMA gene-set, 17,005 sets)", fontsize=9)
axC.set_xlim(0, top_set.nlp.max() * 1.18)
axC.set_title("C   Pathway level", loc="left", fontsize=10, pad=8)
axC.tick_params(axis="y", length=0, pad=2)
for yy, (_, r) in zip(yc, top_set.iterrows()):
    axC.text(r.nlp + top_set.nlp.max() * 0.008, yy, f"{r.P:.2e}", va="center", fontsize=6.4)

fig.savefig(os.path.join(OUT, "FigS2_Enrichment.pdf"))
fig.savefig(os.path.join(OUT, "FigS2_Enrichment.png"), dpi=300)
fig.savefig(os.path.join(OUT, "FigS2_Enrichment.tif"), dpi=300,
            pil_kwargs={"compression": "tiff_lzw"})

print("A top20:", ", ".join(top.SYMBOL[::-1]))
print("A category counts:", {k: cats.count(k) for k in ("both", "pops", "magma")})
print(f"tissues {len(tis)}, bonferroni {10**-tb:.2e}, orange {sum(c==ORANGE for c in cols)}")
print(f"sets {len(st)}, passed {int((st.P < 0.05/len(st)).sum())}")
print("saved", OUT)
