"""Build Figure 3 -- phenome-wide MR of remnant cholesterol.

Panel A  univariable MR, 121 RC instruments, 824 FinnGen R13 endpoints
Panel B  multivariable MR, RC direct effect conditional on LDL-C

Style mirrors RC_MR_pipeline/scripts/04_report.R::plot_one() so the two panels
line up with the existing panPheWAS_* figures.

    python 10_make_figure3.py
"""

import csv
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import finngen_categories                       # noqa: E402  (needs the path first)

OUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "output"))
FIG = os.path.join(OUT, "figures")
UVMR = os.path.join(OUT, "UVMR_results.csv")
MVMR = os.path.join(OUT, "MVMR_primary.csv")
DEST = os.environ.get("FIG3_DEST") or os.path.join(FIG, "Figure3_phenome_MR.png")

# Resolution override for the submission raster.  Raising the dpi scales the
# pixel count without touching the layout or the relative type size, which is
# what the journal's 4050-px minimum actually requires.
DPI = int(os.environ.get("FIG3_DPI", "300"))

SYSTEMS = ["circulatory", "Endocrine", "nervous", "eye", "ear",
           "respiratory", "digestive", "blood", "cancer", "behavior"]

# Official FinnGen R13 disease categories, read from the "category" column of
# the endpoint manifest that produced outcome_catalog.csv.  The display labels
# used before this ("Circulatory", "Endocrine/metabolic",
# "Behavioural/psychiatric", ...) were shorthand invented during analysis and
# matched no published FinnGen term.
CATS = finngen_categories.load(OUT)


def axis_label(system, width=30):
    """Wrap the official category title for a 45-degree tick label.

    The chapter numeral is left off the axis because it is a classification
    code rather than part of the name; the full published string (numeral,
    title and FinnGen phenocode prefix) is given in the figure legend and in
    Table 2.
    """
    return finngen_categories.wrap(CATS[system]["title"], width)

INK = "#1A1A1A"
RED = "#B22222"


def num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if v == v else None


def save_vector(fig, base):
    """Write a .eps and a .pdf next to the PNG.

    ps.fonttype 42 embeds TrueType instead of Type 3, which some publishers'
    EPS preflight rejects.  It has to be set for the EPS call only: matplotlib
    3.11 reads the same rcParam when encoding mathtext in the PDF backend and
    then dies with "bytes must be in range(0, 256)".
    """
    keep = plt.rcParams["ps.fonttype"]
    try:
        plt.rcParams["ps.fonttype"] = 42
        fig.savefig(base + ".eps", bbox_inches="tight", facecolor="white")
    finally:
        plt.rcParams["ps.fonttype"] = keep
    fig.savefig(base + ".pdf", bbox_inches="tight", facecolor="white")


def load(path, method, exposure=None):
    rows = []
    with open(path, encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            if r.get("method") != method:
                continue
            if exposure is not None and r.get("exposure") != exposure:
                continue
            p = num(r.get("p"))
            if p is None or p <= 0:
                continue
            # MVMR_primary.csv carries BOTH p_bh (computed inside each parallel
            # chunk, therefore on the wrong denominator) and p_bh_all (recomputed
            # by 03b on the full 824-endpoint set).  Only p_bh_all is valid, so
            # prefer it whenever it is present.
            bh = num(r.get("p_bh_all"))
            if bh is None:
                bh = num(r.get("p_bh"))
            rows.append(dict(code=r["phenocode"], system=r["system"],
                             p=p, OR=num(r.get("OR")), bh=bh))
    rows.sort(key=lambda d: (SYSTEMS.index(d["system"]), d["code"]))
    for i, r in enumerate(rows):
        r["x"] = i
        r["y"] = -math.log10(r["p"])
    return rows


def blocks_of(rows):
    out, start = [], 0
    for s in SYSTEMS:
        n = sum(1 for r in rows if r["system"] == s)
        if n:
            out.append(dict(system=s, n=n, lo=start, hi=start + n,
                            mid=start + (n - 1) / 2.0))
        start += n
    return out


def panel(ax, rows, blocks, tag, title, ylim, fdr_cut=None):
    cmap = plt.get_cmap("Paired")
    for k, b in enumerate(blocks):
        sel = [r for r in rows if r["system"] == b["system"]]
        ax.scatter([r["x"] for r in sel], [r["y"] for r in sel], s=8,
                   color=cmap(k / 10.0), linewidths=0, alpha=0.9, zorder=3)
        if b is not blocks[0]:
            ax.axvline(b["lo"] - 0.5, color="#E2E2E2", lw=0.6, zorder=1)

    bonf = -math.log10(0.05 / len(rows))
    ax.axhline(bonf, color=INK, ls="--", lw=0.8, zorder=2)
    # After the beta/SE correction the BH-FDR cutoff (P = 2.2e-3) and the
    # Bonferroni line (P = 6.1e-5) sit only 1.6 units apart on a 0-68 axis, so
    # two right-margin labels cannot be stacked without overlapping.  A legend
    # in the empty upper-left corner is unambiguous at any axis scale.
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=INK, ls="--", lw=0.8, label="Bonferroni")]
    if fdr_cut is not None:
        ax.axhline(-math.log10(fdr_cut), color=RED, ls=":", lw=0.9, zorder=2)
        handles.append(Line2D([], [], color=RED, ls=":", lw=0.9,
                              label="BH-FDR 5%"))
    ax.legend(handles=handles, loc="upper left", frameon=False, fontsize=8.2,
              handlelength=1.9, borderpad=0.2, labelspacing=0.35)

    # No red rings and no top-hit box: the rings could only say "these are the
    # smallest", never which endpoint they were, and the box that named them
    # repeated what Table 2 already lists with ORs and confidence intervals for
    # all 39 endpoints that passed the false discovery rate.
    ax.set_xlim(-8, len(rows) + 30)
    ax.set_ylim(*ylim)
    ax.set_ylabel(r"$-\log_{10}\ P$", fontsize=10, color=INK)
    # Panel letter plus the name of the estimator only.  The claim, the counts
    # and the meaning of the two threshold lines all live in the figure legend;
    # repeating them here made the panel read like a caption.
    ax.set_title("%s  %s" % (tag, title), fontsize=11.2, loc="left", pad=9,
                 fontweight="bold", color=INK)
    ax.set_xticks([b["mid"] for b in blocks])
    ax.set_xticklabels([axis_label(b["system"]) for b in blocks],
                       fontsize=6.0, rotation=45, ha="right",
                       rotation_mode="anchor")
    # The blood category is only 34 of 824 endpoints wide, so its four-line
    # label used to run into the two-line "Neoplasms from hospital discharges"
    # label beside it.  Nudge that one label left instead of shortening the
    # official name.
    NUDGE = {"blood": -22, "cancer": +14}
    for lbl, b in zip(ax.get_xticklabels(), blocks):
        if b["system"] in NUDGE:
            lbl.set_x(lbl.get_position()[0] + NUDGE[b["system"]])
    ax.yaxis.set_major_locator(MultipleLocator(5 if ylim[1] > 10 else 1))
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(labelsize=8.5, colors=INK, length=3)


def main():
    for p in (UVMR, MVMR):
        if not os.path.exists(p):
            sys.exit("missing input: %s" % p)

    uni = load(UVMR, "IVW-random")
    mvm = load(MVMR, "MVMR-IVW random", "RC")
    blocks = blocks_of(uni)
    blocks_of(mvm)

    # Everything below is derived from the data.  The previous version hard-coded
    # the BH cutoff (0.002181), the FDR count (32) and the axis limits from one
    # particular run of the pipeline; after the beta/SE correction every one of
    # those constants was wrong, and the panel silently reported "38 FDR" for a
    # set that had 39.  Never hard-code a threshold that the input file carries.
    fdr_rows = [r for r in uni if r["bh"] is not None and r["bh"] < 0.05]
    n_fdr = len(fdr_rows)
    fdr_cut = max(r["p"] for r in fdr_rows) if fdr_rows else None

    mv_fdr = sum(1 for r in mvm if r["bh"] is not None and r["bh"] < 0.05)
    mv_nom = sum(1 for r in mvm if r["p"] < 0.05)
    mv_exp = len(mvm) * 0.05
    mv_fdr_rows = [r for r in mvm if r["bh"] is not None and r["bh"] < 0.05]
    mv_fdr_cut = max(r["p"] for r in mv_fdr_rows) if mv_fdr_rows else None

    ymax_a = max(r["y"] for r in uni) * 1.06 + 1.0
    ymax_b = max(r["y"] for r in mvm) * 1.18 + 0.4

    fig, axes = plt.subplots(2, 1, figsize=(13.4, 11.4), sharex=True,
                             gridspec_kw=dict(hspace=0.34, bottom=0.20))
    panel(axes[0], uni, blocks, "A", "Univariable MR",
          ylim=(0, ymax_a), fdr_cut=fdr_cut)
    panel(axes[1], mvm, blocks, "B", "Multivariable MR",
          ylim=(0, ymax_b), fdr_cut=mv_fdr_cut)

    os.makedirs(FIG, exist_ok=True)
    fig.savefig(DEST, dpi=DPI, bbox_inches="tight", facecolor="white")
    save_vector(fig, os.path.splitext(DEST)[0])
    print("written", DEST, "(+ .eps / .pdf)")
    # The numbers that used to be printed inside the panels are still reported
    # here, so the legend can quote them without anyone re-deriving them.
    print("A: %d endpoints, %d FDR, min p %.3g"
          % (len(uni), n_fdr, min(r["p"] for r in uni)))
    print("B: %d endpoints, %d nominal (%.0f expected), %d FDR, min p %.3g"
          % (len(mvm), mv_nom, mv_exp, mv_fdr, min(r["p"] for r in mvm)))


if __name__ == "__main__":
    main()
