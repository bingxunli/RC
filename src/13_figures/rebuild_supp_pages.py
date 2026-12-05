"""Rebuild selected pages of the combined supplementary figure PDF.

Captions are read straight out of the edited manuscript docx so the PDF pages
can never drift from the docx figure legends.  Only the pages listed in PAGES
are re-rendered; every other page is copied through unchanged, so the script is
idempotent and can be re-run after each figure is redrawn.

Page numbering: the combined PDF is S1..S8 on pages 1..8, and the matching
docx caption paragraphs are 99..106, i.e. paragraph index = 98 + page number.
"""
import os
import sys
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import docx
from pypdf import PdfReader, PdfWriter

PKG = os.environ.get("SUBMISSION_DIR", os.environ.get("RC_ROOT", ".") + "/submission")
DOCX = os.path.join(PKG, "01_Manuscript", "MS00_Manuscript_RC_GWAS.docx")
COMBINED = os.path.join(PKG, "04_Additional_files",
                        "Additional_file_3_Supplementary_Figures_S1-S8.pdf")
OUT = os.environ.get("FIG_DIR", os.environ.get("RC_ROOT", ".") + "/results/figures")
os.makedirs(OUT, exist_ok=True)

FIGS = {
    2: os.environ.get("RC_ROOT", ".") + "/RC_figS2_v2_2026-12-04/FigS2_Enrichment.png",
    3: os.environ.get("RC_ROOT", ".") + "/RC_figS3_v2_2026-12-04/FigS3_PoPS_prioritization.png",
    4: os.environ.get("RC_ROOT", ".") + "/RC_figS4_v2_2026-12-04/FigS4_FLAMES_gene_dense_loci.png",
    5: os.environ.get("RC_ROOT", ".") + "/RC_figS56_v2_2026-12-04/FigS5_Evidence_convergence.png",
    6: os.environ.get("RC_ROOT", ".") + "/RC_figS56_v2_2026-12-04/FigS6_Core_gene_list.png",
    8: os.environ.get("RC_ROOT", ".") + "/RC_figS8_v2_2026-12-04/FigS8_SingleCell_enrichment.png",
}

PAGES = [int(a) for a in sys.argv[1:]] or [4, 5, 6]

doc = docx.Document(DOCX)
W, H = 595.44 / 72, 841.68 / 72          # A4 portrait, inches

MARGIN_X = 0.045                          # page margin, fraction of width
TOP = 0.965                               # top of figure area, fraction of height
CAP_BOTTOM = 0.055                        # bottom of caption block
GAP = 0.14                                # inches between figure and caption
FS, LS = 8.0, 1.45                        # caption font size / line spacing

new_pages = {}
for pageno in PAGES:
    caption = doc.paragraphs[98 + pageno].text
    img = mpimg.imread(FIGS[pageno])
    ih, iw = img.shape[:2]
    aspect = ih / iw

    lines = textwrap.wrap(caption, width=104)
    cap_h = len(lines) * FS * LS / 72 + 0.06
    cap_top = CAP_BOTTOM * H + cap_h          # inches from page bottom

    # Largest box that fits the figure above the caption without letterboxing:
    # the axes are given exactly the image aspect ratio, so the drawing fills it.
    avail_bottom = cap_top + GAP
    avail_h = TOP * H - avail_bottom
    fig_h = avail_h
    fig_w = fig_h / aspect
    max_w = (1 - 2 * MARGIN_X) * W
    if fig_w > max_w:                       # width-limited (wide figures)
        fig_w = max_w
        fig_h = fig_w * aspect
    # centre the drawing in the space between the caption and the top margin, so
    # a wide figure does not end up glued to the top of an otherwise empty page
    bottom = avail_bottom + (avail_h - fig_h) / 2
    rect = [(W - fig_w) / 2 / W, bottom / H, fig_w / W, fig_h / H]

    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes(rect)
    ax.imshow(img)
    ax.axis("off")
    fig.text(MARGIN_X + 0.010, cap_top / H, "\n".join(lines), ha="left", va="top",
             fontsize=FS, family="DejaVu Sans", linespacing=LS)
    page_pdf = os.path.join(OUT, f"page_{pageno}.pdf")
    fig.savefig(page_pdf)
    fig.savefig(os.path.join(OUT, f"check_page_{pageno}.png"), dpi=120)
    plt.close(fig)
    new_pages[pageno] = PdfReader(page_pdf).pages[0]
    print(f"built page {pageno}: fig {fig_w:.2f}x{fig_h:.2f} in, "
          f"caption {len(caption)} chars / {len(lines)} lines")

reader = PdfReader(COMBINED)
writer = PdfWriter()
for i, p in enumerate(reader.pages):
    writer.add_page(new_pages[i + 1] if (i + 1) in new_pages else p)

out = os.path.join(OUT, "Additional_file_3_Supplementary_Figures_S1-S8.pdf")
with open(out, "wb") as fh:
    writer.write(fh)
print("wrote", out, "pages", len(writer.pages))
