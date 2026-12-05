"""Rebuild Fig. S8 from the new WebCSEA job by stacking its three standard
output pages (organ system / top-20 tissues / top-20 general cell types).

WebCSEA emits each plot on a 864 x 576 pt landscape page; the published figure
stacked the three on one 864 x 1080 pt portrait page, i.e. each panel is scaled
by (1.0, 0.625) and tiled.  The same transform is applied here so the new figure
keeps the original layout.
"""
import os

from pypdf import PdfReader, PdfWriter, Transformation

SRC = os.environ.get("RC_ROOT", ".") + "/results/webcsea"
OUT = os.environ.get("RC_ROOT", ".") + "/RC_figS8_v2_2026-12-04"
os.makedirs(OUT, exist_ok=True)

# The "_clean" renders are WebCSEA's publication-ready output: identical point
# values to the default renders, but without the cell-type text labels that
# clutter the default plots and without the label-repulsion jitter.
PANELS = ["WebCSEA_clean_Organ_system.pdf",
          "WebCSEA_clean_Top20_tissues.pdf",
          "WebCSEA_clean_Top20_general_cell_type.pdf"]

SY = 0.625
pages = [PdfReader(os.path.join(SRC, p)).pages[0] for p in PANELS]
w = float(pages[0].mediabox.width)
h = float(pages[0].mediabox.height)

writer = PdfWriter()
sheet = writer.add_blank_page(width=w, height=h * SY * len(pages))
for i, src in enumerate(pages):
    dy = (len(pages) - 1 - i) * h * SY          # first panel on top
    sheet.merge_transformed_page(src, Transformation().scale(1.0, SY).translate(0, dy))

out = os.path.join(OUT, "FigS8_SingleCell_enrichment.pdf")
with open(out, "wb") as fh:
    writer.write(fh)
print("wrote", out, "size", w, "x", h * SY * len(pages))

# Rasterise to the 2100 x 2700 px / 300 dpi geometry of the published panel
# (render at 3x then downsample, so the small dots stay crisp).
import pypdfium2 as pdfium
from PIL import Image

pdf = pdfium.PdfDocument(out)
im = pdf[0].render(scale=2100.0 / w * 3).to_pil().convert("RGB")
im = im.resize((2100, 2700), Image.LANCZOS)
im.save(os.path.join(OUT, "FigS8_SingleCell_enrichment.png"), dpi=(300, 300))
im.save(os.path.join(OUT, "FigS8_SingleCell_enrichment.tif"), dpi=(300, 300),
        compression="tiff_lzw")
im.save(os.path.join(OUT, "check_FigS8.png"))
print("wrote png/tif 2100x2700 @300dpi")
