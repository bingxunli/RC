"""Driver for FLAMES_scoring.main so that `filt` can be a real None
(the argv path would turn it into a string and collapse the 750 kb window).

Usage:  python run_flames_scoring.py <annots_dir> <outdir> [name]
"""
import glob
import os
import sys

sys.path.insert(0, os.environ.get("FLAMES_PKG", os.environ.get("RC_ROOT", ".") + "/FLAMES"))

import FLAMES_scoring  # noqa: E402

MODEL_DIR = os.environ.get("FLAMES_PKG", os.environ.get("RC_ROOT", ".") + "/FLAMES") + "/model"

annots_dir = sys.argv[1]
outdir = sys.argv[2]
name = sys.argv[3] if len(sys.argv) > 3 else "FLAMES_scores"

infiles = sorted(glob.glob(os.path.join(annots_dir, "annotated_*.txt")))
print("annotated files:", len(infiles), flush=True)
if not infiles:
    raise SystemExit("no annotated_*.txt found in " + annots_dir)
os.makedirs(outdir, exist_ok=True)

FLAMES_scoring.main(
    MODEL_DIR,   # model_dir
    infiles,     # input (explicit list; the isdir branch has a stale-variable bug)
    0.725,       # pops_combi (unused inside Flames_scoring, kept for signature)
    750000,      # filt: same 750 kb window; filt=None would call the missing
                 # adjust_PoPS_scores() helper that this FLAMES copy never defines
    outdir,      # outdir
    name,        # output name
)
