#!/usr/bin/env bash
# =============================================================================
# MAGMA gene, tissue and gene-set analysis.
#
# Input is a SNP/P/N file derived from the corrected meta-analysis Z scores.
# Gene window is 35 kb upstream / 10 kb downstream (GRCh37), as in the paper.
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$HERE/config.sh"

OUTDIR="${OUTDIR:-$HERE/results/magma}"
MAGMA_N="${MAGMA_N:-570662}"
mkdir -p "$OUTDIR"

# Build the SNP-P file expected by MAGMA from the harmonised RC file.
python3 - "$RC_EXPOSURE" "$OUTDIR/RC.snps.tsv" <<'PY'
import sys, pandas as pd
src, dst = sys.argv[1], sys.argv[2]
d = pd.read_csv(src, sep="\t")
d = d[["SNP", "p"]].dropna()
d.to_csv(dst, sep="\t", index=False, header=False)
PY

"$MAGMA_BIN" --annotate window=35,10 \
  --snp-loc "$OUTDIR/RC.snps.tsv" \
  --gene-loc "${GENE_LOC:-$HERE/data/NCBI37.3.gene.loc}" \
  --out "$OUTDIR/RC"

"$MAGMA_BIN" --bfile "$LD_REF_PREFIX" --pval "$OUTDIR/RC.snps.tsv" n="$MAGMA_N" \
  --gene-annot "$OUTDIR/RC.genes.annot" --out "$OUTDIR/RC"

"$MAGMA_BIN" --gene-results "$OUTDIR/RC.genes.raw" \
  --set-annot "${GENESET_ANNOT:-$HERE/data/msigdb.canonical.sets}" \
  --out "$OUTDIR/RC_gsa"

"$MAGMA_BIN" --gene-results "$OUTDIR/RC.genes.raw" \
  --gene-covar "${GTEX_COVAR:-$HERE/data/GTEx_v8_tissue_expression.txt}" \
  --out "$OUTDIR/RC_tissue"

echo "MAGMA outputs in $OUTDIR"
