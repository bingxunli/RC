#!/usr/bin/env bash
# =============================================================================
# Annotate the 127 lead variants with ANNOVAR and CADD.
#
# ANNOVAR and CADD are external services/binaries; this wrapper only defines
# the canonical inputs and outputs. Set ANNOVAR_BIN and the table directory
# before running.
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$HERE/config.sh"

LEADS="${LEADS:-$HERE/data/leads_127.tsv}"
OUTDIR="${OUTDIR:-$FINEMAP_DIR/annot}"
mkdir -p "$OUTDIR"

# ANNOVAR expects a file with SNP, CHR, BP, A1, A2.
awk -F '\t' 'NR==1 || $1 ~ /^rs/ {print $1"\t"$2"\t"$3"\t"$4"\t"$5}' \
  "$LEADS" > "$OUTDIR/leads.avinput"

if [ -n "${ANNOVAR_BIN:-}" ]; then
  "$ANNOVAR_BIN" -i "$OUTDIR/leads.avinput" -o "$OUTDIR/leads.annot" \
    --dbtype "${ANNOVAR_DB:-refGene,ensGene}" --buildver hg19
else
  echo "ANNOVAR_BIN not set; wrote $OUTDIR/leads.avinput for manual annotation."
fi

# CADD is fetched by src/05_finemap/precompute_cadd.py for the credible-set
# variants. Run that after fine-mapping.
echo "Annotation input prepared in $OUTDIR"
