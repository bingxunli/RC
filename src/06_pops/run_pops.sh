#!/usr/bin/env bash
# =============================================================================
# Run PoPS with the full feature set and, optionally, the pathway-naive set.
#
# The MAGMA prefix must already be restricted to the feature-gene universe;
# PoPS builds its error covariance from the gene annotation and will silently
# misalign if the MAGMA gene order differs.
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$HERE/config.sh"

POPS_PY="${POPS_PY:-$POPS_FEAT_DIR/../pops.py}"
MAGMA_PREFIX="${MAGMA_PREFIX:-$HERE/results/magma/RC_pops}"
NCHUNKS="${NCHUNKS:-116}"
OUT="${OUT:-$POPS_RESULTS/my_trait_v2}"
SUBSET="${SUBSET:-}"
FEAT_DIR="${FEAT_DIR:-$POPS_FEAT_DIR}"

prefix="$FEAT_DIR/features_munged/pops_features"
args=(
  --gene_annot_path "$FEAT_DIR/gene_annots.txt"
  --feature_mat_prefix "$prefix"
  --num_feature_chunks "$NCHUNKS"
  --magma_prefix "$MAGMA_PREFIX"
  --out_prefix "$OUT"
  --random_seed 42
)
if [ -n "$SUBSET" ]; then
  args+=(--subset_features_path "$SUBSET")
fi
python3 "$POPS_PY" "${args[@]}"

echo "PoPS results written with prefix $OUT"
