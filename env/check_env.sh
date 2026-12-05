#!/usr/bin/env bash
# Check that every required tool and input file is visible before a long run.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"

fail=0
check_bin() {
  if command -v "$1" >/dev/null 2>&1; then
    echo "OK  binary  $1"
  else
    echo "MISSING binary  $1"; fail=1
  fi
}
check_file() {
  if [ -e "$1" ]; then
    echo "OK  file    $1"
  else
    echo "MISSING file    $1"; fail=1
  fi
}

check_bin python3
check_bin Rscript
check_bin "$METAL_BIN"
check_bin "$PLINK_BIN"
check_bin "$MAGMA_BIN"
check_bin "$SMR_BIN"

check_file "$RC_EXPOSURE"
check_file "$LDL_FILE"
check_file "$LD_REF_PREFIX.bed"
check_file "$LD_REF_PREFIX.bim"
check_file "$LD_REF_PREFIX.fam"
check_file "$FINNGEN_ROOT/finngen_R13_manifest.tsv.txt"
check_file "$HERE/data/leads_127.tsv"
check_file "$HERE/data/FLAMES_v2_80_genes.txt"

if [ "$fail" -ne 0 ]; then
  echo "Environment check failed. See docs/PIPELINE.md for setup instructions."
  exit 1
fi
echo "Environment OK."
