#!/usr/bin/env bash
# =============================================================================
# Download the two RC GWAS summary-statistics files.
#
# GWAS Catalog does not currently expose an API for summary-statistics links.
# The script tries the canonical FTP locations and falls back to a manual
# drop-in: if the target files already exist, nothing is downloaded.
#
# Files expected in $DATA_DIR:
#   GCST90302074.tsv.gz   Karjalainen et al., Nature 2024, N = 136,016
#   GCST90499341.tsv.gz   Zoodsma et al., Nat Genet 2025, N = 434,646
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$HERE/config.sh"

mkdir -p "$DATA_DIR"

fetch() {
  local acc="$1" out="$DATA_DIR/$acc.tsv.gz"
  if [ -s "$out" ]; then
    echo "skip $acc: $out already exists"
    return 0
  fi
  local base="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
  local urls=(
    "$base/$acc/$acc.tsv.gz"
    "$base/${acc:0:11}XXX/$acc/$acc.tsv.gz"
    "https://ftp.ebi.ac.uk/pub/databases/gwas/GWAS_Catalog/summary_statistics/$acc/$acc.tsv.gz"
  )
  for url in "${urls[@]}"; do
    echo "trying $url"
    if curl -fL --retry 2 -o "$out.tmp" "$url"; then
      mv "$out.tmp" "$out"
      echo "saved $out"
      return 0
    fi
  done
  rm -f "$out.tmp"
  echo "AUTO-DOWNLOAD FAILED for $acc." >&2
  echo "Open https://www.ebi.ac.uk/gwas/studies/$acc and download the" >&2
  echo "harmonised TSV manually to: $out" >&2
  return 1
}

fetch GCST90302074
fetch GCST90499341
echo "Download step complete."
