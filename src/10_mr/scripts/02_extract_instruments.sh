#!/usr/bin/env bash
# =============================================================================
#  02_extract_instruments.sh  --  Module 2: pull instrument rows out of every
#                                 outcome file
# -----------------------------------------------------------------------------
#  Purpose
#    Each of the 827 FinnGen outcome files runs from a few hundred MB to
#    several GB, so loading them into R one at a time is not viable. This
#    script streams them through gzip + awk and keeps only the rows for the
#    instrument rsIDs, writing one small cache file per phenocode that 03 and
#    07 can read cheaply and repeatedly.
#    Cache files are named by phenocode and are resumable: a file that already
#    exists and is non-empty is skipped.
#
#  FinnGen R13 column positions (tab-separated, with a header)
#    $3 ref   $4 alt   $5 rsids   $7 pval   $9 beta   $10 sebeta   $11 af_alt
#
#  Usage
#    ./scripts/02_extract_instruments.sh <FILE_LIST.tsv> <INSTRUMENT_ID_FILE> <CACHE_DIR> [JOBS]
#
#    Example (multivariable layer, 249 sites)
#      ./scripts/02_extract_instruments.sh output/outcome_files.tsv \
#          output/instrument_ids.txt output/uvmr_cache 10
#
#    Example (univariable layer, 126 sites)
#      ./scripts/02_extract_instruments.sh output/outcome_files.tsv \
#          output/rc_instruments/rc_instrument_ids.txt output/uvmr_cache_126 10
#
#  FILE_LIST.tsv, one line per outcome: system <tab> phenocode <tab> abspath
#
#  Dependencies
#    bash, gzip, awk (gawk or mawk), xargs
#    Measured: 827 files / 10 workers = ~37 min (spinning disk, ~900 GB total)
# =============================================================================
set -uo pipefail

LIST="${1:?file list required}"
INSTRUMENT_FILE="${2:?instrument file required}"
CACHE_DIR="${3:?cache dir required}"
JOBS="${4:-8}"

mkdir -p "$CACHE_DIR"

# Force absolute paths: workers run from a different directory later on, so a
# relative path would silently resolve to the wrong place.
IDS="$(cd "$(dirname "$INSTRUMENT_FILE")" && pwd)/$(basename "$INSTRUMENT_FILE")"
if [[ ! -r "$IDS" ]]; then echo "FATAL: cannot read $IDS" >&2; exit 1; fi
N_ID="$(grep -cE '^rs[0-9]+$' "$IDS")"
if [[ "$N_ID" -lt 10 ]]; then
  echo "FATAL: only $N_ID rsIDs in $IDS" >&2; exit 1
fi
LIST="$(cd "$(dirname "$LIST")" && pwd)/$(basename "$LIST")"
[[ -r "$LIST" ]] || { echo "FATAL: cannot read $LIST" >&2; exit 1; }

export IDS CACHE_DIR

# ---------------------------------------------------------------------------
# Process a single file. Skip when the cache exists and holds more than the
# header line.
# ---------------------------------------------------------------------------
process_one() {
  local pheno="$1" path="$2" out nrows rc
  out="$CACHE_DIR/$pheno.instr.tsv"
  if [[ -s "$out" ]] && [[ "$(wc -l < "$out")" -gt 1 ]]; then
    echo "skip  $pheno"; return 0
  fi
  gzip -cd "$path" | LC_ALL=C awk -F'\t' -v ids="$IDS" '
    BEGIN {
      # Load the rsID list into an in-memory associative array
      while ((getline l < ids) > 0) {
        gsub(/\r/, "", l)
        if (l ~ /^rs[0-9]+$/) keep[l] = 1
      }
      n = 0; for (k in keep) n++
      if (n == 0) { print "FATAL: empty instrument table" > "/dev/stderr"; exit 2 }
      print "rsid\tref\talt\tbeta\tsebeta\tpval\taf_alt"
    }
    FNR == 1 { next }                     # skip each file header
    ($5 in keep) {
      print $5 "\t" $3 "\t" $4 "\t" $9 "\t" $10 "\t" $7 "\t" $11
    }
  ' > "$out.tmp"
  rc=$?
  if [[ $rc -ne 0 ]]; then
    echo "FAIL  $pheno (rc=$rc)" >&2
    rm -f "$out.tmp"
    return 1
  fi
  nrows=$(( $(wc -l < "$out.tmp") - 1 ))
  mv "$out.tmp" "$out"
  if [[ "$nrows" -lt 50 ]]; then
    echo "WARN  $pheno rows=$nrows" >&2
  else
    echo "ok    $pheno rows=$nrows"
  fi
}
export -f process_one

echo "Instrument rsIDs: $N_ID"
echo "Outcome files:    $(wc -l < "$LIST")"
echo "Workers:          $JOBS"
echo "Cache:            $CACHE_DIR"
START=$(date +%s)

# Feed "phenocode|path" pairs to the workers.
# '|' is the delimiter because it cannot occur in a Windows path, and
# xargs -I rewrites the delimiter into a newline, so paths containing spaces
# survive intact.
awk -F'\t' '{print $2 "|" $3}' "$LIST" | \
  xargs -P "$JOBS" -I@ bash -c 'l="@"; process_one "${l%%|*}" "${l#*|}"'

END=$(date +%s)
echo "Extraction finished in $((END-START)) s"
echo "Cached files: $(ls "$CACHE_DIR"/*.instr.tsv 2>/dev/null | wc -l)"
