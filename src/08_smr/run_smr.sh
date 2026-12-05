#!/usr/bin/env bash
# =============================================================================
# Run SMR + HEIDI for all 49 GTEx v8 tissues against the CORRECTED RC GWAS.
#
#   SMR_BIN   path to the smr executable
#   GWAS      RC_smr_fixed_besd.txt   (corrected b/se, subset to the besd SNPs)
#   BFILE     gtex8                   (1000G EUR subset to the same SNPs)
#   OUTDIR    gtex8_out
#   PARALLEL  how many tissues at once
#
# Why the two inputs are subset: SMR only tests SNPs present in both the besd and
# the GWAS, and computes LD only among those.  The distributed reference has
# 22,665,064 SNPs and the GWAS 11,071,938, but their union across the 49 GTEx v8
# tissues is only 3,313,991.  Subsetting both to that set is equivalent (checked
# by diffing one tissue run against the full-file run) and ~7x faster.
#
# To run the full-file version instead, drop "_besd" from GWAS and use
# BFILE=g1000/g1000_eur.  Results are identical; only the wall time differs
# (~2x slower, because SMR then also computes LD on SNPs it will never test).
#
# NOTE ON THREADS: --thread-num buys almost nothing here -- measured on this
# box each smr process sat at ~1 core regardless of --thread-num 1 vs 5, so the
# throughput comes from PARALLEL, not from THREADS.  Keep THREADS=1 and raise
# PARALLEL until memory runs out (~1.2-1.6 GB resident per tissue).
# =============================================================================
set -uo pipefail

SMR_BIN="${SMR_BIN:-./smr}"
GWAS="${GWAS:-GWAS/RC_smr_fixed_besd.txt}"
BEQTL_DIR="${BEQTL_DIR:-eqtl/GTEx8}"
BFILE="${BFILE:-g1000/gtex8}"
OUTDIR="${OUTDIR:-gtex8_out}"
THREADS="${THREADS:-1}"
PARALLEL="${PARALLEL:-12}"

mkdir -p "$OUTDIR"

run_one() {
    t="$1"
    [ -s "$OUTDIR/$t.smr" ] && { echo "skip $t (done)"; return 0; }
    echo "start $t  $(date +%H:%M:%S)"
    "$SMR_BIN" \
        --bfile "$BFILE" \
        --gwas-summary "$GWAS" \
        --beqtl-summary "$BEQTL_DIR/$t.lite" \
        --out "$OUTDIR/$t" \
        --thread-num "$THREADS" \
        > "$OUTDIR/$t.log" 2>&1
    echo "done  $t  $(date +%H:%M:%S)  probes=$(($(wc -l < "$OUTDIR/$t.smr" 2>/dev/null || echo 1) - 1))"
}
export -f run_one
export SMR_BIN GWAS BEQTL_DIR BFILE OUTDIR THREADS

if [ "$#" -gt 0 ]; then
    printf '%s\n' "$@" | xargs -P "$PARALLEL" -I{} bash -c 'run_one "$@"' _ {}
else
    for f in "$BEQTL_DIR"/*.lite.besd; do basename "$f" .lite.besd; done \
        | xargs -P "$PARALLEL" -I{} bash -c 'run_one "$@"' _ {}
fi
echo "all done $(date +%H:%M:%S)"
