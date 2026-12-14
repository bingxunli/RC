#!/usr/bin/env bash
# Cross-trait LD score regression between remnant cholesterol and LDL cholesterol.
#
#   LDSC_DIR=/path/to/ldsc REF_DIR=/path/to/1000G bash src/14_ldsc_rg/run_rg.sh
#
# REF_DIR must contain eur_w_ld_chr/ (22 chromosomes) and w_hm3.snplist.
#
# RC is munged from the original RC.txt.gz, not from RC_fullSS_munged.tsv.gz:
# that older file has A1/A2 swapped relative to the Z sign and returns
# rg = -0.85, which is an artefact. See README.md.
#
# Expected output: rg = 0.865 (SE 0.021) on 1,169,260 HapMap3 variants.
set -euo pipefail

LDSC_DIR="${LDSC_DIR:-}"
REF_DIR="${REF_DIR:-}"
RC_RAW="${RC_RAW:-data source/RC.txt.gz}"
LDL_RAW="${LDL_RAW:-data source/without_UKB_LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz}"
OUT="${OUT:-output/ldsc_rg}"
PY="${PYTHON:-python}"

[[ -n "$LDSC_DIR" && -d "$LDSC_DIR" ]] || { echo "set LDSC_DIR to a clone of bulik/ldsc" >&2; exit 1; }
[[ -n "$REF_DIR" && -d "$REF_DIR" ]] || { echo "set REF_DIR to the directory holding eur_w_ld_chr/ and w_hm3.snplist" >&2; exit 1; }
[[ -f "$REF_DIR/w_hm3.snplist" ]] || { echo "missing $REF_DIR/w_hm3.snplist" >&2; exit 1; }
[[ -d "$REF_DIR/eur_w_ld_chr" ]] || { echo "missing $REF_DIR/eur_w_ld_chr" >&2; exit 1; }
[[ -f "$RC_RAW" ]] || { echo "missing RC sumstats: $RC_RAW" >&2; exit 1; }
[[ -f "$LDL_RAW" ]] || { echo "missing LDL sumstats: $LDL_RAW" >&2; exit 1; }

mkdir -p "$OUT"

# ---------------------------------------------------------------- 1. munge RC
# Column names come from RC.txt.gz itself: effect_allele carries the beta sign.
if [[ ! -f "$OUT/rc.sumstats.gz" ]]; then
  echo "== munging RC"
  "$PY" "$LDSC_DIR/munge_sumstats.py" \
    --sumstats "$RC_RAW" \
    --snp rsid --a1 effect_allele --a2 other_allele \
    --p pval --signed-sumstats beta,0 \
    --N-col N --frq eaf \
    --merge-alleles "$REF_DIR/w_hm3.snplist" \
    --out "$OUT/rc" \
    --chunksize 500000
else
  echo "== reusing $OUT/rc.sumstats.gz"
fi

# ---------------------------------------------------------------- 2. munge LDL
# GLGC 2021: ALT is the effect allele and POOLED_ALT_AF is its frequency.
if [[ ! -f "$OUT/ldl.sumstats.gz" ]]; then
  echo "== munging LDL-C"
  "$PY" "$LDSC_DIR/munge_sumstats.py" \
    --sumstats "$LDL_RAW" \
    --snp rsID --a1 ALT --a2 REF \
    --p pvalue --signed-sumstats EFFECT_SIZE,0 \
    --N-col N --frq POOLED_ALT_AF \
    --merge-alleles "$REF_DIR/w_hm3.snplist" \
    --out "$OUT/ldl" \
    --chunksize 500000
else
  echo "== reusing $OUT/ldl.sumstats.gz"
fi

# ---------------------------------------------------------------- 3. LDSC rg
echo "== cross-trait LD score regression RC vs LDL-C"
"$PY" "$LDSC_DIR/ldsc.py" \
  --rg "$OUT/rc.sumstats.gz,$OUT/ldl.sumstats.gz" \
  --ref-ld-chr "$REF_DIR/eur_w_ld_chr/" \
  --w-ld-chr  "$REF_DIR/eur_w_ld_chr/" \
  --out "$OUT/rc_vs_ldl"

echo
echo "summary line:"
grep -E "^Genetic Correlation|^Total Observed" "$OUT/rc_vs_ldl.log" || true
