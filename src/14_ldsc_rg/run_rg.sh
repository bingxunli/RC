#!/usr/bin/env bash
# Cross-trait LD score regression between remnant cholesterol and LDL cholesterol.
#
# This step is OPTIONAL and is not wired into run_all.sh: it needs two reference
# files that are not redistributable here.
#
#   1. eur_w_ld_chr.tar.bz2   (~300 MB, 1000G EUR LD scores, HapMap3 SNPs)
#   2. w_hm3.snplist          (~30 MB, HapMap3 SNP list used by munge_sumstats)
#
# Both come from the ldsc distribution. Set LDSC_DIR to a clone of
# https://github.com/bulik/ldsc and REF_DIR to the directory holding the two
# files above, then run:
#
#   LDSC_DIR=/path/to/ldsc REF_DIR=/path/to/ref bash src/14_ldsc_rg/run_rg.sh
#
# Expected output: one line of rg (genetic correlation), its SE, and a
# likelihood-ratio test against rg = 0. Reported in the paper only if the
# estimate is stable; see docs/NUMBERS.md.
set -euo pipefail

LDSC_DIR="${LDSC_DIR:-}"
REF_DIR="${REF_DIR:-}"
RC_MUNGED="${RC_MUNGED:-data source/RC_fullSS_munged.tsv.gz}"
LDL_RAW="${LDL_RAW:-data source/without_UKB_LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz}"
OUT="${OUT:-output/ldsc_rg}"
PY="${PYTHON:-python}"

[[ -n "$LDSC_DIR" && -d "$LDSC_DIR" ]] || { echo "set LDSC_DIR to a clone of bulik/ldsc" >&2; exit 1; }
[[ -n "$REF_DIR" && -d "$REF_DIR" ]] || { echo "set REF_DIR to the directory holding eur_w_ld_chr/ and w_hm3.snplist" >&2; exit 1; }
[[ -f "$REF_DIR/w_hm3.snplist" ]] || { echo "missing $REF_DIR/w_hm3.snplist" >&2; exit 1; }
[[ -d "$REF_DIR/eur_w_ld_chr" ]] || { echo "missing $REF_DIR/eur_w_ld_chr" >&2; exit 1; }
[[ -f "$RC_MUNGED" ]] || { echo "missing munged RC sumstats: $RC_MUNGED" >&2; exit 1; }
[[ -f "$LDL_RAW" ]] || { echo "missing LDL sumstats: $LDL_RAW" >&2; exit 1; }

mkdir -p "$OUT"

# ---------------------------------------------------------------- 1. munge LDL
# The GLGC 2021 release is already on the GRCh37 / hg19 build and reports
# ALT as the effect allele, so munge_sumstats is run with --a1-inc off.
if [[ ! -f "$OUT/ldl.sumstats.gz" ]]; then
  echo "== munging LDL-C"
  "$PY" "$LDSC_DIR/munge_sumstats.py" \
    --sumstats "$LDL_RAW" \
    --snp SNP --a1 ALT --a2 REF --p P --signed-sumstats BETA,0 \
    --N-col N --frq AF --info INFO \
    --merge-alleles "$REF_DIR/w_hm3.snplist" \
    --out "$OUT/ldl" \
    --chunksize 500000
else
  echo "== reusing $OUT/ldl.sumstats.gz"
fi

# ---------------------------------------------------------------- 2. LDSC rg
echo "== cross-trait LD score regression RC vs LDL-C"
"$PY" "$LDSC_DIR/ldsc.py" \
  --rg "$RC_MUNGED","$OUT/ldl.sumstats.gz" \
  --ref-ld-chr "$REF_DIR/eur_w_ld_chr/" \
  --w-ld-chr  "$REF_DIR/eur_w_ld_chr/" \
  --out "$OUT/rc_vs_ldl"

echo
echo "done. summary line:"
grep -E "^Genetic Correlation|^Total Observed scale h2|^Lambda GC" "$OUT/rc_vs_ldl.log" || true
