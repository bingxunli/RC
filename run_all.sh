#!/usr/bin/env bash
# =============================================================================
# End-to-end driver for the RC GWAS / MR study.
#
# Usage:
#   bash run_all.sh                 # all stages
#   STAGE=mr bash run_all.sh        # one stage only
#
# External tools and large reference datasets are not bundled. Run
#   bash env/check_env.sh
# first; it tells you exactly what is missing.
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"

S() { [ -z "${STAGE:-}" ] || [ "$STAGE" = "$1" ]; }

if S check; then
  log "checking environment"
  bash "$HERE/env/check_env.sh"
fi

if S download; then
  log "downloading input GWAS"
  bash "$HERE/src/00_download/download_gwas.sh"
fi

if S meta; then
  log "harmonising cohorts and running METAL"
  Rscript "$HERE/src/01_meta/harmonise.R"
  "$METAL_BIN" "$HERE/src/01_meta/metal_rc.txt" \
    < "$DATA_DIR/rc_cohort1.txt" > "$DATA_DIR/METAANALYSIS1.TBL"
  "$METAL_BIN" "$HERE/src/01_meta/metal_rc.txt" \
    < "$DATA_DIR/rc_cohort2.txt" > "$DATA_DIR/METAANALYSIS2.TBL"
  python3 "$HERE/src/01_meta/derive_betase.py"
fi

if S loci; then
  log "clumping leads and flagging candidate loci"
  Rscript "$HERE/src/02_loci/clump_leads.R"
fi

if S annot; then
  log "preparing annotation inputs"
  bash "$HERE/src/03_annot/annotate.sh"
fi

if S magma; then
  log "running MAGMA"
  bash "$HERE/src/04_magma/magma.sh"
fi

if S finemap; then
  log "fine-mapping 127 loci"
  Rscript "$HERE/src/05_finemap/finemap.R"
  python3 "$HERE/src/05_finemap/build_cred1.py"
  python3 "$HERE/src/05_finemap/precompute_vep.py"
  python3 "$HERE/src/05_finemap/precompute_cadd.py"
fi

if S pops; then
  log "running PoPS"
  bash "$HERE/src/06_pops/run_pops.sh"
fi

if S flames; then
  log "running FLAMES"
  python3 "$HERE/src/07_flames/run_flames_annotate.py" \
    "$FINEMAP_DIR/indexfile_v2.txt" "$FLAMES_DIR/annots"
  python3 "$HERE/src/07_flames/merge_annots_250kb.py" \
    "$FLAMES_DIR/annots" "$FLAMES_DIR/annots_merged"
  python3 "$HERE/src/07_flames/run_flames_scoring.py" \
    "$FLAMES_DIR/annots_merged" "$FLAMES_DIR" "FLAMES_scores"
  python3 "$HERE/src/07_flames/summarize_flames.py" \
    "$FLAMES_DIR/FLAMES_scores.pred" "$FLAMES_DIR/annots_merged" \
    "$FLAMES_DIR/FLAMES_v2"
  python3 "$HERE/src/07_flames/four_evidence.py" \
    "$HERE/results/magma/magma.genes.out" \
    "$POPS_RESULTS/my_trait_v2.preds" \
    "$FLAMES_DIR/FLAMES_scores.pred" \
    "$HERE/results/smr/genes_by_tissue.tsv" \
    "$FLAMES_DIR/four_evidence"
fi

if S smr; then
  log "running SMR/HEIDI and coloc"
  bash "$HERE/src/08_smr/run_smr.sh"
  Rscript "$HERE/src/08_smr/run_coloc.R"
fi

if S webcsea; then
  log "preparing WebCSEA"
  Rscript "$HERE/src/09_webcsea/run_webcsea.R"
fi

if S mr; then
  log "running phenome-wide UVMR and MVMR"
  cd "$HERE/src/10_mr"
  for f in scripts/00_outcome_catalog.R scripts/01a_rc_instruments.R \
           scripts/01b_build_instruments_mvmr.R; do Rscript "$f"; done
  bash scripts/02_extract_instruments.sh
  for f in scripts/03_run_mvmr.R scripts/03b_merge_parts.R scripts/04_report.R \
           scripts/05_sensitivity.R scripts/07_run_uvmr.R scripts/08_uvmr_summary.R \
           scripts/09_manuscript_numbers.R; do Rscript "$f"; done
fi

if S cause; then
  log "running CAUSE"
  Rscript "$HERE/src/11_cause/cause_fit.R"
  Rscript "$HERE/src/11_cause/cause_endpoints.R"
fi

if S calibration; then
  log "running Deming calibration"
  Rscript "$HERE/src/12_calibration/deming.R"
fi

if S figures; then
  log "rendering figures"
  for f in "$HERE"/src/13_figures/make_figS*.py; do python3 "$f"; done
fi

log "requested stages complete"
