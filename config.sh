#!/usr/bin/env bash
# =============================================================================
# config.sh -- single source of truth for paths and tool locations.
#
# Usage:
#   source config.sh
#
# Everything below can be overridden from the environment before sourcing this
# file, e.g.
#   RC_ROOT=/path/to/repo RC_FINNGEN_ROOT=/data/finngen bash run_all.sh
# =============================================================================

# Repo root. Defaults to the directory containing this file's parent.
RC_ROOT="${RC_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
export RC_ROOT

# Input data. Download these once with src/00_download/download_gwas.sh.
DATA_DIR="${DATA_DIR:-$RC_ROOT/data}"
FINNGEN_ROOT="${RC_FINNGEN_ROOT:-$DATA_DIR/finngen}"
LD_REF_PREFIX="${RC_LD_REF:-$DATA_DIR/1kgv3/EUR}"
export DATA_DIR FINNGEN_ROOT LD_REF_PREFIX

# Core exposure files.
RC_EXPOSURE="${RC_EXPOSURE:-$DATA_DIR/rc_with_rsid2.tsv}"
LDL_FILE="${RC_LDL:-$DATA_DIR/LDL_withoutUKB.meta.gz}"
export RC_EXPOSURE LDL_FILE

# Tool binaries. Put them on PATH or set the variables explicitly.
METAL_BIN="${METAL_BIN:-metal}"
PLINK_BIN="${RC_PLINK:-plink}"
MAGMA_BIN="${MAGMA_BIN:-magma}"
SMR_BIN="${SMR_BIN:-smr}"
export METAL_BIN PLINK_BIN MAGMA_BIN SMR_BIN

# WSL-side annotation and PoPS inputs, when running from Windows.
RC_WSL_ROOT="${RC_WSL_ROOT:-/home/bingxun_li}"
ANNOT_DIR="${ANNOT_DIR:-$RC_WSL_ROOT/FLAMES/Annotation_data}"
POPS_FEAT_DIR="${POPS_FEAT_DIR:-$RC_WSL_ROOT/pops/pops_features_full_FUMA_compatible}"
POPS_RESULTS="${POPS_RESULTS:-$RC_WSL_ROOT/pops/results}"
export RC_WSL_ROOT ANNOT_DIR POPS_FEAT_DIR POPS_RESULTS

# Derived-output roots used by the Python/R stages.
FINEMAP_DIR="${FINEMAP_DIR:-$RC_ROOT/results/finemap}"
FLAMES_DIR="${FLAMES_DIR:-$RC_ROOT/results/flames}"
MR_DIR="${MR_DIR:-$RC_ROOT/results/mr}"
FIG_DIR="${FIG_DIR:-$RC_ROOT/results/figures}"
export FINEMAP_DIR FLAMES_DIR MR_DIR FIG_DIR

mkdir -p "$DATA_DIR" "$FINEMAP_DIR" "$FLAMES_DIR" "$MR_DIR" "$FIG_DIR"

log() { printf '\n[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
export -f log
