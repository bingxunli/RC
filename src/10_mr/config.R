# =============================================================================
#  config.R  --  single source of truth for every path, constant and helper
# -----------------------------------------------------------------------------
#  Every R script in this package sources this file. Never hard-code a path
#  inside a script; change it here instead.
#
#  Defaults reproduce the exact paths used for the 2026-10 production run.
#  If the data move, edit sections 1 and 2 only.
# =============================================================================

## ---- 0. Project root (auto-detected; normally no need to touch) -------------
.script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) && nzchar(f[1])) normalizePath(dirname(f[1]), winslash = "/", mustWork = FALSE)
  else normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}
PROJ_ROOT <- Sys.getenv("RC_PIPE_ROOT", unset = "")
if (!nzchar(PROJ_ROOT)) {
  d <- .script_dir()
  # Scripts live in a sub-directory, so the package root is one level up;
  # if config.R itself is already beside the script, this is the root.
  PROJ_ROOT <- if (file.exists(file.path(d, "config.R"))) d else dirname(d)
}
PROJ_ROOT <- normalizePath(PROJ_ROOT, winslash = "/", mustWork = FALSE)

## ---- 1. Working directory and output ---------------------------------------
WORK <- Sys.getenv("RC_WORK", unset = PROJ_ROOT)
OUT  <- file.path(WORK, "output")
FIG  <- file.path(OUT, "figures")
LOGD <- file.path(WORK, "logs")
for (.d in c(OUT, FIG, LOGD)) dir.create(.d, showWarnings = FALSE, recursive = TRUE)

## ---- 2. Input data ---------------------------------------------------------
# FinnGen R13: one sub-directory per disease system, each holding
# finngen_R13_<phenocode>.gz
FINNGEN_ROOT <- Sys.getenv("RC_FINNGEN_ROOT",
                           unset = file.path(PROJ_ROOT, "data", "finngen"))
MANIFEST     <- file.path(FINNGEN_ROOT, "finngen_R13_manifest.tsv.txt")

# Exposure 1: remnant cholesterol (Nightingale NMR; Zoodsma/UKB 434,646
# + Karjalainen 136,016 = 570,662)
#
# NOTE (corrected 2026-11-09): BOTH RC.txt and RC_fixed_beta.txt now carry the
# STANDARD back-calculation SE = 1/sqrt(2*f*(1-f)*(N+Z^2)).  An earlier RC.R
# version had an extra f inside the square root, inflating beta and SE by
# 1/sqrt(f) while leaving Z = beta/SE unchanged (so P/clumping/F were fine but
# Wald ratios and IVW weights were biased).  The 2026-10-25 partial repair
# filtered on N == 570662, but N here is a per-variant METAL weight, so it left
# 3,460,480 rows of RC_fixed_beta.txt uncorrected.  All four exposure artefacts
# (RC.txt, RC_fixed_beta.txt, RC.txt.gz, RC.zip) were rebuilt from
# RC_betaSE_corrected.txt; originals are in
# data source/_pre_betase_fix_2026-11-09/.  Scripts:
#   RC_GWAS_code/fix_rc_beta_complete.py
#   RC_GWAS_code/fix_instruments_betase_2026-11-09.py
RC_FILE <- Sys.getenv("RC_EXPOSURE", unset =
  file.path(PROJ_ROOT, "data", "rc_with_rsid2.tsv"))

# Exposure 2: LDL-C (GLGC 2021, European ancestry, UK Biobank excluded)
LDL_FILE <- Sys.getenv("RC_LDL", unset =
  file.path(PROJ_ROOT, "data", "LDL_withoutUKB.meta.gz"))

# LD reference panel (1000G EUR, PLINK bfile prefix; needs .bed/.bim/.fam)
LD_REF_PREFIX <- Sys.getenv("RC_LD_REF", unset =
  file.path(PROJ_ROOT, "data", "1kgv3", "EUR"))

# PLINK 1.9 binary. plinkbinr ships one; a system-wide plink works too.
PLINK_BIN <- Sys.getenv("RC_PLINK", unset = "plink")

# Manuscript (only used by the step2 modules)
MANUSCRIPT <- Sys.getenv("RC_MANUSCRIPT", unset =
  file.path(PROJ_ROOT, "..", "..", "MS00_Manuscript_RC_GWAS.docx"))

## ---- 3. Derived files ------------------------------------------------------
CATALOG       <- file.path(OUT, "outcome_catalog.csv")
OUTCOME_FILES <- file.path(OUT, "outcome_files.tsv")
INSTR_MVMR    <- file.path(OUT, "instruments_MVMR.csv")
INSTR_IDS     <- file.path(OUT, "instrument_ids.txt")
CACHE_MVMR    <- file.path(OUT, "uvmr_cache_mvmr_250")  # outcome-side rows, 250 sites
CACHE_UVMR    <- file.path(OUT, "uvmr_cache_127")   # outcome-side rows, 127 sites

# 126 RC-specific instruments, produced by 01a_rc_instruments.R
RC_INSTR_DIR  <- file.path(OUT, "rc_instruments")
RC_INSTR_FILE <- file.path(RC_INSTR_DIR, "rc_instruments.csv")
RC_INSTR_IDS  <- file.path(RC_INSTR_DIR, "rc_instrument_ids.txt")

## ---- 4. Analysis parameters (changing these changes the published numbers) --
SYSTEMS <- c("circulatory", "Endocrine", "behavior", "nervous", "eye", "ear",
             "respiratory", "digestive", "blood", "cancer")

# Display order for tables and figures (behavioural moved to the end)
SYSTEM_LEVELS <- c("circulatory", "Endocrine", "nervous", "eye", "ear",
                   "respiratory", "digestive", "blood", "cancer", "behavior")

SYSTEM_LABEL_EN <- c(circulatory = "Circulatory", Endocrine = "Endocrine/metabolic",
                     nervous = "Nervous", eye = "Eye", ear = "Ear",
                     respiratory = "Respiratory", digestive = "Digestive",
                     blood = "Blood/immune", cancer = "Neoplasm",
                     behavior = "Behavioural/psychiatric")

# If you want a report in another language, add a parallel label vector here
# (e.g. SYSTEM_LABEL_ZH) and use it in place of SYSTEM_LABEL_EN in
# 06_make_report.R. Non-ASCII labels must be written as literal UTF-8
# characters, never as \uXXXX escapes: under a non-UTF-8 C locale R does not
# resolve the escape and prints the raw code point (e.g. <U+5FAA>) instead of
# the character, which is exactly the mojibake this package was debugged for.

MIN_CASES        <- 500L      # outcome inclusion: minimum case count
P_THRESHOLD      <- 5e-8      # instrument significance threshold (two-sided)
CLUMP_KB         <- 10000     # clumping window, 10 Mb
CLUMP_R2         <- 0.001     # clumping r-squared threshold
MAX_EAF_DIFF     <- 0.20      # allele-frequency concordance, |delta EAF|
AMBIGUOUS_MARGIN <- 0.10      # palindrome strand margin below which we flag
MIN_IV           <- 10L       # minimum usable instruments per outcome
WM_ITER          <- 3000L     # weighted-median bootstrap replicates
SEED             <- 20261021L # random seed
RHO_GRID         <- c(0, 0.3, 0.5, 0.7)   # RC-LDL correlation grid for cond. F

# Medication / iatrogenic endpoints. These are consequences of treatment,
# not disease risk, and carry severe indication bias. Always excluded.
ANCILLARY <- c("RX_STATIN", "I9_E_DRONE", "HYPOTE_DRUGS")

## ---- 5. Shared helpers (used by 01a/01b/03/05/07; centralised here so the
##         implementations cannot drift apart between scripts) ----------------
# NOTE: the functions below use %chin%, so callers must library(data.table).
is_acgt <- function(x) !is.na(x) & grepl("^[ACGT]$", toupper(x))
is_palindromic <- function(a, b)
  paste0(toupper(a), toupper(b)) %chin% c("AT", "TA", "CG", "GC")
comp_base <- function(x) chartr("ACGT", "TGCA", toupper(x))

#' Orient a partner dataset (the other exposure, or the outcome) to A1.
#'
#' For palindromic sites (A/T, C/G) an allele swap and a strand flip are the
#' same transformation, so the four allele-matching branches collapse into two
#' candidate interpretations that differ only in sign. We break the tie with
#' allele frequency. The discrimination margin is |1 - 2*af_alt|, which becomes
#' unreliable as MAF approaches 0.5; such sites are flagged "ambiguous" but
#' are still retained, because dropping them would bias the instrument set.
#'
#' @param a1,a2    effect allele / other allele of the reference exposure
#' @param ref,alt  REF / ALT of the partner dataset
#' @param beta     effect size of ALT
#' @param eaf      frequency of ALT
#' @param ref_freq frequency of A1 in the reference exposure, used only to
#'                 break palindromic ties
#' @return list(beta, eaf, valid, palindromic, margin, tie_broken)
orient_to_a1 <- function(a1, a2, ref, alt, beta, eaf, ref_freq) {
  a1 <- toupper(a1); a2 <- toupper(a2)
  ref <- toupper(ref); alt <- toupper(alt)
  n <- length(a1)
  same <- (alt == a1 & ref == a2) | (comp_base(alt) == a1 & comp_base(ref) == a2)
  flip <- (ref == a1 & alt == a2) | (comp_base(ref) == a1 & comp_base(alt) == a2)
  b <- rep(NA_real_, n); f <- rep(NA_real_, n)
  i1 <- which(same & !flip); b[i1] <- beta[i1];  f[i1] <- eaf[i1]
  i2 <- which(flip & !same); b[i2] <- -beta[i2]; f[i2] <- 1 - eaf[i2]
  i3 <- which(same & flip)                      # palindromic: both branches hit
  if (length(i3)) {
    take_same <- abs(ref_freq[i3] - eaf[i3]) <= abs(ref_freq[i3] - (1 - eaf[i3]))
    b[i3] <- ifelse(take_same, beta[i3], -beta[i3])
    f[i3] <- ifelse(take_same, eaf[i3], 1 - eaf[i3])
  }
  pal <- is_palindromic(a1, a2)
  list(beta = b, eaf = f,
       valid = (same | flip) & is.finite(b) & is.finite(f),
       palindromic = pal,
       margin = ifelse(pal, abs(1 - 2 * eaf), NA_real_),
       tie_broken = same & flip)
}

#' Read an S4 slot and return the FULL numeric vector.
#'
#' The length may be 2 (the two exposures of an MVMR fit). A failed fit can
#' leave the slot NULL or non-numeric; everything is coerced to NA_real_.
#'
#' DO NOT "simplify" this to the first element. 03_run_mvmr.R relies on it to
#' obtain length-2 Estimate / StdError / Pvalue. Collapsing it to a scalar
#' silently nulls the entire multivariable result set. Use slot_first() where
#' a scalar is genuinely wanted.
slot_num <- function(obj, nm) {
  if (!nm %in% slotNames(obj)) return(NA_real_)
  v <- tryCatch(as.numeric(slot(obj, nm)), error = function(e) NA_real_)
  if (!length(v)) NA_real_ else v
}

#' Read an S4 slot and return the first finite value (scalar).
#'
#' Used by the univariable estimators: MRConMix can return vector
#' CILower/CIUpper, and a failed fit can leave a multi-element Estimate.
slot_first <- function(obj, nm) {
  v <- slot_num(obj, nm)
  if (!length(v) || !any(is.finite(v))) NA_real_ else v[which(is.finite(v))[1]]
}

message("[config] PROJ_ROOT = ", PROJ_ROOT)
message("[config] WORK      = ", WORK)
message("[config] FINNGEN   = ", FINNGEN_ROOT)
