# =============================================================================
#  07_run_uvmr.R  --  Module 7: pan-system univariable MR
#                     (RC total effect, NOT adjusted for LDL-C)
# -----------------------------------------------------------------------------
#  Purpose
#    This is the "total effect" layer, i.e. what the earlier FinnGen R12 PheWAS
#    was trying to estimate. It uses the 126 RC-specific instruments (121 usable
#    per outcome) and fits five estimators per outcome:
#      IVW-random (primary) / IVW-fixed / MR-Egger / weighted median / ConMix
#
#    The instrument set differs from the multivariable layer in 03: univariable
#    MR needs variants associated with the exposure, multivariable MR needs the
#    union of variants associated with either exposure. The two layers are
#    reported side by side.
#
#  Usage
#    Rscript scripts/07_run_uvmr.R [chunk] [n_chunks]
#
#    Example: 6 parallel workers
#      for i in 1 2 3 4 5 6; do
#        Rscript scripts/07_run_uvmr.R $i 6 > logs/uvmr_$i.log 2>&1 &
#      done
#      wait
#
#  Input
#    output/rc_instruments/rc_instruments.csv      (produced by 01a)
#    output/uvmr_cache_126/<phenocode>.instr.tsv   (02 with the 126-site list)
#
#  Output
#    output/UVMR_results[_partK].csv   5 estimators x 824 outcomes
#    output/UVMR_audit[_partK].csv     per-outcome harmonisation audit
#
#  Two MendelianRandomization 0.10.0 pitfalls, both handled below
#    1. There is no mr_weighted_median; the weighted median is mr_median.
#    2. MRConMix has no StdError slot, so the SE must be back-calculated from
#       CILower/CIUpper.
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(MendelianRandomization)
})

args <- commandArgs(trailingOnly = TRUE)
CHUNK   <- if (length(args) >= 1 && nzchar(args[1])) as.integer(args[1]) else 1L
NCHUNKS <- if (length(args) >= 2 && nzchar(args[2])) as.integer(args[2]) else 1L

.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
PROJ_ROOT <- normalizePath(file.path(dirname(.f), ".."), winslash = "/", mustWork = TRUE)
source(file.path(PROJ_ROOT, "config.R"))   # orient_to_a1 / slot_num / constants

# ---------------------------------------------------------------------------
# One fit -> one row. Inconsistent slot lengths are the core difficulty here:
# ConMix's CILower/CIUpper may be vectors, and a failed fit can leave a
# multi-element Estimate. So g() always takes the first finite value, and the
# CI vector is collapsed to a range before the SE is back-calculated.
# ---------------------------------------------------------------------------
one_fit <- function(obj, method) {
  fit <- tryCatch(switch(method,
    "IVW-random" = mr_ivw(obj, model = "random", distribution = "normal"),
    "IVW-fixed"  = mr_ivw(obj, model = "fixed",  distribution = "normal"),
    "Egger"      = mr_egger(obj, distribution = "normal"),
    "WM"         = mr_median(obj, iterations = WM_ITER, seed = SEED),
    "ConMix"     = mr_conmix(obj),
    NULL), error = function(e) NULL)
  if (is.null(fit)) return(NULL)

  g <- function(nm) {
    if (!nm %in% slotNames(fit)) return(NA_real_)
    v <- tryCatch(as.numeric(slot(fit, nm)), error = function(e) NA_real_)
    if (!length(v) || !any(is.finite(v))) NA_real_ else v[which(is.finite(v))[1]]
  }

  est <- g("Estimate")
  se  <- if ("StdError" %in% slotNames(fit)) g("StdError") else
         if ("StdError.Est" %in% slotNames(fit)) g("StdError.Est") else
         if (all(c("CILower", "CIUpper") %in% slotNames(fit))) {
           lo <- tryCatch(as.numeric(slot(fit, "CILower")), error = function(e) NA_real_)
           hi <- tryCatch(as.numeric(slot(fit, "CIUpper")), error = function(e) NA_real_)
           lo <- suppressWarnings(min(lo, na.rm = TRUE))
           hi <- suppressWarnings(max(hi, na.rm = TRUE))
           if (is.finite(lo) && is.finite(hi)) (hi - lo) / (2 * qnorm(0.975)) else NA_real_
         } else NA_real_
  pv  <- if ("Pvalue" %in% slotNames(fit)) g("Pvalue") else
         if ("Pvalue.Est" %in% slotNames(fit)) g("Pvalue.Est") else NA_real_

  if (!is.finite(est) || !is.finite(se) || !is.finite(pv)) return(NULL)

  data.table(method = method, estimate = est, se = se,
             OR = exp(est),
             OR_lcl95 = exp(est - qnorm(0.975) * se),
             OR_uci95 = exp(est + qnorm(0.975) * se),
             p = pv,
             Q   = if ("Heter.Stat" %in% slotNames(fit)) slot_num(fit, "Heter.Stat")[1] else NA_real_,
             Q_p = if ("Heter.Stat" %in% slotNames(fit)) slot_num(fit, "Heter.Stat")[2] else NA_real_,
             egger_intercept   = if ("Intercept"  %in% slotNames(fit)) slot_num(fit, "Intercept")  else NA_real_,
             egger_intercept_p = if ("Pvalue.Int" %in% slotNames(fit)) slot_num(fit, "Pvalue.Int") else NA_real_)
}

## --------------------------------- Input -----------------------------------
inst <- fread(RC_INSTR_FILE)
setnames(inst,
         c("SNP", "CHR", "BP", "A1", "A2", "eaf", "N", "beta", "se", "p", "F_stat"),
         c("SNP", "CHR", "BP", "A1", "A2", "eaf_rc", "n_rc", "beta_rc", "se_rc", "p_rc", "F_stat"),
         skip_absent = TRUE)
inst[, `:=`(A1 = toupper(A1), A2 = toupper(A2), SNP = as.character(SNP))]
inst[, F_stat := (beta_rc / se_rc)^2]

catalog <- fread(CATALOG)[eligible == TRUE]
catalog <- catalog[!phenocode %chin% ANCILLARY]
setorder(catalog, system, phenocode)
if (NCHUNKS > 1L) catalog <- catalog[seq(CHUNK, .N, by = NCHUNKS)]
cat("Outcomes:", nrow(catalog), " RC instruments:", nrow(inst),
    " chunk:", CHUNK, "/", NCHUNKS, "\n")

## -------------------------------- Main loop --------------------------------
res <- list(); aud <- list(); t0 <- Sys.time()

for (i in seq_len(nrow(catalog))) {
  row <- catalog[i]
  f <- file.path(CACHE_UVMR, paste0(row$phenocode, ".instr.tsv"))
  if (!file.exists(f)) {
    aud[[i]] <- data.table(system = row$system, phenocode = row$phenocode,
                           n_harmonized = 0L, status = "cache missing"); next
  }
  y <- tryCatch(fread(f, showProgress = FALSE), error = function(e) NULL)
  if (is.null(y) || !nrow(y)) {
    aud[[i]] <- data.table(system = row$system, phenocode = row$phenocode,
                           n_harmonized = 0L, status = "empty cache"); next
  }

  setnames(y, c("rsid", "ref", "alt", "beta", "sebeta", "pval", "af_alt"),
           c("SNP", "y_ref", "y_alt", "beta_y_raw", "se_y", "p_y", "eaf_y_alt"),
           skip_absent = TRUE)
  y[, `:=`(SNP = as.character(SNP), y_ref = toupper(y_ref), y_alt = toupper(y_alt))]
  y <- y[SNP %chin% inst$SNP & is.finite(beta_y_raw) & is.finite(se_y) & se_y > 0 &
           is_acgt(y_ref) & is_acgt(y_alt) & y_ref != y_alt]
  if (!nrow(y)) {
    aud[[i]] <- data.table(system = row$system, phenocode = row$phenocode,
                           n_harmonized = 0L, status = "no SNP match"); next
  }

  d <- merge(inst, y, by = "SNP", allow.cartesian = TRUE)
  o <- orient_to_a1(d$A1, d$A2, d$y_ref, d$y_alt, d$beta_y_raw, d$eaf_y_alt, d$eaf_rc)
  d[, `:=`(beta_y = o$beta, eaf_y = o$eaf, ok = o$valid)]
  d <- d[ok & is.finite(eaf_y) & abs(eaf_y - eaf_rc) <= MAX_EAF_DIFF]
  if (nrow(d)) {
    d[, gap := abs(eaf_y - eaf_rc)]
    setorder(d, SNP, gap)
    d <- unique(d, by = "SNP")
  }
  n_h <- nrow(d)
  status <- if (n_h < MIN_IV) paste0("<", MIN_IV, " variants") else "included"

  if (n_h >= MIN_IV) {
    obj <- mr_input(bx = d$beta_rc, bxse = d$se_rc,
                    by = d$beta_y, byse = d$se_y,
                    exposure = "RC", outcome = row$phenocode, snps = d$SNP)
    for (m in c("IVW-random", "IVW-fixed", "Egger", "WM", "ConMix")) {
      r <- one_fit(obj, m)
      if (is.null(r)) next
      r[, `:=`(system = row$system, phenocode = row$phenocode,
               phenotype = row$phenotype, cases = row$cases, n_iv = n_h)]
      res[[length(res) + 1L]] <- r
    }
  }

  aud[[i]] <- data.table(system = row$system, phenocode = row$phenocode,
                         n_harmonized = n_h, status = status)
  if (i %% 100 == 0) {
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("  [%d/%d] elapsed %.1f min eta %.1f min\n", i, nrow(catalog), el,
                el / i * (nrow(catalog) - i)))
    flush.console()
  }
}

## -------------------------------- Write out --------------------------------
r <- rbindlist(res, fill = TRUE)
a <- rbindlist(aud, fill = TRUE)
suffix <- if (NCHUNKS > 1L) paste0("_part", CHUNK) else ""
fwrite(r, file.path(OUT, paste0("UVMR_results", suffix, ".csv")))
fwrite(a, file.path(OUT, paste0("UVMR_audit",   suffix, ".csv")))
cat("Fits:", nrow(r), " outcomes:", uniqueN(r$phenocode), "\n")
