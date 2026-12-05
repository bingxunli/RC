# =============================================================================
#  03_run_mvmr.R  --  Module 3: pan-system multivariable MR
#                     (direct effect of RC + direct effect of LDL-C)
# -----------------------------------------------------------------------------
#  Purpose
#    Read the outcome-side caches produced by 02, orient alleles to RC's effect
#    allele (palindromic sites resolved by allele frequency), and fit five
#    multivariable estimators per outcome:
#      MVMR-IVW random (primary) / MVMR-IVW fixed / MVMR-Egger
#      MVMR-weighted median / MVMR-robust IVW
#
#  Usage
#    Rscript scripts/03_run_mvmr.R [n_outcomes] [system_filter] [chunk] [n_chunks]
#
#    n_outcomes    model only the first N outcomes (smoke test; default all)
#    system_filter model only one system (e.g. circulatory; default all)
#    chunk/n_chunks parallel split: chunk number / total chunks (strided split)
#
#    Example: 6 workers over all 827 outcomes
#      for i in 1 2 3 4 5 6; do
#        Rscript scripts/03_run_mvmr.R "" "" $i 6 > logs/mvmr_$i.log 2>&1 &
#      done
#      wait
#
#  Output (into <WORK>/output/)
#    MVMR_primary[_partK].csv             primary results (824 outcomes x 2 exposures)
#    MVMR_sensitivity[_partK].csv         4 sensitivity estimators
#    MVMR_harmonisation_audit[_partK].csv per-outcome harmonisation audit
#
#  IMPORTANT
#    When run in chunks, the BH adjustment inside each chunk is meaningless
#    (the denominator is not the full set). 03b must be run afterwards to
#    recompute multiplicity on the merged data.
#
#  Dependencies
#    data.table, MendelianRandomization (>= 0.10.0), robustbase (optional,
#    needed only for the robust IVW estimator)
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(MendelianRandomization)
})

args <- commandArgs(trailingOnly = TRUE)
N_LIMIT    <- if (length(args) >= 1 && nzchar(args[1])) as.integer(args[1]) else NA_integer_
SYS_FILTER <- if (length(args) >= 2 && nzchar(args[2])) args[2] else NA_character_
CHUNK      <- if (length(args) >= 3 && nzchar(args[3])) as.integer(args[3]) else 1L
NCHUNKS    <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else 1L

.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
PROJ_ROOT <- normalizePath(file.path(dirname(.f), ".."), winslash = "/", mustWork = TRUE)
source(file.path(PROJ_ROOT, "config.R"))   # orient_to_a1 / slot_num / constants

# ---------------------------------------------------------------------------
# Flatten one MVMR fit into two rows (RC and LDL-C).
# Estimate / StdError / Pvalue are all length-2 vectors whose order follows the
# `exposure` argument passed to mr_mvinput.
# ---------------------------------------------------------------------------
extract_fit <- function(fit, method, n_iv) {
  if (is.null(fit)) return(NULL)
  est <- if ("Estimate" %in% slotNames(fit)) slot_num(fit, "Estimate") else NULL
  if (is.null(est) || length(est) < 2) return(NULL)
  se <- if ("StdError" %in% slotNames(fit)) slot_num(fit, "StdError") else
        if ("StdError.Est" %in% slotNames(fit)) slot_num(fit, "StdError.Est") else NULL
  pv <- if ("Pvalue" %in% slotNames(fit)) slot_num(fit, "Pvalue") else
        if ("Pvalue.Est" %in% slotNames(fit)) slot_num(fit, "Pvalue.Est") else NULL
  if (is.null(se) || length(se) < 2 || is.null(pv) || length(pv) < 2) return(NULL)
  est <- est[1:2]; se <- se[1:2]; pv <- pv[1:2]
  data.table(method = method, exposure = c("RC", "LDL-C"),
             estimate = est, se = se,
             OR = exp(est),
             OR_lcl95 = exp(est - qnorm(0.975) * se),
             OR_uci95 = exp(est + qnorm(0.975) * se),
             p = pv, n_iv = n_iv)
}

## --------------------------------- Input -----------------------------------
inst <- fread(INSTR_MVMR)
inst[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]

catalog <- fread(CATALOG)[eligible == TRUE]
if (!is.na(SYS_FILTER)) catalog <- catalog[system == SYS_FILTER]
setorder(catalog, system, phenocode)
if (!is.na(N_LIMIT)) catalog <- head(catalog, N_LIMIT)
# Strided split: every worker sees the same outcome ordering and an even load
if (NCHUNKS > 1L) catalog <- catalog[seq(CHUNK, .N, by = NCHUNKS)]
cat("Outcomes to model:", nrow(catalog), " instruments:", nrow(inst),
    " chunk:", CHUNK, "/", NCHUNKS, "\n")

## -------------------------------- Main loop --------------------------------
res_main  <- vector("list", nrow(catalog))
res_sens  <- vector("list", nrow(catalog))
res_audit <- vector("list", nrow(catalog))
t0 <- Sys.time()

for (i in seq_len(nrow(catalog))) {
  row <- catalog[i]
  pheno <- row$phenocode
  cache_file <- file.path(CACHE_MVMR, paste0(pheno, ".instr.tsv"))

  if (!file.exists(cache_file)) {
    res_audit[[i]] <- data.table(system = row$system, phenocode = pheno,
      n_candidate = NA_integer_, n_harmonized = 0L, n_palindromic = 0L,
      status = "cache missing")
    next
  }

  y <- tryCatch(fread(cache_file, showProgress = FALSE), error = function(e) NULL)
  if (is.null(y) || !nrow(y)) {
    res_audit[[i]] <- data.table(system = row$system, phenocode = pheno,
      n_candidate = 0L, n_harmonized = 0L, n_palindromic = 0L, status = "empty cache")
    next
  }

  setnames(y, c("rsid", "ref", "alt", "beta", "sebeta", "pval", "af_alt"),
           c("SNP", "y_ref", "y_alt", "beta_y_raw", "se_y", "p_y", "eaf_y_alt"),
           skip_absent = TRUE)
  y[, `:=`(SNP = as.character(SNP), y_ref = toupper(y_ref), y_alt = toupper(y_alt))]
  y <- y[SNP %chin% inst$SNP & is.finite(beta_y_raw) & is.finite(se_y) & se_y > 0 &
           is_acgt(y_ref) & is_acgt(y_alt) & y_ref != y_alt]
  if (!nrow(y)) {
    res_audit[[i]] <- data.table(system = row$system, phenocode = pheno,
      n_candidate = 0L, n_harmonized = 0L, n_palindromic = 0L, status = "no SNP match")
    next
  }

  d <- merge(inst, y, by = "SNP", allow.cartesian = TRUE)
  o <- orient_to_a1(d$A1, d$A2, d$y_ref, d$y_alt, d$beta_y_raw, d$eaf_y_alt, d$eaf_rc)
  d[, `:=`(beta_y = o$beta, eaf_y = o$eaf, allele_ok = o$valid,
           pal_outcome = o$palindromic)]
  d <- d[allele_ok & is.finite(eaf_y) & abs(eaf_y - eaf_rc) <= MAX_EAF_DIFF]
  n_cand <- uniqueN(d$SNP)

  # Keep one row per rsID: FinnGen emits duplicate records at multi-allelic
  # sites (e.g. rs7534572 appears as both C/G and C/T). Take the record whose
  # frequency is closest to the exposure.
  if (nrow(d)) {
    d[, eaf_gap := abs(eaf_y - eaf_rc)]
    setorder(d, SNP, eaf_gap)
    d <- unique(d, by = "SNP")
    setorder(d, p_for_clump)
  }
  n_h <- nrow(d)

  status <- "included"
  if (n_h < MIN_IV) {
    status <- paste0("<", MIN_IV, " harmonised variants")
  } else if (qr(as.matrix(d[, .(beta_rc, beta_ldl)]))$rank < 2L) {
    # A rank-deficient exposure matrix makes the MVMR system unsolvable:
    # the instrument sets of the two exposures are perfectly collinear.
    status <- "rank-deficient exposure matrix"
  } else {
    obj <- mr_mvinput(
      bx   = as.matrix(d[, .(beta_rc, beta_ldl)]),
      bxse = as.matrix(d[, .(se_rc, se_ldl)]),
      by   = d$beta_y, byse = d$se_y,
      exposure = c("RC", "LDL-C"), outcome = pheno,
      snps = d$SNP, effect_allele = d$A1, other_allele = d$A2)

    fits <- list()
    fits[["MVMR-IVW random"]] <- tryCatch(
      mr_mvivw(obj, model = "random", distribution = "normal"), error = function(e) NULL)
    fits[["MVMR-IVW fixed"]] <- tryCatch(
      mr_mvivw(obj, model = "fixed", distribution = "normal"), error = function(e) NULL)
    fits[["MVMR-Egger"]] <- tryCatch(
      mr_mvegger(obj, distribution = "normal"), error = function(e) NULL)
    fits[["MVMR-weighted median"]] <- tryCatch(
      mr_mvmedian(obj, iterations = WM_ITER, seed = SEED), error = function(e) NULL)
    fits[["MVMR-robust IVW"]] <- if (requireNamespace("robustbase", quietly = TRUE))
      tryCatch(mr_mvivw(obj, model = "random", robust = TRUE, distribution = "normal"),
               error = function(e) NULL) else NULL

    prim <- fits[["MVMR-IVW random"]]
    if (!is.null(prim)) {
      pm <- extract_fit(prim, "MVMR-IVW random", n_h)
      if (!is.null(pm)) {
        # Cochran Q and RSE are model-level statistics shared by both exposures;
        # they must not be split per exposure.
        pm[, `:=`(system = row$system, phenocode = pheno, phenotype = row$phenotype,
                  cases = row$cases, controls = row$controls,
                  Q = slot_num(prim, "Heter.Stat")[1],
                  Q_p = slot_num(prim, "Heter.Stat")[2],
                  RSE = slot_num(prim, "RSE"))]
        res_main[[i]] <- pm
      }
    }

    sens <- rbindlist(lapply(setdiff(names(fits), "MVMR-IVW random"), function(m) {
      sm <- extract_fit(fits[[m]], m, n_h)
      if (is.null(sm)) return(NULL)
      sm[, `:=`(system = row$system, phenocode = pheno)]
      if (m == "MVMR-Egger") {
        sm[, `:=`(egger_intercept = slot_num(fits[[m]], "Intercept")[1],
                  egger_intercept_se = slot_num(fits[[m]], "StdError.Int")[1],
                  egger_intercept_p = slot_num(fits[[m]], "Pvalue.Int")[1])]
      }
      sm
    }), fill = TRUE)
    if (nrow(sens)) res_sens[[i]] <- sens
  }

  res_audit[[i]] <- data.table(system = row$system, phenocode = pheno,
    n_candidate = n_cand, n_harmonized = n_h,
    n_palindromic = if (nrow(d)) sum(d$palindromic) else 0L, status = status)

  if (i %% 25 == 0) {
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("  [%d/%d] %s  elapsed %.1f min  eta %.1f min\n",
                i, nrow(catalog), pheno, el, el / i * (nrow(catalog) - i)))
    flush.console()
  }
}

## -------------------------------- Write out --------------------------------
primary     <- rbindlist(res_main,  fill = TRUE)
sensitivity <- rbindlist(res_sens,  fill = TRUE)
audit       <- rbindlist(res_audit, fill = TRUE)

suffix <- if (!is.na(SYS_FILTER)) paste0("_", SYS_FILTER) else
          if (!is.na(N_LIMIT)) paste0("_test", N_LIMIT) else ""
if (NCHUNKS > 1L) suffix <- paste0(suffix, "_part", CHUNK)

if (nrow(primary)) {
  # The BH columns here are placeholders; 03b recomputes them on the full set
  primary[, p_bh_system  := p.adjust(p, "BH"),         by = .(exposure, system)]
  primary[, p_bh_all     := p.adjust(p, "BH"),         by = exposure]
  primary[, p_bonf_system:= p.adjust(p, "bonferroni"), by = .(exposure, system)]
  fwrite(primary, file.path(OUT, paste0("MVMR_primary", suffix, ".csv")))
}
if (nrow(sensitivity)) {
  sensitivity[, p_bh_system := p.adjust(p, "BH"), by = .(method, exposure, system)]
  fwrite(sensitivity, file.path(OUT, paste0("MVMR_sensitivity", suffix, ".csv")))
}
fwrite(audit, file.path(OUT, paste0("MVMR_harmonisation_audit", suffix, ".csv")))

if (nrow(primary)) {
  cat("\n==== summary", suffix, "====\n")
  print(primary[, .(outcomes = uniqueN(phenocode),
                    nominal  = sum(p < 0.05, na.rm = TRUE),
                    bh_system= sum(p_bh_system < 0.05, na.rm = TRUE),
                    bh_all   = sum(p_bh_all < 0.05, na.rm = TRUE),
                    min_p    = signif(min(p, na.rm = TRUE), 3)),
                by = .(system, exposure)][order(system, exposure)])
}
cat("\nDone:", format(Sys.time()), "\n")
