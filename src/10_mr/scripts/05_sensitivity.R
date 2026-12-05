# =============================================================================
#  05_sensitivity.R  --  Module 5: sensitivity analyses
#                        (leave-one-out / RC-specific subset / directional
#                         pleiotropy)
# -----------------------------------------------------------------------------
#  5a Leave-one-out, restricted to the 20 outcomes with the strongest RC effect
#     plus every outcome with P < 0.005. A full LOO over 249 sites x 824
#     outcomes is not computationally feasible (roughly 200,000 MVMR fits).
#  5b RC-specific subset: the 18 sites that are significant for RC but not for
#     LDL-C, fitted univariably. This is the only subset that separates RC from
#     LDL-C genetically, but it is not clean (see the note in 06).
#  5c Directional pleiotropy: summarise the MVMR-Egger intercepts.
#
#  Input
#    output/instruments_MVMR.csv, MVMR_primary.csv, MVMR_sensitivity.csv
#    output/uvmr_cache/<phenocode>.instr.tsv   (249-site cache)
#
#  Output
#    output/sensitivity_leave_one_out.csv
#    output/sensitivity_RConly_IVW.csv
#
#  Run
#    Rscript scripts/05_sensitivity.R
#    Takes roughly 20-40 minutes depending on the CPU.
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(MendelianRandomization)
})

.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
PROJ_ROOT <- normalizePath(file.path(dirname(.f), ".."), winslash = "/", mustWork = TRUE)
source(file.path(PROJ_ROOT, "config.R"))   # orient_to_a1 / constants

# ---------------------------------------------------------------------------
# Read one outcome's cache and orient it to RC's effect allele.
# ---------------------------------------------------------------------------
harmonise <- function(pheno, inst) {
  f <- file.path(CACHE_MVMR, paste0(pheno, ".instr.tsv"))
  if (!file.exists(f)) return(NULL)
  y <- fread(f, showProgress = FALSE)
  setnames(y, c("rsid", "ref", "alt", "beta", "sebeta", "pval", "af_alt"),
           c("SNP", "y_ref", "y_alt", "beta_y_raw", "se_y", "p_y", "eaf_y_alt"))
  y[, `:=`(SNP = as.character(SNP), y_ref = toupper(y_ref), y_alt = toupper(y_alt))]
  y <- y[SNP %chin% inst$SNP & is.finite(beta_y_raw) & is.finite(se_y) & se_y > 0 &
           is_acgt(y_ref) & is_acgt(y_alt) & y_ref != y_alt]
  if (!nrow(y)) return(NULL)
  d <- merge(inst, y, by = "SNP", allow.cartesian = TRUE)
  o <- orient_to_a1(d$A1, d$A2, d$y_ref, d$y_alt, d$beta_y_raw, d$eaf_y_alt, d$eaf_rc)
  d[, `:=`(beta_y = o$beta, eaf_y = o$eaf, ok = o$valid)]
  d <- d[ok & abs(eaf_y - eaf_rc) <= MAX_EAF_DIFF]
  if (!nrow(d)) return(NULL)
  d[, gap := abs(eaf_y - eaf_rc)]
  setorder(d, SNP, gap)
  d <- unique(d, by = "SNP")
  d
}

mvmr <- function(d) {
  obj <- mr_mvinput(bx = as.matrix(d[, .(beta_rc, beta_ldl)]),
                    bxse = as.matrix(d[, .(se_rc, se_ldl)]),
                    by = d$beta_y, byse = d$se_y,
                    exposure = c("RC", "LDL-C"), outcome = "y",
                    snps = d$SNP, effect_allele = d$A1, other_allele = d$A2)
  tryCatch(mr_mvivw(obj, model = "random", distribution = "normal"),
           error = function(e) NULL)
}

inst_all <- fread(INSTR_MVMR)
prim <- fread(file.path(OUT, "MVMR_primary.csv"))
sens <- fread(file.path(OUT, "MVMR_sensitivity.csv"))

## --------------------------------- 5a LOO ----------------------------------
target <- prim[exposure == "RC"][order(p)]
target <- unique(rbind(target[p < 0.005], head(target, 20)), by = "phenocode")
cat("Outcomes entering leave-one-out:", nrow(target), "\n")

loo_rows <- list()
for (i in seq_len(nrow(target))) {
  ph <- target$phenocode[i]
  d <- harmonise(ph, inst_all)
  if (is.null(d) || nrow(d) < MIN_IV) next
  base <- mvmr(d)
  if (is.null(base)) next
  b0 <- as.numeric(base@Estimate)[1]
  est <- vapply(seq_len(nrow(d)), function(j) {
    dd <- d[-j]
    if (nrow(dd) < MIN_IV || qr(as.matrix(dd[, .(beta_rc, beta_ldl)]))$rank < 2L)
      return(NA_real_)
    f <- mvmr(dd)
    if (is.null(f)) NA_real_ else as.numeric(f@Estimate)[1]
  }, numeric(1))
  loo_rows[[ph]] <- data.table(phenocode = ph, system = target$system[i],
    rc_estimate = b0,
    loo_min = min(est, na.rm = TRUE), loo_max = max(est, na.rm = TRUE),
    loo_direction_flip = any(sign(est[is.finite(est)]) != sign(b0)),
    loo_p05_any = FALSE, n_loo = sum(is.finite(est)))
  cat(sprintf("  %-28s beta=%+.4f  LOO [%+.4f, %+.4f]  flip=%s\n", ph, b0,
              min(est, na.rm = TRUE), max(est, na.rm = TRUE),
              loo_rows[[ph]]$loo_direction_flip))
}
loo <- rbindlist(loo_rows, fill = TRUE)
if (nrow(loo)) fwrite(loo, file.path(OUT, "sensitivity_leave_one_out.csv"))

## --------------------- 5b RC-specific instrument subset --------------------
rc_only <- inst_all[gws_rc == TRUE & gws_ldl == FALSE]
cat("\nRC-specific instruments (RC P<5e-8, LDL-C P>=5e-8):", nrow(rc_only), "\n")
cat("  median F (RC) among them:", round(median((rc_only$beta_rc / rc_only$se_rc)^2), 1), "\n")

if (nrow(rc_only) >= 5) {
  cat("  fitting univariable models on this subset ...\n")
  out <- list()
  rcprim <- prim[exposure == "RC"]
  for (i in seq_len(nrow(rcprim))) {
    ph <- rcprim$phenocode[i]
    d <- harmonise(ph, rc_only)
    if (is.null(d) || nrow(d) < 5) next
    obj <- mr_input(bx = d$beta_rc, bxse = d$se_rc, by = d$beta_y, byse = d$se_y,
                    exposure = "RC", outcome = ph, snps = d$SNP)
    f <- tryCatch(mr_ivw(obj, model = "random", distribution = "normal"),
                  error = function(e) NULL)
    if (is.null(f)) next
    out[[ph]] <- data.table(phenocode = ph, system = rcprim[phenocode == ph, system][1],
                            n_iv = nrow(d),
                            estimate = as.numeric(f@Estimate),
                            se = as.numeric(f@StdError),
                            p = as.numeric(f@Pvalue))
  }
  rco <- rbindlist(out, fill = TRUE)
  if (nrow(rco)) {
    rco[, p_bh := p.adjust(p, "BH")]
    fwrite(rco, file.path(OUT, "sensitivity_RConly_IVW.csv"))
    cat("  RC-only-IVW: nominal", rco[p < 0.05, .N], "/", nrow(rco),
        " BH", rco[p_bh < 0.05, .N], "\n")
    cmp <- merge(rco[, .(phenocode, rc_only_est = estimate, rc_only_p = p)],
                 prim[exposure == "RC", .(phenocode, full_est = estimate, full_p = p)],
                 by = "phenocode")
    if (nrow(cmp)) {
      cat("  correlation with full-set RC estimate:",
          round(cor(cmp$rc_only_est, cmp$full_est, use = "complete.obs"), 3), "\n")
      # sign() is legitimate here because these are log-OR estimates, which can
      # be negative. Do NOT apply this pattern to ORs (see verify/22).
      cat("  sign agreement:",
          sprintf("%.1f%%", 100 * mean(sign(cmp$rc_only_est) == sign(cmp$full_est),
                                       na.rm = TRUE)), "\n")
    }
  }
}

## --------------------- 5c Directional pleiotropy summary -------------------
eg <- sens[method == "MVMR-Egger" & exposure == "RC" & !is.na(egger_intercept_p)]
cat("\nMVMR-Egger intercept (RC equation): P<0.05 in", eg[egger_intercept_p < 0.05, .N],
    "of", nrow(eg), "outcomes\n")
print(eg[egger_intercept_p < 0.05,
         .(system, phenocode, egger_intercept, egger_intercept_p)][order(egger_intercept_p)][1:min(15, .N)])
cat("\nDone:", format(Sys.time()), "\n")
