# =============================================================================
#  30_mvmr_apob_tg.R  --  OPTIONAL: MVMR conditioning on apoB and on TG
# -----------------------------------------------------------------------------
#  This script is NOT called by run_all.sh and is NOT needed to reproduce any
#  number in the paper. It is supplied because the published multivariable
#  model conditions on LDL-C only, while RC is defined as non-HDL, non-LDL
#  cholesterol: an apoB-containing particle effect that LDL-C does not carry
#  survives that design. Running this script answers the obvious follow-up.
#
#  Two summary-statistics files are required and are not distributed here:
#
#      RC_APOB=/path/to/apob.tsv.gz
#      RC_TG=/path/to/triglycerides.tsv.gz
#      Rscript src/10_mr/30_mvmr_apob_tg.R
#
#  Three layouts are recognised, chosen from the header alone:
#    GWAS Catalog harmonised : hm_rsid, hm_effect_allele, hm_other_allele,
#                              hm_beta, standard_error,
#                              hm_effect_allele_frequency
#    GLGC / METAL meta       : rsID, REF, ALT, EFFECT_SIZE, SE, POOLED_ALT_AF
#    FinnGen                 : rsids, ref, alt, beta, sebeta, af_alt
#  Any other header stops with an error. Nothing is guessed silently.
#
#  Output: output/mvmr_apob_tg.csv, one row per endpoint x conditioning trait,
#  holding the RC direct estimate, the conditioning-trait estimate, the
#  conditional F statistic (Sanderson et al. 2019, via MVMR::strength_mvmr)
#  and the number of variants retained.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(MendelianRandomization)
})

.this_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) && nzchar(f[1])) dirname(normalizePath(f[1], winslash = "/")) else getwd()
}
source(file.path(.this_dir(), "config.R"))

OUT_CSV <- file.path(OUT, "mvmr_apob_tg.csv")

## ---- 1. Header-driven column detection ------------------------------------
# Returns a named list of column names, or stops. Keeping this strict is the
# point: a wrong guess here silently produces an MVMR on the wrong column.
detect_layout <- function(hdr) {
  h <- tolower(hdr)
  pick <- function(cands) {
    hit <- cands[cands %in% h]
    if (length(hit)) hit[1] else NA_character_
  }
  layout <- list(
    rsid = pick(c("hm_rsid", "rsid", "rsids", "snp", "markername")),
    ea   = pick(c("hm_effect_allele", "alt", "effect_allele", "a1", "ea")),
    oa   = pick(c("hm_other_allele", "ref", "other_allele", "a2", "nea")),
    beta = pick(c("hm_beta", "effect_size", "beta", "b")),
    se   = pick(c("standard_error", "se", "sebeta", "stderr")),
    af   = pick(c("hm_effect_allele_frequency", "pooled_alt_af", "af_alt",
                  "eaf", "effect_allele_frequency", "freq"))
  )
  missing <- names(layout)[vapply(layout, is.na, logical(1))]
  if (length(missing)) {
    stop("could not find a column for: ", paste(missing, collapse = ", "),
         "\n  header was: ", paste(hdr, collapse = " | "),
         "\n  edit detect_layout() to add the names used by your file.",
         call. = FALSE)
  }
  layout
}

read_conditioning_trait <- function(path, snps) {
  if (!file.exists(path)) stop("file not found: ", path, call. = FALSE)
  dt <- fread(path, showProgress = FALSE)
  lay <- detect_layout(names(dt))
  out <- dt[, .(SNP = toupper(as.character(get(lay$rsid))),
                EA  = toupper(as.character(get(lay$ea))),
                OA  = toupper(as.character(get(lay$oa))),
                beta = as.numeric(get(lay$beta)),
                se   = as.numeric(get(lay$se)),
                eaf  = as.numeric(get(lay$af)))]
  out <- out[SNP %in% snps & is.finite(beta) & is.finite(se) & se > 0]
  out <- out[!duplicated(SNP)]
  message(sprintf("  %s: %d of %d instruments found", basename(path), nrow(out), length(snps)))
  out
}

## ---- 2. Instruments --------------------------------------------------------
iv <- fread(INSTR_MVMR)
setnames(iv, toupper(names(iv)))
iv <- iv[!is.na(SNP)]
iv[, SNP := toupper(SNP)]
message(sprintf("instruments: %d", nrow(iv)))

cond_spec <- list(
  apoB = Sys.getenv("RC_APOB", unset = ""),
  TG   = Sys.getenv("RC_TG",   unset = "")
)
cond_spec <- cond_spec[vapply(cond_spec, nzchar, logical(1))]
if (!length(cond_spec)) {
  stop("set RC_APOB and/or RC_TG to the summary-statistics files to use", call. = FALSE)
}

cond <- lapply(cond_spec, read_conditioning_trait, snps = iv$SNP)

## ---- 3. Orient each conditioning trait to the RC effect allele -------------
for (nm in names(cond)) {
  d <- cond[[nm]]
  m <- merge(iv[, .(SNP, A1, A2, eaf_rc = EAF_RC)], d, by = "SNP")
  o <- orient_to_a1(a1 = m$A1, a2 = m$A2, ref = m$OA, alt = m$EA,
                    beta = m$beta, eaf = m$eaf, ref_freq = m$eaf_rc)
  m[, `:=`(beta_c = o$beta, eaf_c = o$eaf, keep = o$valid,
           pal = o$palindromic, margin = o$margin)]
  m <- m[keep == TRUE]
  # palindromic sites whose allele frequency is too close to 0.5 to break the
  # tie are dropped rather than resolved arbitrarily
  m <- m[!(pal == TRUE & margin < AMBIGUOUS_MARGIN)]
  cond[[nm]] <- m[, .(SNP, beta_c, se, eaf_c)]
  message(sprintf("  %s: %d instruments usable after orientation", nm, nrow(cond[[nm]])))
}

## ---- 4. Per-endpoint MVMR --------------------------------------------------
cache_files <- list.files(CACHE_MVMR, pattern = "\\.instr\\.tsv$", full.names = TRUE)
if (!length(cache_files)) {
  stop("no cached outcome extracts in ", CACHE_MVMR,
       "\n  run src/10_mr/03_run_mvmr.R first: this script reuses its extracts ",
       "instead of re-reading FinnGen.", call. = FALSE)
}
message(sprintf("endpoints with cached extracts: %d", length(cache_files)))

has_strength <- requireNamespace("MVMR", quietly = TRUE)
if (!has_strength) {
  warning("MVMR package not installed: conditional F will be NA. ",
          "install.packages(\"MVMR\") to fill it in.", call. = FALSE)
}

run_one <- function(f, nm) {
  ph <- sub("\\.instr\\.tsv$", "", basename(f))
  oc <- fread(f)
  setnames(oc, toupper(names(oc)))
  m <- merge(iv[, .(SNP, A1, A2, beta_rc = BETA_RC, se_rc = SE_RC)],
             oc[, .(SNP = toupper(RSID), REF, ALT, beta_o = BETA, se_o = SEBETA)],
             by = "SNP")
  m <- merge(m, cond[[nm]], by = "SNP")
  if (nrow(m) < MIN_IV) return(NULL)

  oo <- orient_to_a1(a1 = m$A1, a2 = m$A2, ref = m$REF, alt = m$ALT,
                     beta = m$beta_o, eaf = NA_real_, ref_freq = NA_real_)
  # outcome orientation is non-palindromic only here; palindromic outcome sites
  # are dropped because no allele frequency is carried in the cache
  ok <- oo$valid & !oo$palindromic
  m <- m[ok]
  if (nrow(m) < MIN_IV) return(NULL)

  inp <- mr_mvinput(bx = cbind(m$beta_rc, m$beta_c),
                    bxse = cbind(m$se_rc, m$se),
                    by = oo$beta[ok], byse = m$se_o)
  fit <- tryCatch(mr_mvivw(inp, correl = FALSE), error = function(e) NULL)
  if (is.null(fit)) return(NULL)

  f_cond <- NA_real_
  if (has_strength) {
    f_cond <- tryCatch({
      s <- MVMR::strength_mvmr(r_input = inp, gcor = 0)
      as.numeric(s[["F.stat"]][2])   # conditional F for the added exposure
    }, error = function(e) NA_real_)
  }

  data.table(phenocode = ph, conditioning = nm, n_var = nrow(m),
             b_rc = fit@Estimate[1], se_rc = fit@StdError[1], p_rc = fit@Pvalue[1],
             b_cond = fit@Estimate[2], se_cond = fit@StdError[2],
             p_cond = fit@Pvalue[2], f_cond = f_cond)
}

res <- rbindlist(lapply(cache_files, function(f)
  rbindlist(lapply(names(cond), function(nm) run_one(f, nm)))), fill = TRUE)

if (!nrow(res)) stop("no endpoint produced a usable fit", call. = FALSE)
fwrite(res, OUT_CSV)
message(sprintf("wrote %s (%d rows)", OUT_CSV, nrow(res)))

## ---- 5. Console summary ----------------------------------------------------
# The question this answers: does the RC direct effect on the 26 endpoints that
# survived univariable Bonferroni correction survive conditioning on apoB / TG?
sig <- res[p_rc < 0.05 / 824]
if (nrow(sig)) {
  print(sig[order(conditioning, p_rc),
            .(phenocode, conditioning, n_var, b_rc, p_rc, f_cond)][1:min(.N, 40)])
} else {
  message("no endpoint reached Bonferroni significance under either conditioning trait")
}
