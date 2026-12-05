# =============================================================================
#  01b_build_instruments_mvmr.R  --  Module 1b: build the 249 joint instruments
#                                    (multivariable layer)
# -----------------------------------------------------------------------------
#  Purpose
#    MVMR instruments must be the union of variants associated with EITHER
#    exposure, followed by joint clumping. Keeping only RC loci would drop the
#    LDL-C regulatory variants and the conditional estimate would not be valid.
#
#    Key difference from the earlier single-system version (MVMR_R13_batch.R):
#    palindromic sites (A/T, C/G) are no longer dropped wholesale. For a
#    palindromic site the "same strand" and "complement strand" branches of the
#    allele-matching logic are logically identical, so they overwrite each other
#    and silently flip the sign; the old version hid that bug by deleting them.
#    This version resolves strand by allele frequency and keeps every site.
#
#  Input
#    RC_FILE, LDL_FILE, LD_REF_PREFIX, PLINK_BIN
#
#  Output (into <WORK>/output/)
#    instruments_MVMR.csv    249 sites with both exposures' effects, frequencies
#                             and strand-resolution flags
#    instrument_ids.txt       bare rsID list, consumed by 02
#    plink_clump_input.tsv    PLINK clumping input
#    joint_exposure_clump.clumped
#
#  Run
#    Rscript scripts/01b_build_instruments_mvmr.R
#
#  Note
#    The LDL file is ~1.7 GB; fread needs 5-15 minutes and ~12 GB of RAM.
#
#  Downstream
#    02 (builds uvmr_cache from instrument_ids.txt) -> 03 (multivariable MR)
# =============================================================================
suppressPackageStartupMessages(library(data.table))

.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
PROJ_ROOT <- normalizePath(file.path(dirname(.f), ".."), winslash = "/", mustWork = TRUE)
source(file.path(PROJ_ROOT, "config.R"))   # provides orient_to_a1 / is_acgt / constants

## ------------------------------ RC exposure --------------------------------
cat("Reading RC exposure ...\n")
rc <- fread(RC_FILE,
            select = c("rsid", "chr", "pos", "effect_allele", "other_allele",
                       "eaf", "N", "Z", "se", "beta"),
            showProgress = FALSE)
setnames(rc,
         c("rsid", "chr", "pos", "effect_allele", "other_allele",
           "eaf", "N", "Z", "se", "beta"),
         c("SNP", "CHR", "BP", "A1", "A2", "eaf_rc", "n_rc", "z_rc", "se_rc", "beta_rc"))
# The stored pval is one-sided; convert to two-sided via Z
rc[, p_rc := 2 * pnorm(abs(z_rc), lower.tail = FALSE)]
rc[, `:=`(SNP = as.character(SNP), CHR = as.integer(CHR), BP = as.integer(BP),
          A1 = toupper(A1), A2 = toupper(A2))]
rc <- rc[grepl("^rs[0-9]+$", SNP) & is_acgt(A1) & is_acgt(A2) & A1 != A2 &
           is.finite(beta_rc) & is.finite(se_rc) & se_rc > 0 & is.finite(p_rc) &
           is.finite(eaf_rc) & !(CHR == 6L & BP >= 28477797L & BP <= 33448354L)]
setorder(rc, p_rc, SNP)
rc <- unique(rc, by = "SNP")
rc_hits <- rc[p_rc < P_THRESHOLD, SNP]
cat("  RC variants after QC:", nrow(rc), " two-sided P<5e-8:", length(rc_hits), "\n")

## ----------------------------- LDL-C exposure ------------------------------
cat("Reading non-UKB LDL-C (1.7 GB, several minutes) ...\n")
ldl <- fread(LDL_FILE,
             select = c("rsID", "REF", "ALT", "N", "POOLED_ALT_AF",
                        "EFFECT_SIZE", "SE", "pvalue_neg_log10_GC"),
             showProgress = FALSE)
setnames(ldl,
         c("rsID", "REF", "ALT", "N", "POOLED_ALT_AF",
           "EFFECT_SIZE", "SE", "pvalue_neg_log10_GC"),
         c("SNP", "ref", "alt", "n_ldl", "af_alt", "beta_alt", "se_ldl", "logp_ldl"))
ldl[, `:=`(SNP = as.character(SNP), ref = toupper(ref), alt = toupper(alt),
           logp_ldl = suppressWarnings(as.numeric(logp_ldl)))]
ldl <- ldl[grepl("^rs[0-9]+$", SNP) & is_acgt(ref) & is_acgt(alt) & ref != alt &
             is.finite(logp_ldl) & logp_ldl >= 0 & is.finite(beta_alt) &
             is.finite(se_ldl) & se_ldl > 0 & is.finite(af_alt)]
setorder(ldl, -logp_ldl, SNP)
ldl <- unique(ldl, by = "SNP")
ldl_hits <- ldl[logp_ldl >= -log10(P_THRESHOLD), SNP]
cat("  LDL-C variants after QC:", nrow(ldl), " P<5e-8:", length(ldl_hits), "\n")

## ---------------------- Union and allele orientation -----------------------
cand <- unique(c(rc_hits, ldl_hits))
cat("Union of exposure hits:", length(cand), "\n")

e <- merge(rc[SNP %chin% cand], ldl[SNP %chin% cand], by = "SNP", allow.cartesian = FALSE)
o <- orient_to_a1(e$A1, e$A2, e$ref, e$alt, e$beta_alt, e$af_alt, e$eaf_rc)
e[, `:=`(beta_ldl = o$beta, eaf_ldl = o$eaf, allele_ok = o$valid,
         palindromic = o$palindromic, margin = o$margin, tie_broken = o$tie_broken)]
cat("  Union hits with a resolvable LDL-C orientation:", sum(e$allele_ok), "\n")
cat("  Of these, palindromic (frequency-resolved):", sum(e$allele_ok & e$palindromic), "\n")
cat("  Palindromic with margin <", AMBIGUOUS_MARGIN, ":",
    sum(e$allele_ok & e$palindromic & e$margin < AMBIGUOUS_MARGIN, na.rm = TRUE), "\n")

e <- e[allele_ok & is.finite(eaf_rc) & is.finite(eaf_ldl) &
         abs(eaf_rc - eaf_ldl) <= MAX_EAF_DIFF]
e[, orientation_flag := fifelse(!palindromic, "non_palindromic",
        fifelse(margin < AMBIGUOUS_MARGIN, "palindromic_ambiguous",
                fifelse(abs(eaf_rc - eaf_ldl) > 0.10, "palindromic_freq_discordant",
                        "palindromic_resolved")))]
cat("  Retained after EAF concordance filter:", nrow(e), "\n")

## ------------------------------ Joint clumping -----------------------------
# Both exposures contribute to clumping strength: take the stronger of the two
# signals (the larger -log10 P).
e[, best_logp := pmax(-log10(p_rc), logp_ldl)]
setorder(e, -best_logp, SNP)
e[, p_for_clump := frank(-best_logp, ties.method = "first") / (.N + 1) * P_THRESHOLD / 2]

clump_in <- file.path(OUT, "plink_clump_input.tsv")
fwrite(e[, .(SNP, P = p_for_clump)], clump_in, sep = "\t")

plink_out <- file.path(OUT, "joint_exposure_clump")
cat("Running PLINK clumping ...\n")
plink_args <- c("--bfile", shQuote(LD_REF_PREFIX),
                "--clump", shQuote(clump_in),
                "--clump-p1", format(P_THRESHOLD, scientific = TRUE),
                "--clump-p2", "1",
                "--clump-r2", as.character(CLUMP_R2),
                "--clump-kb", as.character(CLUMP_KB),
                "--out", shQuote(plink_out))
invisible(system2(PLINK_BIN, args = plink_args, stdout = TRUE, stderr = TRUE))
clump_file <- paste0(plink_out, ".clumped")
if (!file.exists(clump_file)) stop("PLINK did not write .clumped")

clumps <- fread(clump_file, fill = TRUE)
inst_ids <- unique(clumps[!is.na(SNP) & nzchar(SNP), SNP])
cat("Independent lead variants after joint clumping:", length(inst_ids), "\n")

## ------------------------------- Summary -----------------------------------
inst <- e[SNP %chin% inst_ids]
setorder(inst, p_for_clump)
inst <- unique(inst, by = "SNP")
inst[, `:=`(gws_rc = p_rc < P_THRESHOLD, p_ldl = 10^(-logp_ldl))]
inst[, gws_ldl := p_ldl < P_THRESHOLD]
cat("Analysis-ready instruments with both exposure associations:", nrow(inst), "\n")
print(table(inst$orientation_flag))

fwrite(inst[, .(SNP, CHR, BP, A1, A2, beta_rc, se_rc, p_rc, eaf_rc, n_rc,
                beta_ldl, se_ldl, p_ldl, eaf_ldl, n_ldl,
                gws_rc, gws_ldl, palindromic, margin, orientation_flag, p_for_clump)],
       INSTR_MVMR)

cat("\nInstrument composition:\n")
cat("  significant for RC only   :", inst[gws_rc & !gws_ldl, .N], "\n")
cat("  significant for LDL-C only:", inst[!gws_rc & gws_ldl, .N], "\n")
cat("  significant for both      :", inst[gws_rc & gws_ldl, .N], "\n")
cat("  median F (RC)             :", round(median((inst$beta_rc / inst$se_rc)^2), 1), "\n")
cat("  median F (LDL-C)          :", round(median((inst$beta_ldl / inst$se_ldl)^2), 1), "\n")

fwrite(inst[, .(SNP)], INSTR_IDS, col.names = FALSE)
cat("\nWrote:", INSTR_MVMR, "\n")
