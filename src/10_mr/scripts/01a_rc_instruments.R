# =============================================================================
#  01a_rc_instruments.R  --  Module 1a: build the 126 RC-specific instruments
#                             (univariable layer)
# -----------------------------------------------------------------------------
#  Purpose
#    Clump RC's own genome-wide significant variants only, giving the
#    instrument set for univariable MR. UVMR needs variants associated with
#    the exposure alone; mixing in LDL-C-specific loci only dilutes the
#    estimate.
#
#    Why not 248/249: that number belongs to the multivariable layer (01b).
#    MVMR instruments must cover BOTH exposures, so they are the union of RC
#    and LDL-C. The two sets are structurally different and NOT interchangeable.
#
#  Input
#    RC_FILE (RC.txt.gz), LD_REF_PREFIX (1000G EUR bfile), PLINK_BIN
#
#  Output (into <WORK>/output/rc_instruments/)
#    rc_instruments.csv        126 sites: SNP/CHR/BP/A1/A2/eaf/N/beta/se/p/F_stat
#    rc_instrument_ids.txt     bare rsID list, consumed by 02 for extraction
#    rc_clump_input.tsv        PLINK clumping input
#    rc_only_clump.clumped     raw PLINK output
#
#  Run
#    Rscript scripts/01a_rc_instruments.R
#
#  Downstream
#    02 (builds uvmr_cache_126 from rc_instrument_ids.txt) -> 07 (univariable MR)
# =============================================================================
suppressPackageStartupMessages(library(data.table))

.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
PROJ_ROOT <- normalizePath(file.path(dirname(.f), ".."), winslash = "/", mustWork = TRUE)
source(file.path(PROJ_ROOT, "config.R"))

dir.create(RC_INSTR_DIR, showWarnings = FALSE, recursive = TRUE)

# --- Read the RC exposure ---------------------------------------------------
cat("Reading RC summary:", RC_FILE, "\n")
rc <- fread(RC_FILE,
            select = c("rsid", "chr", "pos", "effect_allele", "other_allele",
                       "eaf", "N", "Z", "pval", "se", "beta"))
setnames(rc,
         c("rsid", "chr", "pos", "effect_allele", "other_allele",
           "eaf", "N", "Z", "pval", "se", "beta"),
         c("SNP", "CHR", "BP", "A1", "A2", "eaf", "N", "z", "p_one_sided", "se", "beta"))
rc[, `:=`(SNP = as.character(SNP), CHR = as.integer(CHR), BP = as.integer(BP),
          A1 = toupper(A1), A2 = toupper(A2))]

# The pval column in RC.txt.gz is one-sided. Convert it to two-sided via Z,
# otherwise "P < 5e-8" does not mean what it normally means.
rc[, p := 2 * pnorm(abs(z), lower.tail = FALSE)]
rc[, logp := -log10(p)]

# QC: valid rsID, ACGT alleles, A1 != A2, finite values, MHC (6:25-34 Mb) removed
rc <- rc[grepl("^rs[0-9]+$", SNP) & is_acgt(A1) & is_acgt(A2) & A1 != A2 &
           is.finite(p) & is.finite(beta) & is.finite(se) & se > 0 &
           !(CHR == 6L & BP >= 28477797L & BP <= 33448354L)]
setorder(rc, p)
rc <- unique(rc, by = "SNP")
cat("Variants after QC:", nrow(rc), "\n")

hits <- rc[p < P_THRESHOLD]
cat("Genome-wide significant (two-sided P < 5e-8):", nrow(hits), "\n")

# PLINK needs a plain P value, but the strongest signals underflow to 0.
# Build a rank-based surrogate P purely to define the clumping order; the
# reported statistics always use the real P.
setorder(hits, p, SNP)
hits[, p_for_clump := frank(p, ties.method = "first") / (.N + 1) * P_THRESHOLD / 2]

clump_in <- file.path(RC_INSTR_DIR, "rc_clump_input.tsv")
fwrite(hits[, .(SNP, P = p_for_clump)], clump_in, sep = "\t")

# --- PLINK clumping ---------------------------------------------------------
plink_out <- file.path(RC_INSTR_DIR, "rc_only_clump")
cat("Running PLINK clumping (r2 <", CLUMP_R2, ", window", CLUMP_KB, "kb) ...\n")
plink_args <- c("--bfile", shQuote(LD_REF_PREFIX),
                "--clump", shQuote(clump_in),
                "--clump-p1", format(P_THRESHOLD, scientific = TRUE),
                "--clump-p2", "1",
                "--clump-r2", as.character(CLUMP_R2),
                "--clump-kb", as.character(CLUMP_KB),
                "--out", shQuote(plink_out))
log <- system2(PLINK_BIN, args = plink_args, stdout = TRUE, stderr = TRUE)
cat(paste(tail(log, 15), collapse = "\n"), "\n")

clumped <- fread(paste0(plink_out, ".clumped"), fill = TRUE)
inst_ids <- unique(clumped[!is.na(SNP) & nzchar(SNP), SNP])
cat("Independent RC instruments:", length(inst_ids), "\n")

# --- Summarise --------------------------------------------------------------
inst <- rc[SNP %chin% inst_ids]
setorder(inst, p)
inst <- unique(inst, by = "SNP")
inst[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]
inst[, F_stat := (beta / se)^2]

fwrite(inst[, .(SNP, CHR, BP, A1, A2, eaf, N, beta, se, p, F_stat)], RC_INSTR_FILE)
fwrite(inst[, .(SNP)], RC_INSTR_IDS, sep = "\t", col.names = FALSE)

cat("\nInstrument strength\n")
cat("  median F:", round(median(inst$F_stat), 1), "\n")
cat("  min F   :", round(min(inst$F_stat), 1), "\n")
cat("  n F < 10:", sum(inst$F_stat < 10), "\n")
# sum(2pq*beta^2) is the variance of the genetic score in the exposure's own
# units. Dividing by var(RC) would give R2, but summary statistics carry no
# var(RC), so we report the raw quantity rather than invent an R2.
cat("  sum(2pq*beta^2):", round(sum(2 * inst$eaf * (1 - inst$eaf) * inst$beta^2), 4), "\n")
cat("Written:", RC_INSTR_FILE, "\n")
