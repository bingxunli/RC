#!/usr/bin/env Rscript
# =============================================================================
# Clump genome-wide-significant RC variants and flag candidate loci.
#
# Output:
#   <MR_DIR>/rc_instruments/rc_clump_input.tsv
#   <MR_DIR>/rc_instruments/rc_clump.clumped
#   <MR_DIR>/leads_127.tsv
#
# The candidate flag is distance-based and self-referential: a lead >500 kb
# from any lead of the two input GWAS is flagged "Yes". This is descriptive,
# not a claim of novelty.
# =============================================================================
suppressPackageStartupMessages(library(data.table))

PROJ_ROOT <- Sys.getenv("RC_ROOT", ".")
source(file.path(PROJ_ROOT, "src", "10_mr", "config.R"))

setDT(rc <- fread(RC_FILE))
rc <- rc[!is.na(p) & p < 5e-8]
rc <- rc[, .(SNP, CHR, BP, A1, A2, eaf, N, beta, se, p)]

dir.create(file.path(OUT, "rc_instruments"), showWarnings = FALSE, recursive = TRUE)
clump_in <- file.path(OUT, "rc_instruments", "rc_clump_input.tsv")
fwrite(rc, clump_in, sep = "\t", quote = FALSE)

clump_out <- file.path(OUT, "rc_instruments", "rc_clump")
cmd <- sprintf(
  '%s --bfile %s --clump %s --clump-p1 5e-8 --clump-r2 0.001 --clump-kb 10000 --out %s',
  PLINK_BIN, LD_REF_PREFIX, clump_in, clump_out)
system(cmd)

cl <- fread(paste0(clump_out, ".clumped"))
leads <- rc[SNP %in% cl$SNP]
ileads <- fread(file.path(PROJ_ROOT, "data", "input_gwas_leads.tsv"),
                header = FALSE, col.names = c("rs", "chr", "pos", "p"))

flag <- function(rs, chr, pos) {
  near <- ileads[chr == ..chr & abs(pos - ..pos) <= 500000]
  if (nrow(near)) "No" else "Yes"
}
leads[, candidate := mapply(flag, SNP, CHR, BP)]
setorder(leads, CHR, BP)
fwrite(leads[, .(SNP, CHR, BP, candidate)],
       file.path(OUT, "leads_127.tsv"), sep = "\t", quote = FALSE)

cat("leads:", nrow(leads), " candidates:", sum(leads$candidate == "Yes"), "\n")
