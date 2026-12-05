# Re-run SuSiE-RSS fine-mapping with the rebuilt set of 127 RC lead variants.
#
# The published fine-mapping used the earlier 125-lead list.  The 127-lead set
# differs only inside two chr19 regions (APOE ~45.3 Mb and ~49.1 Mb); every
# old-only lead is within 500 kb of a new lead and vice versa, so the window
# collection is unchanged, but the per-window input list must be updated for
# the manuscript claim "across 127 lead signals" to be literally correct.
#
# Usage: Rscript finemap_127.R [first_index] [last_index]
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(susieR)
  library(ieugwasr)
})

BASE <- Sys.getenv("RC_ROOT", ".")
RC_FILE <- file.path(BASE, "data source/RC.txt")
LEADS <- file.path(BASE, "RC_lead_reconcile_2026-12-02/new_leads.tsv")
OUTDIR <- file.path(BASE, "CAUSE_analysis/finemap_127")   # scratch, outside submission package
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
SUMMARY <- file.path(OUTDIR, "per_lead_summary.csv")
DETAIL <- file.path(OUTDIR, "credible_variants.csv")

PLINK <- Sys.getenv("RC_PLINK", "plink")
BFILE <- Sys.getenv("RC_LD_REF", file.path(BASE, "data", "1kgv3", "EUR"))

lg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")

ld <- data.table::fread(LEADS, header = FALSE, sep = "\t", colClasses = "character")
setnames(ld, c("rsid", "chr", "pos", "pval"))
ld <- ld[order(as.integer(chr), as.integer(pos))]
lg("leads:", nrow(ld))

first <- if (length(commandArgs(trailingOnly = TRUE)) >= 1) as.integer(commandArgs(trailingOnly = TRUE)[1]) else 1
last <- if (length(commandArgs(trailingOnly = TRUE)) >= 2) as.integer(commandArgs(trailingOnly = TRUE)[2]) else nrow(ld)

lg("loading", RC_FILE)
rc <- data.table::fread(RC_FILE)
lg("loaded", nrow(rc), "variants")

done <- if (file.exists(SUMMARY)) data.table::fread(SUMMARY) else NULL
cred <- if (file.exists(DETAIL)) data.table::fread(DETAIL) else NULL

for (i in seq.int(first, last)) {
  rs <- ld$rsid[i]; chrom <- as.integer(ld$chr[i]); p0 <- as.integer(ld$pos[i])
  if (!is.null(done) && rs %in% done$rsid) { lg("skip", rs); next }
  t0 <- Sys.time()
  g <- rc[chr == chrom & pos >= (p0 - 5e5) & pos <= (p0 + 5e5)]
  if (nrow(g) < 10) { lg("too few SNPs", rs, nrow(g)); next }
  L <- tryCatch(
    ieugwasr::ld_matrix(g$rsid, pop = "EUR", plink_bin = PLINK,
                        bfile = BFILE, with_alleles = FALSE),
    error = function(e) { lg("LD error", rs, conditionMessage(e)); NULL })
  if (is.null(L) || nrow(L) < 10) next
  keep <- match(rownames(L), g$rsid)
  fit <- tryCatch(
    susieR::susie_rss(z = g$Z[keep], R = L, n = mean(g$N[keep], na.rm = TRUE),
                      estimate_residual_variance = FALSE, max_iter = 500),
    error = function(e) { lg("SuSiE error", rs, conditionMessage(e)); NULL })
  if (is.null(fit)) next
  pip <- fit$pip
  names(pip) <- g$rsid[keep]
  cs <- names(pip)[pip >= 0.99]
  row <- data.table::data.table(rsid = rs, chr = chrom, pos = pos,
                                region_snps = nrow(L),
                                n_cs = length(cs),
                                n_cs_pip1 = sum(pip[cs] == 1),
                                max_pip = max(pip), n_sets = length(fit$sets$cs))
  det <- if (length(cs)) data.table::data.table(rsid = rs, variant = cs, pip = pip[cs]) else NULL
  done <- rbind(done, row, fill = TRUE)
  cred <- rbind(cred, det, fill = TRUE)
  data.table::fwrite(done, SUMMARY)
  data.table::fwrite(cred, DETAIL)
  lg(sprintf("%3d/%3d %-14s region %4d  CS %3d  PIP=1 %3d  sets %d  %.1fs",
             i, nrow(ld), rs, nrow(L), length(cs), sum(pip[cs] == 1),
             length(fit$sets$cs),
             as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  rm(g, L, fit, pip, cs); gc(verbose = FALSE)
}

lg("DONE. leads:", nrow(done),
   " unique CS variants:", if (is.null(cred)) 0 else uniqueN(cred$variant),
   " loci with CS:", if (is.null(done)) 0 else sum(done$n_cs > 0))
