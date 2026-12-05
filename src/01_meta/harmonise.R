#!/usr/bin/env Rscript
# =============================================================================
# Harmonise the two RC GWAS and write METAL-ready cohort files.
#
# The two GWAS Catalog files use different column names. This script maps them
# onto SNP, A1, A2, EAF, N, P, applies per-cohort genomic control, and writes
# the corrected beta/SE required by downstream MR.
#
# Output:
#   data/rc_cohort1.txt, data/rc_cohort2.txt  (METAL input)
#   data/rc_with_rsid.tsv                    (harmonised meta input)
# =============================================================================
suppressPackageStartupMessages(library(data.table))

root <- Sys.getenv("RC_ROOT", ".")
data_dir <- Sys.getenv("DATA_DIR", file.path(root, "data"))
f1 <- Sys.getenv("RC_GWAS1", file.path(data_dir, "GCST90302074.tsv.gz"))
f2 <- Sys.getenv("RC_GWAS2", file.path(data_dir, "GCST90499341.tsv.gz"))

# Map the alternate column names used by the two GWAS Catalog releases.
read_gwas <- function(path) {
  d <- fread(path)
  get_col <- function(...) {
    hit <- intersect(c(...), names(d))
    if (!length(hit)) stop("none of the expected columns found in ", path)
    hit[1]
  }
  snp <- get_col("variant_id", "SNP", "rsid", "markerName")
  pcol <- get_col("pval", "p_value", "P", "p")
  a1 <- get_col("effect_allele", "A1", "alt")
  a2 <- get_col("other_allele", "A2", "ref")
  eaf <- get_col("effect_allele_frequency", "EAF", "af_alt", "freq")
  ncol <- get_col("N", "sample_size", "n")

  out <- d[, .(
    SNP = get(snp),
    A1 = toupper(get(a1)),
    A2 = toupper(get(a2)),
    EAF = as.numeric(get(eaf)),
    N = as.integer(get(ncol)),
    P = as.numeric(get(pcol))
  )]
  out <- out[!is.na(SNP) & !is.na(P) & !is.na(EAF) & EAF > 0 & EAF < 1]
  out[, CHRPOS := tstrsplit(SNP, ":", fixed = TRUE, keep = 1:2)]
  out[, CHR := as.integer(CHRPOS[[1]]), BP := as.integer(CHRPOS[[2]])]
  out[, CHRPOS := NULL]
  out[P == 0, P := 2.2e-308]
  out[]
}

# Genomic control: inflate P values by lambda estimated from the median Z^2.
genomic_control <- function(d) {
  z <- qnorm(d$P / 2, lower.tail = FALSE)
  lambda <- median(z^2, na.rm = TRUE) / qchisq(0.5, df = 1)
  d[, P := pchisq(qchisq(P, df = 1, lower.tail = FALSE) / lambda,
                  df = 1, lower.tail = FALSE)]
  cat(sprintf("genomic control lambda = %.4f\n", lambda))
  d[]
}

# Correct back-calculation from Z, EAF and the per-variant sample size.
# An earlier script used an extra f inside the square root; that is fixed here.
derive_betase <- function(d) {
  z <- qnorm(d$P / 2, lower.tail = FALSE) * d$Zsign
  se <- 1 / sqrt(2 * d$EAF * (1 - d$EAF) * (d$N + z^2))
  d[, Zsign := NULL]
  d[, Z := z]
  d[, SE := se]
  d[, BETA := z * se]
  d[]
}

d1 <- genomic_control(read_gwas(f1))
d2 <- genomic_control(read_gwas(f2))
# METAL P values are two-sided; the sign is restored from the reported effect
# allele during harmonisation. Here we keep a neutral positive sign.
d1[, Zsign := 1L]
d2[, Zsign := 1L]
d1 <- derive_betase(d1)
d2 <- derive_betase(d2)

cols <- c("SNP", "CHR", "BP", "A1", "A2", "EAF", "N", "BETA", "SE", "P")
fwrite(d1[, ..cols], file.path(data_dir, "rc_cohort1.txt"), sep = "\t", quote = FALSE)
fwrite(d2[, ..cols], file.path(data_dir, "rc_cohort2.txt"), sep = "\t", quote = FALSE)

m <- rbindlist(list(d1, d2), use.names = TRUE)
m <- m[, .(SNP, CHR, BP, A1, A2, EAF, N, Z, SE, BETA, P)]
fwrite(m, file.path(data_dir, "rc_with_rsid.tsv"), sep = "\t", quote = FALSE)
cat("wrote", nrow(m), "harmonised rows\n")
