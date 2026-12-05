# =============================================================================
#  08_uvmr_summary.R  --  Module 8: merge the UVMR chunks, recompute
#                         multiplicity, print the two-layer comparison
# -----------------------------------------------------------------------------
#  Purpose
#    Merge the chunked output of 07, recompute BH and Bonferroni on the full set
#    (the in-chunk values are invalid), then print: overall counts, per-system
#    counts, the FDR-significant list, method reproduction rates, and the
#    UVMR vs MVMR attenuation table for the coronary spectrum.
#
#  Input
#    output/UVMR_results_part*.csv  (or the single file UVMR_results.csv)
#    output/UVMR_audit_part*.csv
#    output/MVMR_primary.csv
#
#  Output
#    output/UVMR_results.csv   merged and multiplicity-corrected final version
#
#  Run
#    Rscript scripts/08_uvmr_summary.R
#
#  Note
#    p.adjust method names are case-sensitive: "bonferroni", never "Bonferroni".
# =============================================================================
suppressPackageStartupMessages(library(data.table))

.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
PROJ_ROOT <- normalizePath(file.path(dirname(.f), ".."), winslash = "/", mustWork = TRUE)
source(file.path(PROJ_ROOT, "config.R"))

files <- Sys.glob(file.path(OUT, "UVMR_results_part*.csv"))
if (!length(files)) files <- file.path(OUT, "UVMR_results.csv")
u <- rbindlist(lapply(files, fread), fill = TRUE)
u <- unique(u, by = c("method", "phenocode"))
u[, p_bh   := p.adjust(p, "BH"),         by = method]
u[, p_bonf := p.adjust(p, "bonferroni"), by = method]
fwrite(u, file.path(OUT, "UVMR_results.csv"))

a <- rbindlist(lapply(Sys.glob(file.path(OUT, "UVMR_audit_part*.csv")), fread), fill = TRUE)
a <- unique(a, by = "phenocode")

iv <- u[method == "IVW-random"]
cat("=== UVMR (total effect), IVW random effects ===\n")
cat("outcomes:", nrow(iv), " median n_iv:", median(iv$n_iv),
    " range:", min(iv$n_iv), "-", max(iv$n_iv), "\n")
cat("nominal P<0.05:", iv[p < 0.05, .N],
    " Bonferroni:", iv[p_bonf < 0.05, .N],
    " FDR:", iv[p_bh < 0.05, .N], "\n")
cat("min P:", signif(min(iv$p), 3), " (", iv[which.min(p)]$phenocode, ")\n")

cat("\nby system:\n")
print(iv[, .(n = .N, nominal = sum(p < 0.05), bonf = sum(p_bonf < 0.05),
             fdr = sum(p_bh < 0.05), min_p = signif(min(p), 3)),
         by = system][order(-fdr)])

cat("\n=== UVMR FDR-significant endpoints ===\n")
print(iv[p_bh < 0.05][order(p), .(system, phenocode, OR = round(OR, 2),
      lo = round(OR_lcl95, 2), hi = round(OR_uci95, 2),
      p = signif(p, 2), bh = signif(p_bh, 2), n_iv)])

cat("\n=== method agreement on UVMR nominal hits ===\n")
nom <- iv[p < 0.05, phenocode]
for (m in c("IVW-fixed", "Egger", "WM", "ConMix")) {
  sm <- u[method == m & phenocode %chin% nom]
  mm <- merge(sm[, .(phenocode, a = estimate)],
              iv[, .(phenocode, b = estimate)], by = "phenocode")
  # sign() is valid here: these are log-OR estimates, not ORs.
  cat(sprintf("  %-10s P<0.05 in %3d/%3d ; same sign %3d/%3d\n",
              m, sm[p < 0.05, .N], nrow(sm),
              mm[sign(a) == sign(b), .N], nrow(mm)))
}

cat("\n=== coronary endpoints, UVMR vs MVMR ===\n")
mv <- fread(file.path(OUT, "MVMR_primary.csv"))[exposure == "RC"]
for (ph in c("I9_IHD", "I9_CHD", "I9_MI_STRICT", "I9_CABG", "I9_CORATHER",
             "I9_ANGINA", "I9_POSTAMI", "I9_REVASC", "I9_ABAORTANEUR", "I9_STR")) {
  x <- iv[phenocode == ph]; y <- mv[phenocode == ph]
  if (!nrow(x) || !nrow(y)) next
  # Attenuation on the log-OR scale, not 1 - OR_MV/OR_UV
  cat(sprintf("  %-16s UVMR %.2f (%.2f-%.2f) P=%.2g | MVMR %.2f (%.2f-%.2f) P=%.2g | attenuation %.0f%%\n",
              ph, x$OR, x$OR_lcl95, x$OR_uci95, x$p,
              y$OR, y$OR_lcl95, y$OR_uci95, y$p,
              100 * (1 - log(y$OR) / log(x$OR))))
}

cat("\n=== how many UVMR hits survive adjustment ===\n")
m <- merge(iv[, .(phenocode, uv = OR, uv_p = p, uv_bh = p_bh)],
           mv[, .(phenocode, mv = OR, mv_p = p, mv_bh = p_bh_all)], by = "phenocode")
cat("UVMR FDR hits that remain nominal after adjustment:",
    m[uv_bh < 0.05 & mv_p < 0.05, .N], "/", m[uv_bh < 0.05, .N], "\n")
cat("median attenuation among UVMR FDR hits:",
    round(median(100 * (1 - log(m[uv_bh < 0.05]$mv) / log(m[uv_bh < 0.05]$uv))), 1), "%\n")

# ---------------------------------------------------------------------------
# Sign concordance must compare the direction RELATIVE TO THE NULL, i.e.
# sign(OR - 1). The earlier version wrote sign(m$uv) == sign(m$mv); since OR is
# always positive, sign() is always 1, so the expression unconditionally
# returned 100%. That is a false result, and the manuscript briefly reported
# "100% sign concordance" because of it. Correct version below; verify/22 and
# verify/23 re-check it independently.
# ---------------------------------------------------------------------------
hits <- m[uv_bh < 0.05]
cat("sign agreement UVMR vs MVMR, all endpoints:",
    round(100 * mean(sign(m$uv - 1) == sign(m$mv - 1)), 1), "%\n")
cat("sign agreement UVMR vs MVMR, UVMR FDR hits:",
    round(100 * mean(sign(hits$uv - 1) == sign(hits$mv - 1)), 1), "%",
    "(", hits[sign(uv - 1) == sign(mv - 1), .N], "/", nrow(hits), ")\n")
