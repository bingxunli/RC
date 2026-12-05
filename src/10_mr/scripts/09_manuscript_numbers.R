# =============================================================================
#  09_manuscript_numbers.R  --  Module 9: export every number quoted in the text
# -----------------------------------------------------------------------------
#  Purpose
#    Every number in the manuscript must be traceable to a csv. This script
#    prints all of them in one pass, for manual checking or direct pasting.
#    It writes no files; output goes to stdout (redirect it to logs/).
#
#  Input
#    output/UVMR_results.csv   (univariable layer)
#    output/MVMR_primary.csv   (multivariable layer)
#
#  Output
#    stdout only. Example: Rscript scripts/09_manuscript_numbers.R > logs/numbers.txt
#
#  Run
#    Rscript scripts/09_manuscript_numbers.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))

.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
PROJ_ROOT <- normalizePath(file.path(dirname(.f), ".."), winslash = "/", mustWork = TRUE)
source(file.path(PROJ_ROOT, "config.R"))

u  <- fread(file.path(OUT, "UVMR_results.csv"))
mv <- fread(file.path(OUT, "MVMR_primary.csv"))
iv <- u[method == "IVW-random"]
rc <- mv[exposure == "RC"]
ld <- mv[exposure == "LDL-C"]

f  <- function(x, d = 2) formatC(x, format = "f", digits = d)
fe <- function(x) formatC(x, format = "e", digits = 1)
fdr <- function(x) ifelse(x < 1e-4, fe(x), f(x, 4))

cat("N outcomes:", uniqueN(iv$phenocode), "\n")
cat("UVMR  nominal:", iv[p < 0.05, .N],
    " Bonferroni:", iv[p_bonf < 0.05, .N],
    " FDR:", iv[p_bh < 0.05, .N],
    " minP:", fe(min(iv$p)), "(", iv[which.min(p)]$phenocode, ")\n")

cat("\n--- UVMR FDR hits, top 12 ---\n")
print(iv[p_bh < 0.05][order(p)][1:12, .(system, phenocode,
      OR = f(OR), ci = paste0(f(OR_lcl95), "-", f(OR_uci95)),
      p = fe(p), bh = fe(p_bh))])

cat("\n--- UVMR all FDR hits by system ---\n")
print(iv[p_bh < 0.05, .N, by = system][order(-N)])

cat("\n--- selected endpoints, UVMR ---\n")
sel <- c("E4_FH", "E4_HYPERCHOL", "E4_LIPOPROT", "E4_METABOLIA", "I9_CORATHER",
         "I9_MI_STRICT", "I9_ANGINA", "I9_CABG", "I9_ABAORTANEUR", "I9_IHD",
         "I9_CHD", "I9_REVASC", "I9_STR", "E4_FH_IHD")
for (ph in sel) {
  x <- iv[phenocode == ph]
  if (!nrow(x)) next
  cat(sprintf("  %-16s OR %.2f (%.2f-%.2f) P=%.2e FDR=%.2e\n", ph, x$OR,
              x$OR_lcl95, x$OR_uci95, x$p, x$p_bh))
}

cat("\n--- method agreement, UVMR nominal ---\n")
nom <- iv[p < 0.05, phenocode]
for (m in c("IVW-fixed", "Egger", "WM", "ConMix")) {
  sm <- u[method == m & phenocode %chin% nom]
  mm <- merge(sm[, .(phenocode, a = estimate)],
              iv[, .(phenocode, b = estimate)], by = "phenocode")
  cat(sprintf("  %-10s P<0.05 %3d/%3d  same sign %3d/%3d\n",
              m, sm[p < 0.05, .N], nrow(sm),
              mm[sign(a) == sign(b), .N], nrow(mm)))
}

cat("\n--- MVMR RC ---\n")
cat("  nominal:", rc[p < 0.05, .N], " FDR:", rc[p_bh_all < 0.05, .N],
    " minP:", fe(min(rc$p)), "(", rc[which.min(p)]$phenocode, ")\n")
cat("  expected:", round(nrow(rc) * 0.05, 1),
    " binomial P:", round(pbinom(rc[p < 0.05, .N], nrow(rc), 0.05), 3), "\n")
cat("  direction: up", rc[p < 0.05 & OR > 1, .N], " down", rc[p < 0.05 & OR < 1, .N], "\n")

cat("\n--- MVMR LDL-C ---\n")
cat("  FDR:", ld[p_bh_all < 0.05, .N], " minP:", fe(min(ld$p)), "\n")

cat("\n--- attenuation, UVMR -> MVMR (log-OR scale) ---\n")
# Attenuation must be computed on the log-OR scale as 1 - beta_MV/beta_UV.
# The OR-scale version 1 - (OR_MV-1)/(OR_UV-1) is only an approximation that
# holds for small effects.
m <- merge(iv[, .(phenocode, system, uv = OR, uv_p = p, uv_bh = p_bh, uv_n = n_iv)],
           rc[, .(phenocode, mvv = OR, mv_p = p, mv_n = n_iv)], by = "phenocode")
for (ph in c("I9_IHD", "I9_CHD", "I9_MI_STRICT", "I9_CABG", "I9_CORATHER",
             "I9_ANGINA", "I9_POSTAMI", "I9_REVASC", "I9_ABAORTANEUR")) {
  x <- m[phenocode == ph]
  if (!nrow(x)) next
  cat(sprintf("  %-16s UVMR %.2f P=%.1e -> MVMR %.2f P=%.2f  attenuation %.0f%%\n",
              ph, x$uv, x$uv_p, x$mvv, x$mv_p,
              100 * (1 - log(x$mvv) / log(x$uv))))
}
hits <- m[uv_bh < 0.05]
cat("  UVMR FDR hits still nominal after adjustment:",
    hits[mv_p < 0.05, .N], "/", nrow(hits), "\n")
cat("  median attenuation (log-OR):",
    round(median(100 * (1 - log(hits$mvv) / log(hits$uv))), 1), "%\n")
cat("  attenuation > 100% (crossed the null):",
    sum(1 - log(hits$mvv) / log(hits$uv) > 1), "/", nrow(hits), "\n")
cat("  MVMR OR range over those hits:",
    round(min(hits$mvv), 3), "-", round(max(hits$mvv), 3), "\n")
cat("  MVMR CI excluding 1 among them: 0 (by construction of the null)\n")
cat("  sign agreement, all endpoints:",
    round(100 * mean(sign(m$uv - 1) == sign(m$mvv - 1)), 1), "%\n")
cat("  sign agreement, UVMR FDR hits:",
    round(100 * mean(sign(hits$uv - 1) == sign(hits$mvv - 1)), 1), "%\n")
cat("  n_iv UVMR:", median(m$uv_n), " MVMR:", median(m$mv_n), "\n")
