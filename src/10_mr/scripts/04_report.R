# =============================================================================
#  04_report.R  --  Module 4: reporting layer
#                   (conditional F, per-system summary, pan-PheWAS, forest plot)
# -----------------------------------------------------------------------------
#  Purpose
#    1. Compute the Sanderson-Windmeijer conditional F over a rho grid, to show
#       that neither exposure is a weak instrument conditional on the other.
#    2. Per-system summary table.
#    3. Two pan-PheWAS scatter plots (RC direct effect, LDL-C direct effect).
#    4. Forest plot of the FDR-significant outcomes.
#
#  Input
#    output/instruments_MVMR.csv, MVMR_primary.csv,
#    MVMR_harmonisation_audit.csv, outcome_catalog.csv
#
#  Output
#    output/conditional_strength.csv
#    output/summary_by_system.csv
#    output/figures/panPheWAS_RC_direct.png
#    output/figures/panPheWAS_LDLC_direct.png
#    output/figures/panMVMR_forest_FDR.png
#
#  Run
#    Rscript scripts/04_report.R
#
#  Dependencies
#    data.table, MendelianRandomization, ggplot2
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(MendelianRandomization)
  library(ggplot2)
})

.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
PROJ_ROOT <- normalizePath(file.path(dirname(.f), ".."), winslash = "/", mustWork = TRUE)
source(file.path(PROJ_ROOT, "config.R"))

inst    <- fread(INSTR_MVMR)
prim    <- fread(file.path(OUT, "MVMR_primary.csv"))
aud     <- fread(file.path(OUT, "MVMR_harmonisation_audit.csv"))
catalog <- fread(CATALOG)[eligible == TRUE]

## ------------------------- Conditional instrument strength -----------------
# Individual-level correlation between the two exposures is unavailable, so
# this is a sensitivity analysis over a grid of assumed rho.
cat("Conditional F across assumed RC-LDL phenotypic correlations ...\n")
strength <- rbindlist(lapply(RHO_GRID, function(rho) {
  obj0 <- mr_mvinput(bx = as.matrix(inst[, .(beta_rc, beta_ldl)]),
                     bxse = as.matrix(inst[, .(se_rc, se_ldl)]),
                     by = rep(0, nrow(inst)), byse = rep(1, nrow(inst)),
                     exposure = c("RC", "LDL-C"), outcome = "strength only")
  fit <- tryCatch(mr_mvivw(obj0, model = "random",
                           nx = c(median(inst$n_rc), median(inst$n_ldl)),
                           correl.x = matrix(c(1, rho, rho, 1), 2),
                           distribution = "normal"),
                  error = function(e) NULL)
  fs <- if (is.null(fit)) c(NA, NA) else
    tryCatch(as.numeric(fit@CondFstat), error = function(e) c(NA, NA))
  data.table(rho_assumed = rho, conditional_F_RC = fs[1], conditional_F_LDL = fs[2],
             n_iv = nrow(inst))
}))
fwrite(strength, file.path(OUT, "conditional_strength.csv"))
print(strength)

## ------------------------------ Summary table ------------------------------
prim[, system := factor(system, levels = SYSTEM_LEVELS)]
setorder(prim, system, exposure, p)

by_system <- prim[, .(outcomes    = uniqueN(phenocode),
                      nominal     = sum(p < 0.05, na.rm = TRUE),
                      bh_system   = sum(p_bh_system < 0.05, na.rm = TRUE),
                      bh_all      = sum(p_bh_all < 0.05, na.rm = TRUE),
                      min_p       = min(p, na.rm = TRUE),
                      median_or   = median(OR, na.rm = TRUE)),
                  by = .(system, exposure)]
fwrite(by_system, file.path(OUT, "summary_by_system.csv"))
cat("\nPer-system summary:\n"); print(by_system)

## ------------------------------ Pan-PheWAS ---------------------------------
plot_one <- function(expo, fname, title, ycap = NULL, nlab = 20) {
  d <- prim[exposure == expo]
  d[, system := factor(system, levels = SYSTEM_LEVELS)]
  setorder(d, system, phenocode)
  d[, x := seq_len(.N)]
  d[, logp := -log10(pmax(p, .Machine$double.xmin))]

  blocks <- d[, .(xmin = min(x) - 0.5, xmax = max(x) + 0.5, mid = mean(x), n = .N),
              by = system][order(mid)]
  d <- merge(d, blocks[, .(system, n)], by = "system", sort = FALSE)
  setorder(d, x)

  # LDL-C reaches -log10(P) = 121; without a cap the RC panel is flattened
  if (!is.null(ycap)) {
    d[, clipped := logp > ycap]
    d[clipped == TRUE, logp := ycap]
  } else d[, clipped := FALSE]

  top <- d[order(p)][1:min(nlab, nrow(d))]
  g <- ggplot(d, aes(x = x, y = logp, colour = system)) +
    geom_hline(yintercept = -log10(0.05 / nrow(d)), linetype = "dashed",
               linewidth = 0.4, colour = "grey30") +
    geom_vline(xintercept = blocks$xmin[-1], linewidth = 0.22, colour = "grey85") +
    geom_point(aes(shape = clipped), size = 1.5, alpha = 0.85, na.rm = TRUE) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
    geom_text(data = top, aes(label = phenocode), size = 2.0, angle = 55,
              hjust = 0, vjust = -0.25, check_overlap = TRUE, show.legend = FALSE) +
    scale_colour_brewer(palette = "Paired", name = NULL, drop = FALSE) +
    scale_x_continuous(breaks = blocks$mid,
                       labels = paste0(SYSTEM_LABEL_EN[as.character(blocks$system)],
                                       "\n", blocks$n),
                       expand = expansion(mult = c(0.005, 0.01))) +
    labs(title = title,
         subtitle = paste0("FinnGen R13, ", nrow(d),
                           " endpoints; MVMR direct effect adjusted for ",
                           ifelse(expo == "RC", "LDL-C", "remnant cholesterol"),
                           "; dashed line = Bonferroni P = 0.05/", nrow(d),
                           if (!is.null(ycap))
                             paste0("; triangles = clipped at -log10 P = ", ycap) else ""),
         x = NULL, y = expression(-log[10]~P)) +
    theme_bw(base_size = 10) +
    theme(legend.position = "none",
          panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"),
          axis.text.x = element_text(size = 8.5, angle = 25, hjust = 1))
  ggsave(file.path(FIG, fname), g, width = 14, height = 7,
         units = "in", dpi = 300, bg = "white")
}

plot_one("RC", "panPheWAS_RC_direct.png",
         "Direct effect of remnant cholesterol, pan-system MVMR", ycap = NULL, nlab = 15)
plot_one("LDL-C", "panPheWAS_LDLC_direct.png",
         "Direct effect of LDL cholesterol, pan-system MVMR", ycap = 45, nlab = 20)

## ------------------------------ Forest plot --------------------------------
sig <- prim[p_bh_all < 0.05]
if (nrow(sig)) {
  sig[, label := paste0(phenocode, " [", SYSTEM_LABEL_EN[as.character(system)], "]")]
  sig <- sig[order(exposure, OR)]
  sig[, y := seq_len(.N)]
  p <- ggplot(sig, aes(x = OR, y = y, colour = exposure)) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.4) +
    geom_pointrange(aes(xmin = OR_lcl95, xmax = OR_uci95), size = 0.35) +
    scale_y_continuous(breaks = sig$y, labels = sig$label, expand = c(0.02, 0.6)) +
    scale_x_log10() +
    facet_wrap(~ exposure, scales = "free_y", ncol = 2) +
    labs(x = "OR per 1-unit genetically predicted exposure (95% CI)", y = NULL,
         title = "FDR-significant direct effects across ten FinnGen R13 disease systems",
         subtitle = paste0("Multivariable MR conditioning on the other lipid exposure; ",
                           "remnant cholesterol: 0 of ", uniqueN(prim$phenocode),
                           " endpoints FDR-significant, so only LDL-C is shown")) +
    theme_bw(base_size = 9) +
    theme(legend.position = "none", panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"))
  ggsave(file.path(FIG, "panMVMR_forest_FDR.png"), p,
         width = 11, height = max(4, 0.22 * nrow(sig) + 2), units = "in",
         dpi = 300, bg = "white")
}

## -------------------------------- Audit ------------------------------------
cat("\nHarmonisation audit:\n")
print(aud[, .(outcomes = .N, median_iv = median(n_harmonized),
              min_iv = min(n_harmonized), max_iv = max(n_harmonized)),
          by = status])

cat("\nInstrument composition:\n")
cat("  total:", nrow(inst), " RC-only:", inst[gws_rc & !gws_ldl, .N],
    " LDL-only:", inst[!gws_rc & gws_ldl, .N], " both:", inst[gws_rc & gws_ldl, .N], "\n")
cat("  palindromic retained:", inst[palindromic == TRUE, .N],
    "(ambiguous margin <0.10:", inst[orientation_flag == "palindromic_ambiguous", .N], ")\n")
cat("Wrote figures to", FIG, "\n")
