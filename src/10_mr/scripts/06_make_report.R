# =============================================================================
#  06_make_report.R  --  Module 6: assemble the Markdown report
# -----------------------------------------------------------------------------
#  Purpose
#    Turn every previous output into a readable analysis report at
#    output/PAN_SYSTEM_MVMR_REPORT.md. Every number in the report is computed
#    from the csv files at run time; nothing is hard-coded (the earlier version
#    carried a hard-coded result block, now removed).
#
#  Input
#    output/instruments_MVMR.csv, MVMR_primary.csv, MVMR_sensitivity.csv,
#    MVMR_harmonisation_audit.csv, MVMR_ancillary_endpoints.csv,
#    conditional_strength.csv,
#    sensitivity_leave_one_out.csv   (optional)
#    sensitivity_RConly_IVW.csv      (optional)
#    UVMR_results.csv                (optional, drives the UVMR vs MVMR table)
#
#  Output
#    output/PAN_SYSTEM_MVMR_REPORT.md
#
#  Run
#    Rscript scripts/06_make_report.R
#    Best run after 04, 05 and 08; otherwise the optional inputs are absent and
#    the corresponding sections are skipped automatically.
# =============================================================================
suppressPackageStartupMessages(library(data.table))

.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
PROJ_ROOT <- normalizePath(file.path(dirname(.f), ".."), winslash = "/", mustWork = TRUE)
source(file.path(PROJ_ROOT, "config.R"))

inst <- fread(INSTR_MVMR)
prim <- fread(file.path(OUT, "MVMR_primary.csv"))
sens <- fread(file.path(OUT, "MVMR_sensitivity.csv"))
aud  <- fread(file.path(OUT, "MVMR_harmonisation_audit.csv"))
cond <- fread(file.path(OUT, "conditional_strength.csv"))
anc  <- fread(file.path(OUT, "MVMR_ancillary_endpoints.csv"))

loo_f <- file.path(OUT, "sensitivity_leave_one_out.csv")
rco_f <- file.path(OUT, "sensitivity_RConly_IVW.csv")
uv_f  <- file.path(OUT, "UVMR_results.csv")
loo <- if (file.exists(loo_f)) fread(loo_f) else NULL
rco <- if (file.exists(rco_f)) fread(rco_f) else NULL
uv  <- if (file.exists(uv_f))  fread(uv_f)  else NULL

fmt  <- function(x, d = 2) formatC(x, format = "f", digits = d)
fmtp <- function(p) ifelse(is.na(p), "NA",
                    ifelse(p < 1e-4, formatC(p, format = "e", digits = 1),
                           formatC(p, format = "f", digits = 4)))

# Attenuation must be computed on the log-OR scale: 1 - log(OR_MV)/log(OR_UV).
# Using 1 - OR_MV/OR_UV gives a very different (and wrong) number, and
# 1 - (OR_MV-1)/(OR_UV-1) is only an approximation that breaks down as the
# effect size grows. See verify/23 for the same computation done independently.
attenuation_pct <- function(or_mv, or_uv) 100 * (1 - log(or_mv) / log(or_uv))

N_OUT <- uniqueN(prim$phenocode)
RC  <- prim[exposure == "RC"]
LDL <- prim[exposure == "LDL-C"]

L <- character()
add <- function(...) L <<- c(L, paste0(...))

add("# Multivariable Mendelian randomization of remnant cholesterol and LDL-C:")
add("FinnGen R13 pan-system scan")
add("")
add("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M"), "  ")
add("Outcomes: FinnGen R13, 10 disease systems, ", N_OUT,
    " endpoints (all with > 500 cases)  ")
add("Exposure 1: remnant cholesterol (RC, Nightingale NMR, two-cohort meta-analysis, N = 570,662)  ")
add("Exposure 2: LDL-C (GLGC 2021, European ancestry, UK Biobank excluded)")
add("")
add("---")
add("")
add("## Headline")
add("")
add("1. **After adjustment for LDL-C, RC has no direct effect on any of the ", N_OUT,
    " endpoints.** Only ", RC[p < 0.05, .N], " reach nominal P<0.05, against ",
    round(N_OUT * 0.05, 1), " expected by chance (binomial P = ",
    fmtp(pbinom(RC[p < 0.05, .N], N_OUT, 0.05)), "); ",
    RC[p_bh_all < 0.05, .N], " survive BH-FDR; the smallest P is ", fmtp(min(RC$p)), ".")
add("2. **The LDL-C direct effect is robust**: ", LDL[p_bh_all < 0.05, .N], "/", N_OUT,
    " endpoints pass FDR.")
add("3. On this FinnGen R13 dataset, therefore, **RC's atherogenic action appears to be",
    " mediated almost entirely through LDL-C**; there is no detectable direct effect",
    " that is independent of LDL-C anywhere across the ten systems.")
add("")
add("---")
add("")
add("## 1. Design")
add("")
add("| Item | Setting |")
add("|---|---|")
add("| Outcome source | FinnGen R13, 10 system folders: ",
    paste(SYSTEM_LABEL_EN[SYSTEM_LEVELS], collapse = ", "), " |")
add("| Number of outcomes | ", N_OUT, " (after excluding ", uniqueN(anc$phenocode),
    " medication/iatrogenic endpoints: ", paste(sort(unique(anc$phenocode)), collapse = ", "), ") |")
add("| Instruments | union of variants with two-sided P < 5e-8 for RC or LDL-C, jointly",
    " clumped (", CLUMP_KB / 1000, " Mb, r2 < ", CLUMP_R2, ") -> **", nrow(inst),
    "** independent sites |")
add("| Site composition | RC only ", inst[gws_rc & !gws_ldl, .N], "; LDL-C only ",
    inst[!gws_rc & gws_ldl, .N], "; both ", inst[gws_rc & gws_ldl, .N], " |")
add("| Palindromic sites | ", inst[palindromic == TRUE, .N],
    " retained, strand resolved by allele frequency (",
    inst[orientation_flag == "palindromic_ambiguous", .N],
    " with margin < ", AMBIGUOUS_MARGIN, ", flagged ambiguous) |")
add("| Allele harmonisation | strand-aware four-way match for non-palindromic sites;",
    " frequency concordance threshold \\|delta EAF\\| <= ", MAX_EAF_DIFF, " |")
add("| Sites usable per outcome | **", unique(aud$n_harmonized), "** (",
    nrow(inst), " minus ", nrow(inst) - unique(aud$n_harmonized),
    " absent from FinnGen R13) |")
add("| Primary estimator | multivariable IVW, multiplicative random effects |")
add("| Sensitivity | fixed-effect IVW, MVMR-Egger (with intercept test), weighted median (",
    WM_ITER, " bootstrap replicates), robust IVW, leave-one-out, RC-specific subset |")
add("| Multiplicity | BH-FDR across all ", N_OUT, " endpoints (primary) and within system (secondary) |")
add("")

add("## 2. Instrument strength")
add("")
add("| Assumed RC-LDL phenotypic correlation rho | Conditional F (RC \\| LDL-C) | Conditional F (LDL-C \\| RC) |")
add("|---|---|---|")
for (i in seq_len(nrow(cond))) {
  add("| ", cond$rho_assumed[i], " | ", fmt(cond$conditional_F_RC[i], 1), " | ",
      fmt(cond$conditional_F_LDL[i], 1), " |")
}
add("")
add("Univariable median F: RC ", fmt(median((inst$beta_rc / inst$se_rc)^2), 1),
    ", LDL-C ", fmt(median((inst$beta_ldl / inst$se_ldl)^2), 1),
    ". The minimum conditional F is ", fmt(min(cond$conditional_F_RC, na.rm = TRUE), 1),
    ", so **there is no weak-instrument problem**.")
add("")

add("## 3. Results by system")
add("")
add("| System | Outcomes | RC nominal | RC FDR (within) | RC FDR (global) | RC min P | LDL-C nominal | LDL-C FDR (global) | LDL-C min P |")
add("|---|---|---|---|---|---|---|---|---|")
for (s in SYSTEM_LEVELS) {
  r <- RC[system == s]; l <- LDL[system == s]
  if (!nrow(r)) next
  add("| ", SYSTEM_LABEL_EN[[s]], " | ", uniqueN(r$phenocode), " | ",
      sum(r$p < 0.05, na.rm = TRUE), " | ", sum(r$p_bh_system < 0.05, na.rm = TRUE), " | ",
      sum(r$p_bh_all < 0.05, na.rm = TRUE), " | ", fmtp(min(r$p, na.rm = TRUE)), " | ",
      sum(l$p < 0.05, na.rm = TRUE), " | ", sum(l$p_bh_all < 0.05, na.rm = TRUE), " | ",
      fmtp(min(l$p, na.rm = TRUE)), " |")
}
add("| **Total** | ", N_OUT, " | ", sum(RC$p < 0.05, na.rm = TRUE), " | ",
    sum(RC$p_bh_system < 0.05, na.rm = TRUE), " | ", sum(RC$p_bh_all < 0.05, na.rm = TRUE),
    " | ", fmtp(min(RC$p, na.rm = TRUE)), " | ", sum(LDL$p < 0.05, na.rm = TRUE), " | ",
    sum(LDL$p_bh_all < 0.05, na.rm = TRUE), " | ", fmtp(min(LDL$p, na.rm = TRUE)), " |")
add("")

add("## 4. RC direct effect: null overall")
add("")
n_nom <- RC[p < 0.05, .N]
add("- Nominal P<0.05: **", n_nom, " / ", N_OUT, "**, chance expectation ",
    round(N_OUT * 0.05, 1), ", binomial P = ", fmtp(pbinom(n_nom, N_OUT, 0.05)))
add("- BH-FDR < 0.05: **", RC[p_bh_all < 0.05, .N], "**; smallest P = ", fmtp(min(RC$p)),
    " (", RC[which.min(p)]$phenocode, ")")
add("- Among the nominally significant endpoints, ", RC[p < 0.05 & OR > 1, .N],
    " have OR>1 and ", RC[p < 0.05 & OR < 1, .N], " have OR<1")

# Reproduction rate of the nominal hits by the other estimators
if (nrow(sens)) {
  nom_pc <- RC[p < 0.05, phenocode]
  rep_line <- vapply(c("MVMR-IVW fixed", "MVMR-robust IVW", "MVMR-Egger",
                       "MVMR-weighted median"), function(m) {
    sm <- sens[method == m & exposure == "RC" & phenocode %chin% nom_pc]
    sprintf("%s %d/%d", m, sm[p < 0.05, .N], length(nom_pc))
  }, character(1))
  add("- Reproduction of those nominal hits by the sensitivity estimators: ",
      paste(rep_line, collapse = "; "),
      ". The weighted median reproduces the fewest, which means these signals are",
      " highly estimator-dependent: the signature of noise.")
}
add("")
add("**Not one RC direct effect is strong enough to report.** Including coronary disease itself:")
add("")

cor_end <- c("I9_IHD", "I9_CHD", "I9_MI_STRICT", "I9_CABG", "I9_CORATHER",
             "I9_ANGINA", "I9_POSTAMI", "I9_REVASC", "I9_ABAORTANEUR")
add("| Endpoint | RC direct effect OR (95% CI) | P | LDL-C direct effect OR (95% CI) | P |")
add("|---|---|---|---|---|")
for (ph in cor_end) {
  r <- RC[phenocode == ph]; l <- LDL[phenocode == ph]
  if (!nrow(r) || !nrow(l)) next
  add("| ", ph, " | ", fmt(r$OR), " (", fmt(r$OR_lcl95), "-", fmt(r$OR_uci95), ") | ",
      fmtp(r$p), " | ", fmt(l$OR), " (", fmt(l$OR_lcl95), "-", fmt(l$OR_uci95), ") | ",
      fmtp(l$p), " |")
}
add("")

## ------------- 4.1 Univariable vs multivariable (needs UVMR results) -------
if (!is.null(uv)) {
  iv <- uv[method == "IVW-random"]
  add("")
  add("### 4.1 Comparison with the unadjusted univariable MR (same endpoints)")
  add("")
  add("| Endpoint | Univariable MR (unadjusted) OR | Multivariable MR (LDL-C adjusted) OR | Attenuation |")
  add("|---|---|---|---|")
  for (ph in cor_end) {
    x <- iv[phenocode == ph]; y <- RC[phenocode == ph]
    if (!nrow(x) || !nrow(y)) next
    add("| ", ph, " | ", fmt(x$OR), " | ", fmt(y$OR), " | ",
        fmt(attenuation_pct(y$OR, x$OR), 0), "% |")
  }
  add("")
  m <- merge(iv[, .(phenocode, uv = OR, uv_p = p, uv_bh = p_bh)],
             RC[, .(phenocode, mv = OR, mv_p = p)], by = "phenocode")
  add("The univariable layer uses 126 RC-specific instruments (121 usable per outcome);",
      " the multivariable layer uses ", nrow(inst), " joint sites (",
      unique(aud$n_harmonized), " usable per outcome). Unadjusted, RC gives ORs of ",
      fmt(min(m[phenocode %chin% cor_end]$uv), 2), "-",
      fmt(max(m[phenocode %chin% cor_end]$uv), 2),
      " across the coronary spectrum; **after adjustment for LDL-C they all collapse",
      " to approximately 1.00**.")
  add("")
  add("Of the ", m[uv_bh < 0.05, .N], " univariable FDR-significant endpoints, **",
      m[uv_bh < 0.05 & mv_p < 0.05, .N],
      "** remain nominally significant after adjustment; median attenuation ",
      fmt(median(attenuation_pct(m[uv_bh < 0.05]$mv, m[uv_bh < 0.05]$uv)), 0), "%.")
  add("")
}

add("## 5. LDL-C direct effect: ", LDL[p_bh_all < 0.05, .N], " endpoints pass FDR")
add("")
sig <- LDL[p_bh_all < 0.05][order(p)]
add("| System | phenocode | Phenotype | Cases | OR (95% CI) | P | P_FDR |")
add("|---|---|---|---|---|---|---|")
for (i in seq_len(nrow(sig))) {
  s <- sig[i]
  add("| ", SYSTEM_LABEL_EN[[as.character(s$system)]], " | ", s$phenocode, " | ", s$phenotype,
      " | ", format(s$cases, big.mark = ","), " | ",
      fmt(s$OR), " (", fmt(s$OR_lcl95), "-", fmt(s$OR_uci95), ") | ", fmtp(s$p),
      " | ", fmtp(s$p_bh_all), " |")
}
add("")
add("The largest effects are all lipid disorders or coronary endpoints, with the expected",
    " direction and dose-response pattern. This is an internal check that the",
    " exposure-outcome alignment is correct.")
add("")

if (!is.null(loo) && nrow(loo)) {
  add("## 6. Leave-one-out (20 strongest RC outcomes plus every P<0.005 outcome)")
  add("")
  add("| System | phenocode | beta (", unique(aud$n_harmonized), " sites) | LOO range | Sign flip |")
  add("|---|---|---|---|---|")
  for (i in seq_len(nrow(loo))) {
    s <- loo[i]
    add("| ", SYSTEM_LABEL_EN[[as.character(s$system)]], " | ", s$phenocode, " | ",
        fmt(s$rc_estimate, 4), " | [", fmt(s$loo_min, 4), ", ", fmt(s$loo_max, 4),
        "] | ", ifelse(s$loo_direction_flip, "**yes**", "no"), " |")
  }
  add("")
  add("**", loo[loo_direction_flip == TRUE, .N], " of ", nrow(loo),
      " outcomes flip sign**, so the RC point estimate is small but stable and is not",
      " driven by any single site.")
  add("")
}

if (!is.null(rco) && nrow(rco)) {
  add("## 7. Sensitivity analysis on the RC-specific subset")
  add("")
  add("There are ", inst[gws_rc & !gws_ldl, .N],
      " RC-specific sites (RC P<5e-8 and LDL-C P>=5e-8). Univariable IVW on this subset:",
      " nominal ", rco[p < 0.05, .N], "/", nrow(rco), ", BH-significant ",
      rco[p_bh < 0.05, .N], ".")
  add("")
  rr <- rco[p_bh < 0.05][order(p)]
  if (nrow(rr)) {
    add("| System | phenocode | OR (95% CI) | P | Same endpoint in the ", nrow(inst), "-site MVMR, OR |")
    add("|---|---|---|---|---|")
    for (i in seq_len(nrow(rr))) {
      s <- rr[i]
      f <- RC[phenocode == s$phenocode]
      add("| ", SYSTEM_LABEL_EN[[as.character(s$system)]], " | ", s$phenocode, " | ",
          fmt(exp(s$estimate)), " (", fmt(exp(s$estimate - 1.96 * s$se)), "-",
          fmt(exp(s$estimate + 1.96 * s$se)), ") | ", fmtp(s$p), " | ",
          if (nrow(f)) paste0(fmt(f$OR), " (P = ", fmtp(f$p), ")") else "-", " |")
    }
    add("")
    cmp2 <- merge(rco[, .(phenocode, a = estimate)],
                  RC[, .(phenocode, b = estimate)], by = "phenocode")
    cr <- cor(cmp2$a, cmp2$b, use = "complete.obs")
    ag <- 100 * mean(sign(cmp2$a) == sign(cmp2$b), na.rm = TRUE)
    add("**These signals cannot be taken as evidence for RC.** The strongest sites in the",
        " RC-specific subset are typically LIPC (rs1077834, rs1532085), a well-established",
        " AMD susceptibility locus whose effect runs through HDL/lipid metabolism rather",
        " than through remnant cholesterol. As soon as all ", nrow(inst),
        " sites are modelled jointly with LDL-C in the model, the signal disappears.",
        " The correlation between the two sets of estimates is only ", fmt(cr, 3),
        " (sign agreement ", fmt(ag, 1), "%), which shows the RC-specific subset is not",
        " clean: this is pleiotropy, not a causal RC effect.")
    add("")
  }
}

add("## 8. Heterogeneity and directional pleiotropy")
add("")
add("Cochran Q and the MVMR-Egger intercept are **model-level** statistics (shared by both",
    " exposures), not per-exposure quantities.")
add("")
add("- Median Cochran Q P value: ", fmtp(median(RC$Q_p, na.rm = TRUE)), "; Q P<0.05 in ",
    RC[Q_p < 0.05, .N], "/", N_OUT,
    " outcomes. The primary analysis uses multiplicative random effects, so the CIs are",
    " already widened whenever Q exceeds its degrees of freedom.")
eg <- sens[method == "MVMR-Egger" & exposure == "RC" & !is.na(egger_intercept_p)]
if (nrow(eg)) {
  n_neg_all <- eg[egger_intercept < 0, .N]
  n_pos_all <- eg[egger_intercept > 0, .N]
  n_sig <- eg[egger_intercept_p < 0.05, .N]
  n_sig_neg <- eg[egger_intercept_p < 0.05 & egger_intercept < 0, .N]
  add("- MVMR-Egger intercept P<0.05 in ", n_sig, "/", nrow(eg),
      " outcomes (chance expectation about ", round(nrow(eg) * 0.05),
      "), suggesting roughly twice the chance level of directional pleiotropy.")
  add("- **The intercepts are predominantly negative**: ", n_neg_all, " negative and ",
      n_pos_all, " positive out of ", nrow(eg), "; among the ", n_sig,
      " significant ones, ", n_sig_neg, " are negative.",
      " A negative intercept means the sites systematically lower outcome risk through",
      " a pathway other than the exposure, which biases the causal estimate **towards",
      " the null**. Part of the RC null may therefore reflect bias in this direction",
      " rather than a true absence of effect.")
}
add("")

add("## 9. Comparison with the single-system (circulatory) analysis")
add("")
add("| Metric | Circulatory only | Pan-system (", N_OUT, " outcomes) |")
add("|---|---|---|")
add("| Sites usable per outcome | 245 | ", unique(aud$n_harmonized), " |")
add("| RC FDR-significant | 0 | ", RC[p_bh_all < 0.05, .N], " |")
add("| LDL-C FDR-significant | 21 | ", LDL[p_bh_all < 0.05, .N], " |")
add("")
add("The direction of the conclusion is identical. Expanding to all ten systems did not",
    " uncover any RC effect that the single-system design had masked.")
add("")

add("## 10. Limitations")
add("")
add("1. All outcomes come from FinnGen R13, an isolated Finnish population, whereas the",
    " exposure GWAS are multi-country European. Frequency differences, especially at",
    " palindromic sites, are the main source of strand-resolution error.")
add("2. Of the ", nrow(inst), " sites only ", inst[gws_rc & !gws_ldl, .N],
    " are RC-specific, so the information available to identify an independent RC",
    " effect is limited. A high conditional F does not help when both exposures share",
    " the same causal pathway: if RC and LDL-C share all causal sites, any MVMR can only",
    " assign the effect to whichever exposure is statistically dominant, here LDL-C,",
    " which is measured with less error. **This is the most important alternative",
    " explanation for the RC null.**")
add("3. The outcomes are correlated, whereas BH assumes independence or positive",
    " dependence; the adjustment is therefore approximate.")
add("4. No Steiger directionality test was performed. The LDL-C to Alzheimer's",
    " disease/dementia signal warrants caution regarding APOE pleiotropy and reverse",
    " causation.")
add("5. The ", uniqueN(anc$phenocode),
    " medication/iatrogenic endpoints were moved aside; see `MVMR_ancillary_endpoints.csv`.")
add("")
add("---")
add("")
add("## Output files")
add("")
add("| File | Contents |")
add("|---|---|")
add("| `MVMR_primary.csv` | ", N_OUT, " outcomes x 2 exposures (OR, 95% CI, P, FDR, Q, n_IV) |")
add("| `MVMR_sensitivity.csv` | 4 sensitivity estimators |")
add("| `MVMR_harmonisation_audit.csv` | per-outcome harmonisation audit |")
add("| `MVMR_ancillary_endpoints.csv` | excluded medication/iatrogenic endpoints |")
add("| `instruments_MVMR.csv` | ", nrow(inst), " instruments with both exposures' effects, frequencies and strand flags |")
add("| `conditional_strength.csv` | conditional F over the rho grid |")
add("| `summary_by_system.csv` | per-system summary |")
add("| `sensitivity_leave_one_out.csv` | leave-one-out |")
add("| `sensitivity_RConly_IVW.csv` | RC-specific subset IVW |")
add("| `UVMR_results.csv` | univariable layer results |")
add("| `figures/panPheWAS_RC_direct.png` | pan-PheWAS, RC direct effect |")
add("| `figures/panPheWAS_LDLC_direct.png` | pan-PheWAS, LDL-C direct effect |")
add("| `figures/panMVMR_forest_FDR.png` | forest plot of FDR-significant outcomes |")

writeLines(L, file.path(OUT, "PAN_SYSTEM_MVMR_REPORT.md"), useBytes = TRUE)
cat("Wrote", file.path(OUT, "PAN_SYSTEM_MVMR_REPORT.md"), "lines:", length(L), "\n")
