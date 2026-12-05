#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# rerun_cause_outcomes_v3.R
#   Endpoint-level CAUSE using the rebuilt RC exposure (rc_clean_v2.RDS).
#
#   Differences from v2:
#     * cause() is called on X subset to the RC top variants only, with the
#       cause_data class restored. Passing the full ~8M-SNP merged frame made
#       the grid search hang for hours; the variant subset is all that the
#       model uses anyway (variants = tv).
#     * coarse_grid_patch.R is sourced so the posterior grid refinement does
#       not spend minutes per bin.
#
#   Usage: Rscript rerun_cause_outcomes_v3.R <shard> <n_shards>
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({library(data.table); library(cause)})
WD <- file.path(Sys.getenv("RC_ROOT", "."), "src", "11_cause"); setwd(WD)
source(file.path(WD, "loo_patch.R"))
source(file.path(WD, "coarse_grid_patch.R"))

SHARD <- as.integer(commandArgs(TRUE)[1]); NSHARD <- as.integer(commandArgs(TRUE)[2])
if (is.na(SHARD)) SHARD <- 1L
if (is.na(NSHARD)) NSHARD <- 1L

LOG <- file.path(WD, sprintf("rerun_cause_outcomes_v3_shard%d.log", SHARD))
lg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", file = LOG, append = TRUE)
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n"); flush.console()
}

ALL <- c("E4_LIPOPROT", "E4_HYPERCHOL", "E4_METABOLIA", "E4_HYPERLIPNAS",
         "E4_FH", "E4_LIPOPROTNAS", "E4_FH_IHD", "E4_HYPERLIPMIX",
         "E4_HYPOOSMNAT", "E4_FLUIDELECTRO", "E4_HYPERGLYCER",
         "I9_POSTAMI", "I9_ABAORTANEUR", "I9_CAVS_OPERATED", "I9_IHD",
         "I9_CABG", "I9_CHD", "I9_ANGINA", "I9_CORATHER", "I9_REVASC",
         "I9_ANGIO", "I9_UAP", "I9_MI_STRICT", "I9_AORTANEUR", "I9_VHD",
         "I9_CARDARR", "H7_AMD", "WET_AMD", "DRY_AMD",
         # extra endpoints that were significant only after conditioning on LDL-C
         "H7_CHOROIDRETINA", "H7_MACULADEGEN")
OUTCOMES <- ALL[seq(SHARD, length(ALL), by = NSHARD)]
lg("=== OUTCOME CAUSE v3 shard", SHARD, "/", NSHARD, ":", length(OUTCOMES), "endpoints ===")

rc <- readRDS(file.path(WD, "rc_clean_v2.RDS"))
lg("RC v2 rows:", nrow(rc))
top_vars <- readRDS(file.path(WD, "top_vars_RC_v2.RDS"))
lg("top var pool:", length(top_vars))

for (oc in OUTCOMES) {
 tryCatch({
  rf <- file.path(WD, paste0("cause_v2_RC_", oc, ".RDS"))
  if (file.exists(rf)) { lg("skip (done):", oc); next }
  xf <- file.path(WD, paste0("X_v2_RC_", oc, ".RDS"))
  pf <- file.path(WD, paste0("params_v2_RC_", oc, ".RDS"))
  lg("=== ", oc, " ===")
  if (!file.exists(xf)) {
    hits <- list.files(Sys.getenv("RC_FINNGEN_ROOT",
                                  file.path(Sys.getenv("RC_ROOT", "."), "data", "finngen")),
                       pattern = paste0("^finngen_R13_", oc, "\\.gz$"),
                       recursive = TRUE, full.names = TRUE)
    if (!length(hits)) { lg("NOT FOUND:", oc); next }
    y <- fread(hits[1], showProgress = FALSE, nThread = 4)
    y <- y[, .(snp = rsids, A1 = alt, A2 = ref, beta = beta, se = sebeta)]
    y <- y[!is.na(beta) & !is.na(se) & se > 0 &
             toupper(A1) %in% c("A", "C", "G", "T") &
             toupper(A2) %in% c("A", "C", "G", "T")]
    y <- y[!duplicated(snp)]
    X <- gwas_merge(rc, y, snp_name_cols = c("snp", "snp"),
                    beta_hat_cols = c("beta", "beta"), se_cols = c("se", "se"),
                    A1_cols = c("A1", "A1"), A2_cols = c("A2", "A2"),
                    pval_cols = c(NA, NA), compute_pvals = TRUE)
    saveRDS(X, xf); rm(y); gc()
    lg("merged SNPs:", length(X$snp))
  } else {
    X <- readRDS(xf); lg("cached merged SNPs:", length(X$snp))
  }
  if (!file.exists(pf)) {
    set.seed(100)
    varlist <- sample(X$snp, size = min(200000, length(X$snp)), replace = FALSE)
    params <- est_cause_params(X, varlist, n_iter = 10)
    saveRDS(params, pf); lg("rho:", params$rho)
  } else {
    params <- readRDS(pf); lg("cached rho:", params$rho)
  }
  tv <- intersect(top_vars, X$snp)
  lg("variants used:", length(tv))
  keep <- which(X$snp %in% tv)
  Xs <- as.data.frame(lapply(X, function(z) z[keep]), stringsAsFactors = FALSE)
  class(Xs) <- c("cause_data", "data.frame")
  t0 <- Sys.time()
  res <- cause(X = Xs, param_ests = params, variants = tv, force = TRUE)
  saveRDS(res, rf)
  s <- capture.output(print(summary(res)))
  writeLines(s, file.path(WD, paste0("cause_v2_RC_", oc, "_summary.txt")))
  lg("DONE", oc, "in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min")
  rm(X, Xs, params, res); gc()
 }, error = function(e) {
  lg("ERROR", oc, ":", conditionMessage(e))
  invisible(NULL)
 })
}
lg("=== shard", SHARD, "ALL DONE ===")
