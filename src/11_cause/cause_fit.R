#!/usr/bin/env Rscript
# Fit CAUSE on the reduced variant set with an accelerated grid refinement.
suppressPackageStartupMessages({library(data.table); library(cause)})
WD <- file.path(Sys.getenv("RC_ROOT", "."), "src", "11_cause"); setwd(WD)
source(file.path(WD, "loo_patch.R"))
source(file.path(WD, "coarse_grid_patch.R"))
LOG <- file.path(WD, "cause_fit_v2.log")
lg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", file = LOG, append = TRUE)
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n"); flush.console()
}
X <- readRDS(file.path(WD, "X_RC_LDL_woUKB_v2.RDS"))
params <- readRDS(file.path(WD, "params_RC_LDL_woUKB_v2.RDS"))
tv <- intersect(readRDS(file.path(WD, "top_vars_RC_v2.RDS")), X$snp)
keep <- which(X$snp %in% tv)
Xs <- as.data.frame(lapply(X, function(z) z[keep]), stringsAsFactors = FALSE)
class(Xs) <- c("cause_data", "data.frame")
lg("reduced X:", nrow(Xs), " rho:", params$rho)

lg("fitting ...")
res <- cause(X = Xs, param_ests = params, variants = tv, force = TRUE)
saveRDS(res, file.path(WD, "cause_RC_LDL_woUKB_v2_result.RDS"))
s <- capture.output(print(summary(res)))
writeLines(s, file.path(WD, "cause_RC_LDL_woUKB_v2_summary.txt"))
cat(s, sep = "\n")
lg("DONE")
