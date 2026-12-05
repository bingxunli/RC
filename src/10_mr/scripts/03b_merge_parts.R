# =============================================================================
#  03b_merge_parts.R  --  Module 3b: merge the parallel chunks and recompute
#                         multiplicity
# -----------------------------------------------------------------------------
#  Purpose
#    The p_bh_system / p_bh_all columns written by 03 are computed inside each
#    chunk, so their denominators are wrong and they must be discarded. This
#    script merges every chunk, moves the three medication/iatrogenic endpoints
#    aside, and recomputes BH and Bonferroni on the full set. Skipping this
#    step makes every downstream FDR number wrong.
#
#  Input
#    output/MVMR_primary_part*.csv
#    output/MVMR_sensitivity_part*.csv
#    output/MVMR_harmonisation_audit_part*.csv
#
#  Output
#    output/MVMR_primary.csv               824 outcomes x 2 exposures (final)
#    output/MVMR_sensitivity.csv           4 sensitivity estimators
#    output/MVMR_harmonisation_audit.csv   per-outcome harmonisation audit
#    output/MVMR_ancillary_endpoints.csv   the 3 excluded endpoints, kept on file
#
#  Run
#    Rscript scripts/03b_merge_parts.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))

.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
PROJ_ROOT <- normalizePath(file.path(dirname(.f), ".."), winslash = "/", mustWork = TRUE)
source(file.path(PROJ_ROOT, "config.R"))

p_files <- Sys.glob(file.path(OUT, "MVMR_primary_part*.csv"))
s_files <- Sys.glob(file.path(OUT, "MVMR_sensitivity_part*.csv"))
a_files <- Sys.glob(file.path(OUT, "MVMR_harmonisation_audit_part*.csv"))
stopifnot(length(p_files) > 0)

prim <- rbindlist(lapply(p_files, fread), fill = TRUE)
sens <- rbindlist(lapply(s_files, fread), fill = TRUE)
aud  <- rbindlist(lapply(a_files, fread), fill = TRUE)

prim <- unique(prim, by = c("exposure", "phenocode"))
sens <- unique(sens, by = c("method", "exposure", "phenocode"))
aud  <- unique(aud,  by = "phenocode")

# ---------------------------------------------------------------------------
# Medication / iatrogenic endpoints are not disease risk; they are the
# consequence of treatment. RX_STATIN gives an LDL-C direct-effect OR of 3.64
# with P = 6.5e-121: buying a statin is a consequence of high LDL-C, so
# reporting it as a finding is circular. Kept on file, excluded from results.
# ---------------------------------------------------------------------------
anc <- prim[phenocode %chin% ANCILLARY]
fwrite(anc, file.path(OUT, "MVMR_ancillary_endpoints.csv"))
prim <- prim[!phenocode %chin% ANCILLARY]
sens <- sens[!phenocode %chin% ANCILLARY]
aud  <- aud[!phenocode %chin% ANCILLARY]
cat("Ancillary endpoints moved aside:", uniqueN(anc$phenocode), "\n")

# ------------------- Recompute multiplicity on the full set -----------------
prim[, p_bh_system   := p.adjust(p, "BH"),         by = .(exposure, system)]
prim[, p_bh_all      := p.adjust(p, "BH"),         by = exposure]
prim[, p_bonf_system := p.adjust(p, "bonferroni"), by = .(exposure, system)]
sens[, p_bh_system   := p.adjust(p, "BH"),         by = .(method, exposure, system)]

fwrite(prim, file.path(OUT, "MVMR_primary.csv"))
fwrite(sens, file.path(OUT, "MVMR_sensitivity.csv"))
fwrite(aud,  file.path(OUT, "MVMR_harmonisation_audit.csv"))

cat("Outcomes with primary estimates:", uniqueN(prim$phenocode), "\n")
cat("Result rows:", nrow(prim), " sensitivity rows:", nrow(sens), "\n")
print(prim[, .(outcomes  = uniqueN(phenocode),
               nominal   = sum(p < 0.05, na.rm = TRUE),
               bh_system = sum(p_bh_system < 0.05, na.rm = TRUE),
               bh_all    = sum(p_bh_all < 0.05, na.rm = TRUE),
               min_p     = signif(min(p, na.rm = TRUE), 3)),
           by = .(system, exposure)][order(system, exposure)])
