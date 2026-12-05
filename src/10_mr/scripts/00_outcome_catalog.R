# =============================================================================
#  00_outcome_catalog.R  --  Module 0: outcome inventory (first step of the run)
# -----------------------------------------------------------------------------
#  Purpose
#    Enumerate every outcome file under the ten FinnGen R13 disease-system
#    directories, join it to the manifest, and keep outcomes with more than
#    500 cases and at least one control. Writes:
#      output/outcome_catalog.csv   all outcomes + eligibility + exclusion reason
#      output/outcome_files.tsv     system / phenocode / absolute path, eligible
#
#  Dependencies
#    R >= 4.1, data.table
#    Input: <FINNGEN_ROOT>/finngen_R13_manifest.tsv.txt
#           <FINNGEN_ROOT>/<system>/finngen_R13_<phenocode>.gz
#
#  Run
#    Rscript scripts/00_outcome_catalog.R
#
#  Downstream
#    01a / 01b / 02 / 03 / 07 all read outcome_catalog.csv and outcome_files.tsv
# =============================================================================
suppressPackageStartupMessages(library(data.table))

.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
PROJ_ROOT <- normalizePath(file.path(dirname(.f), ".."), winslash = "/", mustWork = TRUE)
source(file.path(PROJ_ROOT, "config.R"))

# --- Enumerate outcome files under the ten system directories ---------------
manifest <- fread(MANIFEST, sep = "\t")
manifest[, phenocode := as.character(phenocode)]

rows <- rbindlist(lapply(SYSTEMS, function(s) {
  d <- file.path(FINNGEN_ROOT, s)
  if (!dir.exists(d)) {
    warning("system folder not found: ", d)
    return(NULL)
  }
  f <- list.files(d, pattern = "^finngen_R13_.*\\.gz$", full.names = TRUE)
  data.table(system = s,
             local_file = normalizePath(f, winslash = "/"),
             phenocode = sub("^finngen_R13_(.*)\\.gz$", "\\1", basename(f)))
}))
cat("Local files found:", nrow(rows), "\n")

# --- Join to the manifest ---------------------------------------------------
rows <- merge(rows,
              manifest[, .(phenocode, phenotype, category, num_cases, num_controls)],
              by = "phenocode", all.x = TRUE, sort = FALSE)
cat("Files without a manifest row:", rows[is.na(num_cases), .N], "\n")
if (rows[is.na(num_cases), .N]) print(rows[is.na(num_cases), .(system, phenocode)])

# When a phenocode appears in several folders, keep the first entry in SYSTEMS
rows[, dup_system := duplicated(phenocode)]
cat("Phenocodes duplicated across folders:", rows[dup_system == TRUE, .N], "\n")
rows <- rows[dup_system == FALSE]

# --- Eligibility ------------------------------------------------------------
rows[, `:=`(cases = as.integer(num_cases), controls = as.integer(num_controls))]
rows[, total_n := cases + controls]
rows[, eligible := !is.na(cases) & cases > MIN_CASES & !is.na(controls) & controls >= 1L]
rows[, exclusion := fifelse(eligible, "included",
                     fifelse(is.na(cases), "no manifest row",
                             "cases <= 500 or no controls"))]

setorder(rows, system, phenocode)
fwrite(rows, CATALOG)

cat("\nPer-system outcome counts (eligible / present):\n")
print(rows[, .(present = .N, eligible = sum(eligible)), by = system][order(-eligible)])
cat("\nTotal eligible outcomes:", rows[eligible == TRUE, .N], "\n")
cat("Cases range:", min(rows[eligible == TRUE, cases]), "-",
    max(rows[eligible == TRUE, cases]), "\n")

# --- Write the manifest consumed by the shell extractor ---------------------
fwrite(rows[eligible == TRUE, .(system, phenocode, local_file)],
       OUTCOME_FILES, sep = "\t", col.names = FALSE)
cat("Wrote", OUTCOME_FILES, "\n")
