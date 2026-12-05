#!/usr/bin/env Rscript
# =============================================================================
# Prepare and summarize the WebCSEA single-cell enrichment job.
#
# WebCSEA is a web service (https://bioinfo.uth.edu/webcsea/). This script
# writes the gene-list input, prints the exact upload instructions, and once
# the result ZIP has been placed in data/, summarizes the significance counts.
# =============================================================================
root <- Sys.getenv("RC_ROOT", ".")
input <- file.path(root, "data", "FLAMES_v2_80_genes.txt")
out_dir <- file.path(root, "results", "webcsea")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

genes <- readLines(input)
genes <- genes[nzchar(genes)]
writeLines(genes, file.path(out_dir, "WebCSEA_input.txt"))

cat("Upload this file to https://bioinfo.uth.edu/webcsea/\n")
cat("  ", file.path(out_dir, "WebCSEA_input.txt"), "\n", sep = "")
cat("Use background = all expressed genes, species = human, and download the ZIP.\n")
cat("Save the ZIP as data/WebCSEA_result.zip, then rerun this script.\n")

zipfile <- file.path(root, "data", "WebCSEA_result.zip")
if (!file.exists(zipfile)) quit(save = "no")

unzip(zipfile, exdir = out_dir)
tbl_file <- list.files(out_dir, pattern = "All_tissue_cell_type.*\\.txt$",
                       recursive = TRUE, full.names = TRUE)[1]
if (is.na(tbl_file)) stop("WebCSEA all-cell-type table not found in the ZIP.")

tab <- read.delim(tbl_file, check.names = FALSE)
pcol <- "input_list_combined_p"
n <- nrow(tab)
bonf <- 0.05 / n
sig <- tab[tab[[pcol]] < bonf, ]
cat("cell types:", n, " Bonferroni:", bonf, "\n")
cat("passing Bonferroni:", nrow(sig), "\n")
if (nrow(sig)) print(sig[, c("Tissue_cell_type_name", pcol)])
write.csv(sig, file.path(out_dir, "WebCSEA_significant.csv"), row.names = FALSE)
