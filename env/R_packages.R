# R dependencies. Run with: Rscript env/R_packages.R
pkgs <- c(
  "data.table", "ieugwasr", "TwoSampleMR", "MendelianRandomization",
  "MRPRESSO", "tidyr", "dplyr", "ggplot2", "cowplot", "openxlsx"
)
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  cat("All R packages are already installed.\n")
}
