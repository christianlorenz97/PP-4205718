# Install missing packages
options(repos = c(CRAN = "https://cloud.r-project.org"))
cran <- c("vegan", "permute", "ggplot2", "patchwork", "BiocManager")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) install.packages(missing)
if (!requireNamespace("ALDEx2", quietly=TRUE)) BiocManager::install("ALDEx2", ask=FALSE, update=FALSE)
stopifnot(all(vapply(c(cran,"ALDEx2"), requireNamespace, logical(1), quietly=TRUE)))
message("Dependencies ready. Run Microbiome_analysis.R from the repository root.")
