# Installs what the reanalysis needs into ./Rlib
dir.create("Rlib", showWarnings = FALSE)
.libPaths("Rlib")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
BiocManager::install(c("limma", "edgeR"), ask = FALSE, update = FALSE, lib = "Rlib")
