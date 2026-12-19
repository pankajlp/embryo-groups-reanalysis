# Reproduction of the RNA-seq analysis in
# Kuchling / Levin et al., "Embryos assist morphogenesis of others through calcium
# and ATP signaling mechanisms in collective teratogen resistance",
# Nat Commun 15, 525 (2024). doi:10.1038/s41467-023-44522-2
# Data: GSE245780 (stage 25) and GSE245781 (stage 35), SuperSeries GSE245782.
#
# Paper's stated pipeline (Methods, "NGS analysis"):
#   filter genes at < 1.8 CPM in fewer than 3 samples -> "21,720 genes after filtering"
#   TMM normalisation -> voom -> limma
# Paper's stated results:
#   stage 25: no genes pass FDR correction in either comparison
#   stage 35: 32 genes FDR<0.05 for control 300 vs 100
#             19 genes for thioridazine-treated 300 vs 100

suppressMessages({library(limma); library(edgeR)})
dir.create("out", showWarnings = FALSE)
sink("out/reproduce.log", split = TRUE)

read_counts <- function(path) {
  m <- read.delim(gzfile(path), row.names = 1, check.names = FALSE)
  colnames(m) <- gsub("^rsem/|\\.genes\\.results$", "", colnames(m))
  as.matrix(m)
}

# ---- sample annotation -------------------------------------------------
# stage 25 columns: ControlLarge{A,B,C} ControlSmall{A,B,C} ThioLarge{A,B,C} ThioSmall{A,B,C}
# stage 35 columns: ContThio100{A,B,C} ContThio300{A,B,C} Thio100{A,B,C} Thio300{A,B,C}
# "large" = 300 embryos, "small" = 100 embryos (Results + GEO sample titles).
annotate <- function(cn) {
  treat <- ifelse(grepl("^Cont", cn), "control", "thio")
  size  <- ifelse(grepl("Large|300", cn), "n300", "n100")
  data.frame(sample = cn, treat = factor(treat, c("control", "thio")),
             size = factor(size, c("n100", "n300")),
             grp = factor(paste(treat, size, sep = "_")), row.names = cn)
}

analyse <- function(counts, label) {
  meta <- annotate(colnames(counts))
  cat("\n=====", label, "=====\n")
  print(table(meta$treat, meta$size))

  d <- DGEList(counts = round(counts))
  # paper: "Low-expressing genes (threshold of 1.8 counts per million in at least
  # 3 samples) were filtered out, leaving a total of 21,720 genes after filtering."
  keep <- rowSums(cpm(d) > 1.8) >= 3
  cat("genes before filtering:", nrow(d), "\n")
  cat("genes after filtering :", sum(keep), "  (paper: 21,720)\n")
  d <- d[keep, , keep.lib.sizes = FALSE]
  d <- calcNormFactors(d, method = "TMM")
  cat("TMM factors:", paste(sprintf("%.3f", d$samples$norm.factors), collapse = " "), "\n")

  # --- the paper's analysis: 300 vs 100 tested separately within each treatment
  design <- model.matrix(~ 0 + grp, data = meta)
  colnames(design) <- levels(meta$grp)
  v <- voom(d, design)
  fit <- lmFit(v, design)
  cm <- makeContrasts(
    control_300v100 = control_n300 - control_n100,
    thio_300v100    = thio_n300    - thio_n100,
    interaction     = (thio_n300 - thio_n100) - (control_n300 - control_n100),
    thio_effect     = (thio_n300 + thio_n100) / 2 - (control_n300 + control_n100) / 2,
    levels = design)
  fit2 <- eBayes(contrasts.fit(fit, cm))

  res <- list()
  for (cn in colnames(cm)) {
    tt <- topTable(fit2, coef = cn, number = Inf, sort.by = "P")
    res[[cn]] <- tt
    cat(sprintf("%-16s FDR<0.05: %5d   FDR<0.1: %5d   p<0.05: %5d\n",
                cn, sum(tt$adj.P.Val < 0.05), sum(tt$adj.P.Val < 0.1),
                sum(tt$P.Value < 0.05)))
    write.csv(tt, sprintf("out/%s_%s.csv", label, cn))
  }
  invisible(list(dge = d, meta = meta, res = res, fit = fit2))
}

s25 <- analyse(read_counts("data/GSE245780_rsem_gene_counts.tsv.gz"), "stage25")
s35 <- analyse(read_counts("data/GSE245781_rsem_gene_counts.tsv.gz"), "stage35")

# ---- overlap between the two "unique" gene sets at stage 35 -------------
g_ctrl <- rownames(subset(s35$res$control_300v100, adj.P.Val < 0.05))
g_thio <- rownames(subset(s35$res$thio_300v100,    adj.P.Val < 0.05))
cat("\n--- stage 35 gene sets (FDR < 0.05) ---\n")
cat("control 300v100:", length(g_ctrl), "genes\n")
cat("thio    300v100:", length(g_thio), "genes\n")
cat("shared          :", length(intersect(g_ctrl, g_thio)), "\n")
cat("control only    :", length(setdiff(g_ctrl, g_thio)), "\n")
cat("thio only       :", length(setdiff(g_thio, g_ctrl)), "\n")
writeLines(g_ctrl, "out/stage35_control_genes.txt")
writeLines(g_thio, "out/stage35_thio_genes.txt")

saveRDS(list(s25 = s25, s35 = s35), "out/fits.rds")
sink()
