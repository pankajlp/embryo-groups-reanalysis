# Does the group-size signature look like a difference in developmental progression?
#
# Section 5 of FINDINGS.md noted that the 32 genes responding to group size at
# stage 35 (ribosomal proteins, liver/plasma proteins) are among the most
# stage-dependent transcripts in the frog embryo, and that a small difference in
# developmental progression between the 100- and 300-embryo cohorts would look
# much the same. That alternative is testable: if the 300-embryo cohort is
# slightly further along, the genes it moves should move the same way along the
# stage 25 -> stage 35 developmental axis.
#
# IMPORTANT CAVEAT, stated here and in FINDINGS.md: the two stages were deposited
# as separate series and run as separate batches, so the "developmental axis"
# measured below is a stage effect confounded with a batch effect. This test can
# therefore support or fail to support the progression alternative, but it cannot
# prove it.

suppressMessages({library(limma); library(edgeR)})
set.seed(1)
sink("out/dev_axis.log", split = TRUE)

read_counts <- function(path) {
  m <- read.delim(gzfile(path), row.names = 1, check.names = FALSE)
  colnames(m) <- gsub("^rsem/|\\.genes\\.results$", "", colnames(m))
  as.matrix(m)
}
c25 <- read_counts("data/GSE245780_rsem_gene_counts.tsv.gz")
c35 <- read_counts("data/GSE245781_rsem_gene_counts.tsv.gz")

common <- intersect(rownames(c25), rownames(c35))
cat("genes present in both series:", length(common), "\n")
counts <- cbind(round(c25[common, ]), round(c35[common, ]))
cn <- colnames(counts)
meta <- data.frame(
  sample = cn,
  stage  = factor(c(rep("s25", ncol(c25)), rep("s35", ncol(c35))), c("s25", "s35")),
  treat  = factor(ifelse(grepl("^Cont", cn), "control", "thio"), c("control", "thio")),
  size   = factor(ifelse(grepl("Large|300", cn), "n300", "n100"), c("n100", "n300")),
  row.names = cn)
meta$grp <- factor(paste(meta$stage, meta$treat, meta$size, sep = "_"))
print(table(meta$stage, meta$treat, meta$size))

d <- DGEList(counts = counts)
keep <- rowSums(cpm(d) > 1.8) >= 3
cat("genes after the paper's filter, applied jointly:", sum(keep), "\n")
d <- d[keep, , keep.lib.sizes = FALSE]
d <- calcNormFactors(d, method = "TMM")

design <- model.matrix(~ 0 + grp, data = meta)
colnames(design) <- levels(meta$grp)
v <- voom(d, design)
fit <- lmFit(v, design)
cm <- makeContrasts(
  # the developmental axis: stage 35 vs stage 25, untreated embryos only
  dev_axis = (s35_control_n100 + s35_control_n300) / 2 -
             (s25_control_n100 + s25_control_n300) / 2,
  # the group-size effect at stage 35, untreated embryos (the paper's 32 genes)
  size35   = s35_control_n300 - s35_control_n100,
  # the same at stage 25
  size25   = s25_control_n300 - s25_control_n100,
  levels = design)
fit2 <- eBayes(contrasts.fit(fit, cm))

dev  <- topTable(fit2, coef = "dev_axis", number = Inf, sort.by = "none")
s35c <- topTable(fit2, coef = "size35",   number = Inf, sort.by = "none")
s25c <- topTable(fit2, coef = "size25",   number = Inf, sort.by = "none")
stopifnot(identical(rownames(dev), rownames(s35c)))
cat("\ndevelopmental axis: genes FDR<0.05:", sum(dev$adj.P.Val < 0.05),
    "of", nrow(dev), "\n")
write.csv(data.frame(gene = rownames(dev), dev_logFC = dev$logFC,
                     dev_FDR = dev$adj.P.Val, size35_logFC = s35c$logFC,
                     size25_logFC = s25c$logFC),
          "out/dev_axis_logFC.csv", row.names = FALSE)

# ---- 1. the paper's 32 genes against the developmental axis -------------
g32 <- readLines("out/stage35_control_genes.txt")
g32 <- intersect(g32, rownames(dev))
cat("\n--- the 32 group-size genes, of which", length(g32), "are testable here ---\n")
in32 <- rownames(dev) %in% g32
cat("median dev-axis logFC, the 32 genes:", sprintf("%.3f", median(dev$logFC[in32])), "\n")
cat("median dev-axis logFC, all others  :", sprintf("%.3f", median(dev$logFC[!in32])), "\n")
up_dev <- sum(dev$logFC[in32] > 0)
cat("of the", length(g32), "genes,", up_dev, "rise from stage 25 to stage 35\n")
cat("of these,", sum(s35c$logFC[in32] > 0), "are up in the 300-embryo group\n")
agree <- sum(sign(dev$logFC[in32]) == sign(s35c$logFC[in32]))
cat("same direction on both axes:", agree, "of", length(g32),
    sprintf(" (binomial p = %.3g)\n", binom.test(agree, length(g32))$p.value))
ct <- cor.test(dev$logFC[in32], s35c$logFC[in32], method = "spearman", exact = FALSE)
cat(sprintf("Spearman(dev axis, group-size effect) on the 32: rho = %.3f, p = %.3g\n",
            ct$estimate, ct$p.value))
cat("geneSetTest, the 32 genes within the dev-axis ranking (up):",
    sprintf("%.3g\n", geneSetTest(in32, dev$t, alternative = "up")))

# an abundance-matched null: ribosomal and yolk transcripts are both highly
# expressed and strongly stage-dependent, so compare against random gene sets
# drawn from the same expression decile rather than from all genes.
aveexpr <- dev$AveExpr
dec <- cut(aveexpr, quantile(aveexpr, 0:10 / 10), include.lowest = TRUE, labels = FALSE)
tab <- table(dec[in32])
draw_matched <- function() {
  idx <- unlist(lapply(names(tab), function(k)
    sample(which(dec == as.integer(k) & !in32), tab[[k]])))
  idx
}
nperm <- 2000
obs <- median(dev$logFC[in32])
null_med <- replicate(nperm, median(dev$logFC[draw_matched()]))
cat(sprintf("\nabundance-matched null (%d draws): median dev-axis logFC %.3f observed vs %.3f expected\n",
            nperm, obs, median(null_med)))
cat(sprintf("  middle 95%% of the null: %.3f to %.3f; permutation p = %.3f\n",
            quantile(null_med, 0.025), quantile(null_med, 0.975),
            (1 + sum(abs(null_med - median(null_med)) >= abs(obs - median(null_med)))) / (nperm + 1)))

# ---- 2. the same test genome-wide -------------------------------------
cat("\n--- genome-wide, all", nrow(dev), "genes ---\n")
ctall <- cor.test(dev$logFC, s35c$logFC, method = "spearman", exact = FALSE)
cat(sprintf("Spearman(dev axis, group-size effect at stage 35): rho = %.3f, p = %.3g\n",
            ctall$estimate, ctall$p.value))
ct25 <- cor.test(dev$logFC, s25c$logFC, method = "spearman", exact = FALSE)
cat(sprintf("Spearman(dev axis, group-size effect at stage 25): rho = %.3f, p = %.3g\n",
            ct25$estimate, ct25$p.value))

# ---- 3. score each stage-35 control sample on the developmental axis ----
# If the 300-embryo cohort really is further along, its three samples should
# score higher on the stage axis than the three 100-embryo samples. The
# signature comes from the comparison that defines the axis, so this is not
# independent evidence; it is reported because it is the form a reader would
# ask for, and because with 3 vs 3 the strongest possible result is p = 0.1.
ord <- order(dev$adj.P.Val, -abs(dev$logFC))
sig <- rownames(dev)[ord][seq_len(200)]
cat("\ndevelopmental signature: top", length(sig), "genes on the stage axis\n")
s35only <- which(meta$stage == "s35" & meta$treat == "control")
E <- v$E[sig, s35only]                       # scale within the six samples only
z <- t(scale(t(E)))
score <- colMeans(z * sign(dev$logFC[match(sig, rownames(dev))]), na.rm = TRUE)
df <- data.frame(sample = meta$sample[s35only], size = meta$size[s35only],
                 score = round(score, 3), row.names = NULL)
print(df[order(-df$score), ])
cat("Wilcoxon 300 vs 100 on the stage-35 controls: p =",
    sprintf("%.3f  (the smallest attainable value is 0.100)\n",
            wilcox.test(score ~ size, data = df)$p.value))
write.csv(df, "out/dev_axis_sample_scores.csv", row.names = FALSE)
sink()
