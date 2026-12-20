# Does the paper's central transcriptomic claim hold?
#
# The paper reports 32 genes changed with group size in controls and 19 ("unique")
# in thioridazine-treated embryos, and concludes that "the presence of large numbers
# of conspecifics modifies the transcriptional response to teratogen exposure" and
# that "distinct transcriptional signatures exist for both conditions".
#
# That conclusion compares two separately thresholded lists. Two lists can differ
# while the underlying effects do not: the comparison that the claim needs is the
# interaction (is the 300-vs-100 effect different under thioridazine than under
# control?). This script tests that directly, and asks whether the non-overlap of
# the two lists is more than thresholding noise.

suppressMessages({library(limma); library(edgeR)})
fits <- readRDS("out/fits.rds")
set.seed(1)
sink("out/distinct_signatures.log", split = TRUE)

for (st in c("s25", "s35")) {
  f <- fits[[st]]
  cat("\n################", st, "################\n")
  ctrl <- f$res$control_300v100
  thio <- f$res$thio_300v100
  inter <- f$res$interaction
  g <- rownames(ctrl)
  ctrl <- ctrl[g, ]; thio <- thio[g, ]; inter <- inter[g, ]

  # 1. the interaction test the claim actually requires
  cat("\n1. Interaction (does group-size effect differ by treatment?)\n")
  cat("   genes FDR<0.05:", sum(inter$adj.P.Val < 0.05),
      "  FDR<0.1:", sum(inter$adj.P.Val < 0.1), " of", nrow(inter), "\n")

  # 2. are the two group-size effects correlated across all genes?
  r <- cor(ctrl$logFC, thio$logFC)
  rs <- cor(ctrl$logFC, thio$logFC, method = "spearman")
  cat("\n2. Correlation of the two 300-vs-100 fold changes, all genes\n")
  cat(sprintf("   Pearson r = %.3f   Spearman = %.3f\n", r, rs))
  cat("   (a genuinely distinct signature predicts r near 0)\n")

  # 3. the significant genes in one condition, measured in the other
  sc <- rownames(subset(ctrl, adj.P.Val < 0.05))
  stx <- rownames(subset(thio, adj.P.Val < 0.05))
  if (length(sc) > 1) {
    cat("\n3. The", length(sc), "control-significant genes, under thioridazine\n")
    cat(sprintf("   fold-change correlation: r = %.3f\n",
                cor(ctrl[sc, "logFC"], thio[sc, "logFC"])))
    cat(sprintf("   same direction: %d of %d\n",
                sum(sign(ctrl[sc, "logFC"]) == sign(thio[sc, "logFC"])), length(sc)))
    cat(sprintf("   median |logFC| control %.2f vs thio %.2f\n",
                median(abs(ctrl[sc, "logFC"])), median(abs(thio[sc, "logFC"]))))
    cat(sprintf("   of these, nominally p<0.05 under thioridazine too: %d\n",
                sum(thio[sc, "P.Value"] < 0.05)))
    cat(sprintf("   interaction FDR<0.05 for any of them: %d\n",
                sum(inter[sc, "adj.P.Val"] < 0.05)))
  }
  if (length(stx) > 1) {
    cat("\n   The", length(stx), "thio-significant genes, under control\n")
    cat(sprintf("   fold-change correlation: r = %.3f\n",
                cor(thio[stx, "logFC"], ctrl[stx, "logFC"])))
    cat(sprintf("   same direction: %d of %d\n",
                sum(sign(thio[stx, "logFC"]) == sign(ctrl[stx, "logFC"])), length(stx)))
    cat(sprintf("   of these, nominally p<0.05 under control too: %d\n",
                sum(ctrl[stx, "P.Value"] < 0.05)))
    cat(sprintf("   interaction FDR<0.05 for any of them: %d\n",
                sum(inter[stx, "adj.P.Val"] < 0.05)))
  }

  # 4. is zero overlap surprising? expected overlap if the two lists were
  #    independent draws of their observed sizes from the tested genes
  if (length(sc) > 0 && length(stx) > 0) {
    n <- nrow(ctrl)
    exp_ov <- length(sc) * length(stx) / n
    p_any <- 1 - phyper(0, length(sc), n - length(sc), length(stx))
    cat("\n4. Non-overlap of the two lists\n")
    cat(sprintf("   observed overlap: %d\n", length(intersect(sc, stx))))
    cat(sprintf("   expected if independent: %.3f genes\n", exp_ov))
    cat(sprintf("   P(at least one shared | independent) = %.3f\n", p_any))
    cat("   => zero overlap is the expected outcome for lists this small;\n")
    cat("      it is not evidence that the signatures differ.\n")
  }
}
sink()
