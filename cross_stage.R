# The paper's stage conclusion: no transcriptional impact by stage 25, a small
# set of changes by stage 35. If that is a developmental timing effect rather
# than a difference in statistical power, the genes that respond to group size at
# stage 35 should show no group-size response at stage 25.
#
# Tested here on the gene sets themselves, which does not depend on per-gene
# significance and so is far better powered than the per-gene tests.

suppressMessages({library(limma)})
fits <- readRDS("out/fits.rds")
set.seed(1)
sink("out/cross_stage.log", split = TRUE)

c25 <- fits$s25$res$control_300v100
c35 <- fits$s35$res$control_300v100
t25 <- fits$s25$res$thio_300v100
t35 <- fits$s35$res$thio_300v100
common <- intersect(rownames(c25), rownames(c35))
cat("genes tested at both stages:", length(common), "\n")

check <- function(a25, a35, lab) {
  sig35 <- rownames(subset(a35, adj.P.Val < 0.05))
  sig35 <- intersect(sig35, common)
  cat("\n---", lab, "---\n")
  cat("stage-35 significant genes also tested at stage 25:", length(sig35), "\n")
  if (length(sig35) < 3) return(invisible(NULL))
  fc25 <- a25[sig35, "logFC"]; fc35 <- a35[sig35, "logFC"]
  cat(sprintf("  their stage-25 fold changes: median %.3f, mean %.3f\n",
              median(fc25), mean(fc25)))
  cat(sprintf("  same direction at stage 25: %d of %d\n",
              sum(sign(fc25) == sign(fc35)), length(sig35)))
  cat(sprintf("  correlation of stage-25 and stage-35 fold changes: r = %.3f\n",
              cor(fc25, fc35)))
  # is the set shifted at stage 25 relative to all other genes?
  bg <- setdiff(common, sig35)
  w <- wilcox.test(a25[sig35, "logFC"] * sign(fc35),
                   a25[bg, "logFC"] * sample(c(-1, 1), length(bg), TRUE))
  cat(sprintf("  direction-aligned shift vs background: p = %.3f\n", w$p.value))
  cat(sprintf("  nominally p<0.05 at stage 25: %d of %d (expected by chance %.1f)\n",
              sum(a25[sig35, "P.Value"] < 0.05), length(sig35), 0.05 * length(sig35)))
  # competitive gene-set test, direction-aware
  idx <- list(set = which(common %in% sig35))
  st <- geneSetTest(idx$set, a25[common, "t"] * sign(a35[common, "logFC"]),
                    alternative = "up")
  cat(sprintf("  geneSetTest (set up at stage 25, direction-aligned): p = %.3f\n", st))
}

check(c25, c35, "control 300 vs 100")
check(t25, t35, "thioridazine 300 vs 100")

cat("\n--- overall correlation of the group-size effect between stages ---\n")
cat(sprintf("control: r = %.3f\n", cor(c25[common, "logFC"], c35[common, "logFC"])))
cat(sprintf("thio   : r = %.3f\n", cor(t25[common, "logFC"], t35[common, "logFC"])))
sink()
