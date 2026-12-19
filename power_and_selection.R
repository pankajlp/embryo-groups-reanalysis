# Two follow-up checks.
#
# A. Is the r = -0.80 among the 32 control-significant genes real, or what
#    selecting on one contrast produces by itself? Tested by permuting the
#    group-size labels within each treatment and repeating the whole selection.
#
# B. The paper concludes that "by stage 25, the mechanisms implementing CEMA have
#    not had a significant impact on gene expression profiles". With n = 3 per
#    group, zero significant genes may instead reflect less power at stage 25.
#    Compared here: sequencing depth, biological coefficient of variation, and
#    the effect size each stage could have detected.

suppressMessages({library(limma); library(edgeR)})
fits <- readRDS("out/fits.rds")
sink("out/power_and_selection.log", split = TRUE)
set.seed(1)

# ---------- A. selection artifact ----------
cat("A. Is the negative correlation among selected genes a selection artifact?\n\n")
f <- fits$s35
d <- f$dge; meta <- f$meta

run_once <- function(size_lab) {
  m <- meta; m$size <- size_lab
  m$grp <- factor(paste(m$treat, m$size, sep = "_"))
  design <- model.matrix(~ 0 + grp, data = m)
  colnames(design) <- levels(m$grp)
  v <- voom(d, design)
  fit <- lmFit(v, design)
  cm <- makeContrasts(c = control_n300 - control_n100,
                      t = thio_n300 - thio_n100, levels = design)
  fit2 <- eBayes(contrasts.fit(fit, cm))
  tc <- topTable(fit2, coef = "c", number = Inf, sort.by = "none")
  tt <- topTable(fit2, coef = "t", number = Inf, sort.by = "none")
  sel <- which(tc$adj.P.Val < 0.05)
  if (length(sel) < 3) sel <- order(tc$P.Value)[1:32]  # match observed list size
  c(n_sig = sum(tc$adj.P.Val < 0.05),
    r = cor(tc$logFC[sel], tt$logFC[sel]))
}

obs <- run_once(meta$size)
cat(sprintf("observed: %d control-significant genes, r = %.3f\n\n",
            obs["n_sig"], obs["r"]))

perm <- t(replicate(200, {
  s <- meta$size
  for (tr in levels(meta$treat)) {
    i <- which(meta$treat == tr)
    s[i] <- sample(s[i])
  }
  run_once(s)
}))
cat("200 permutations of the group-size labels (within treatment):\n")
cat(sprintf("  control-significant genes: median %.0f, 95th pct %.0f, max %.0f\n",
            median(perm[, "n_sig"]), quantile(perm[, "n_sig"], .95), max(perm[, "n_sig"])))
cat(sprintf("  r among selected genes: median %.3f, 2.5-97.5%%: %.3f to %.3f\n",
            median(perm[, "r"]), quantile(perm[, "r"], .025), quantile(perm[, "r"], .975)))
cat(sprintf("  permutations with r <= observed (%.3f): %d of 200  (p = %.3f)\n",
            obs["r"], sum(perm[, "r"] <= obs["r"]), mean(perm[, "r"] <= obs["r"])))
cat(sprintf("  permutations with >= %d significant genes: %d of 200 (p = %.3f)\n",
            obs["n_sig"], sum(perm[, "n_sig"] >= obs["n_sig"]),
            mean(perm[, "n_sig"] >= obs["n_sig"])))

# ---------- B. power at stage 25 vs stage 35 ----------
cat("\n\nB. Was stage 25 simply less powered than stage 35?\n\n")
for (st in c("s25", "s35")) {
  dd <- fits[[st]]$dge
  mm <- fits[[st]]$meta
  dd <- estimateDisp(dd, model.matrix(~ grp, data = mm), robust = TRUE)
  cat(sprintf("%s: genes tested %5d | median library %6.1fM | BCV %.3f\n",
              st, nrow(dd), median(dd$samples$lib.size) / 1e6,
              sqrt(dd$common.dispersion)))
  tt <- fits[[st]]$res$control_300v100
  cat(sprintf("      control 300v100: median |logFC| %.3f | 90th pct |logFC| %.3f\n",
              median(abs(tt$logFC)), quantile(abs(tt$logFC), .9)))
  # smallest effect that reached FDR<0.05 (or the best p-value if none did)
  sig <- subset(tt, adj.P.Val < 0.05)
  if (nrow(sig)) {
    cat(sprintf("      smallest significant |logFC|: %.3f\n", min(abs(sig$logFC))))
  } else {
    cat(sprintf("      none significant; best raw p = %.2e, its |logFC| = %.3f\n",
                min(tt$P.Value), abs(tt$logFC[which.min(tt$P.Value)])))
  }
}
sink()
