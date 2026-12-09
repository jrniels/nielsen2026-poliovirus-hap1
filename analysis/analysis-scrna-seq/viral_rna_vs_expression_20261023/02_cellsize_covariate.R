# consequence check: does cell size confound Fig 3's Viral RNA/cell column? For the 142, refit the Fig 3 model on infected cells
# (expression ~ PV_genome + (1 | sample), floor-500 Sanity values) with and without log(total UMIs) as a covariate; own t-test; BH across the 142.
suppressPackageStartupMessages({library(lme4); library(lmerTest)})
d <- read.csv(gzfile("../sanity_expt3_floor500_20261013/sanity_long_142.csv.gz")); d <- d[d$treatment != "mock", ]
lt <- read.csv(gzfile("cell_log_total.csv.gz")); d$log_total <- lt$log_total[match(paste(d$sample, d$barcode, sep = "|"), lt$key)]
stopifnot(!anyNA(d$log_total))
res <- do.call(rbind, lapply(unique(d$gene), function(g) {
  x <- d[d$gene == g, ]
  a <- summary(lmer(expression ~ PV_genome + (1 | sample), data = x))$coefficients["PV_genome", ]
  b <- summary(lmer(expression ~ PV_genome + log_total + (1 | sample), data = x))$coefficients
  data.frame(gene = g, slope = a[1], p = a[5], slope_adj = b["PV_genome", 1], p_adj = b["PV_genome", 5], size_coef = b["log_total", 1])
}))
res$BH <- p.adjust(res$p, "BH"); res$BH_adj <- p.adjust(res$p_adj, "BH")
write.csv(res, "viral_rna_slopes_cellsize_adjusted.csv", row.names = FALSE)
s0 <- res$BH < 0.05; s1 <- res$BH_adj < 0.05
cat(sprintf("Viral RNA/cell, BH < 0.05 across the 142: as in Fig 3 %d | with log total UMIs %d | kept %d, lost %d (%s), gained %d (%s)\n", sum(s0), sum(s1),
    sum(s0 & s1), sum(s0 & !s1), paste(res$gene[s0 & !s1], collapse = ", "), sum(!s0 & s1), paste(res$gene[!s0 & s1], collapse = ", ")))
cat(sprintf("slopes: r(as Fig 3, adjusted) %.3f; sign flips among the Fig 3 significant %d\n", cor(res$slope, res$slope_adj), sum(sign(res$slope[s0]) != sign(res$slope_adj[s0]))))
for (g in c("FOS", "EGR1", "IER2", "DUSP6", "NRP2", "EFNB2", "WNT3")) { r <- res[res$gene == g, ]
  cat(sprintf("  %-6s %+.4f (BH %.2g) -> %+.4f (BH %.2g)\n", g, r$slope, r$BH, r$slope_adj, r$BH_adj)) }
