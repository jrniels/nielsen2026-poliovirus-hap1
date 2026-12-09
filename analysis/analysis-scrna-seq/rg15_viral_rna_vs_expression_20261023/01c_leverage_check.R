# side-check: for the four genes whose Fig 3 viral-RNA slope is negative while their per-cell rank correlation with PV is positive,
# refit the Fig 3 model (expression ~ PV_genome + (1 | sample), infected cells, Sanity values) with and without each sample's top 1% of PV cells.
suppressPackageStartupMessages({library(lme4); library(lmerTest)})
D <- read.csv(gzfile("rg15_per_cell_23genes.csv.gz")); D <- D[D$condition != "mock", ]
top <- ave(D$PV_sanity, D$sample, FUN = function(v) v >= quantile(v, 0.99))
cat(sprintf("infected cells %d; top 1%% of PV per sample: %d cells (PV Sanity %.2f to %.2f; others median %.2f)\n", nrow(D), sum(top == 1),
            min(D$PV_sanity[top == 1]), max(D$PV_sanity[top == 1]), median(D$PV_sanity[top == 0])))
for (g in c("DUSP6", "NRP2", "EFNB2", "WNT3", "FOS", "EGR1", "IER2")) {
  y <- D[[paste0(g, "_sanity")]]
  f1 <- summary(lmer(y ~ PV_sanity + (1 | sample), data = D))$coefficients["PV_sanity", ]
  f2 <- summary(lmer(y[top == 0] ~ PV_sanity + (1 | sample), data = D[top == 0, ]))$coefficients["PV_sanity", ]
  r <- cor(D$PV_sanity, y)
  cat(sprintf("%-6s slope all %+.4f (p %.1e) | without top 1%% %+.4f (p %.1e) | Pearson r all %+.3f\n", g, f1[1], f1[5], f2[1], f2[5], r))
}
