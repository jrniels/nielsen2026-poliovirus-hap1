# SCTransform comparison, step 2: sctransform 0.4.3 vst, flavor "v2" (Seurat 5's default: glmGamPoi fit, regularised NB, log UMI covariate),
# default settings otherwise (min_cells 5, residuals clipped at +/- sqrt(n/30)), per sample. Output: sct/<sample>_gene_attr.csv
# (residual_variance per gene: the variance of its Pearson residuals, the statistic Seurat ranks variable features by).
suppressPackageStartupMessages({library(Matrix); library(sctransform)})
set.seed(20261023)
for (s in c("mock_a", "mock_b", "60_0_a", "60_0_b", "60_60_medium_a", "60_60_medium_b")) {
  m <- as(readMM(sprintf("sct/%s.mtx", s)), "CsparseMatrix")
  rownames(m) <- make.unique(readLines(sprintf("sct/%s_genes.txt", s))); colnames(m) <- readLines(sprintf("sct/%s_cells.txt", s))
  t0 <- Sys.time(); v <- vst(m, vst.flavor = "v2", return_gene_attr = TRUE, verbosity = 0)
  ga <- v$gene_attr; ga$gene <- rownames(ga); write.csv(ga, sprintf("sct/%s_gene_attr.csv", s), row.names = FALSE)
  cat(s, ncol(m), "cells |", nrow(ga), "genes modelled |", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")
}
cat("sctransform", as.character(packageVersion("sctransform")), "| glmGamPoi", as.character(packageVersion("glmGamPoi")), "| R", R.version.string, "\n")
