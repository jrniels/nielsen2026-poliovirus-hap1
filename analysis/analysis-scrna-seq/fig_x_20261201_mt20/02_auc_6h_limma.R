# copy, made by 00_make_scripts.py from../fig_x_20261201/02_auc_6h_limma.R (md5 5100e1d8cb669c7ed8f0a43aea3abdfc)
# step 2 (version 2, all AUC): 6 h stock 1 (PV-UnaG_hiMOI_Hyd_A-C) vs the matched 6 h mock (mock_hyd_a + mock_hyd_c) on
# per-sample log2(AUC per 1,000 cells + 1), limma eBayes(trend = TRUE) as, but BH across ALL detected genes ( corrected
# over the shown genes only). Input: the co-author's per-sample AUC table (10% mtRNA cells). PV_genome is left out of the fit.
# Primary detection = 's (AUC per 1,000 >= 5 in >= 2 samples). Sensitivity = Fig 5's rule (mean AUC per 1,000 >= 10).
# /usr/local/bin/Rscript 02_auc_6h_limma.R | tee 02_auc_6h_limma.out.txt
suppressPackageStartupMessages(library(limma))
E <- as.matrix(read.csv(Sys.getenv("REF_EXPT1_TABLE"), row.names = 1, check.names = FALSE))  #
E <- E[rownames(E) != "PV_genome", ]
S <- c(mock_hyd_a = "Mock", mock_hyd_c = "Mock", `PV-UnaG_hiMOI_Hyd_A` = "h6", `PV-UnaG_hiMOI_Hyd_B` = "h6", `PV-UnaG_hiMOI_Hyd_C` = "h6")
A <- E[, names(S)]; g <- factor(S, levels = c("Mock", "h6")); design <- model.matrix(~0 + g); colnames(design) <- levels(g)
fit1 <- function(det) {
  y <- log2(A[det, ] + 1)
  f <- eBayes(contrasts.fit(lmFit(y, design), makeContrasts(h6 - Mock, levels = design)), trend = TRUE)
  tt <- topTable(f, coef = 1, number = Inf, sort.by = "none", adjust.method = "BH")
  list(tt = tt, df_prior = f$df.prior, df_res = f$df.residual[1])
}
det_p <- rowSums(A >= 5) >= 2
det_s <- rowMeans(A) >= 10
P <- fit1(det_p); Q <- fit1(det_s)
cat(sprintf("genes (protein-coding, PV_genome excluded): %d\n", nrow(A)))
cat(sprintf("primary  (AUC >= 5 in >= 2 samples): %5d genes tested; residual df %d, prior df %.1f; up at q < 0.05: %d, down: %d\n",
            sum(det_p), P$df_res, median(P$df_prior), sum(P$tt$adj.P.Val < 0.05 & P$tt$logFC > 0), sum(P$tt$adj.P.Val < 0.05 & P$tt$logFC < 0)))
cat(sprintf("Fig 5 rule (mean AUC >= 10):         %5d genes tested; residual df %d, prior df %.1f; up at q < 0.05: %d, down: %d\n",
            sum(det_s), Q$df_res, median(Q$df_prior), sum(Q$tt$adj.P.Val < 0.05 & Q$tt$logFC > 0), sum(Q$tt$adj.P.Val < 0.05 & Q$tt$logFC < 0)))
out <- data.frame(gene = rownames(A), A, check.names = FALSE)
out$tested <- det_p
m <- match(out$gene, rownames(P$tt))
out$log2fc <- P$tt$logFC[m]; out$fold <- 2^out$log2fc; out$t <- P$tt$t[m]; out$p <- P$tt$P.Value[m]; out$q <- P$tt$adj.P.Val[m]
m2 <- match(out$gene, rownames(Q$tt)); out$q_fig5_rule <- Q$tt$adj.P.Val[m2]
num <- c("log2fc", "fold", "t", "p", "q", "q_fig5_rule"); out[num] <- lapply(out[num], function(x) signif(x, 6))
write.csv(out, "6h_auc_limma_all_genes.csv", row.names = FALSE, na = "")
cat("wrote 6h_auc_limma_all_genes.csv\n")
for (k in c("FOS", "EGR1", "JUN", "IER2", "EZR", "PTGS2")) cat(sprintf("  %-6s fold %.3f  q %.2e\n", k, out$fold[out$gene == k], out$q[out$gene == k]))
