# copy, made by 00_make_scripts.py from../rg61_fig_x_20261201/08_auc_6h_limma_depth_matched.R (md5 e513b1605a84372efb7e05ba3bcd4eaa)
# step 2: version 2's 6 h test on the depth-matched AUC (07_depth_matched_auc.py), otherwise as 02_auc_6h_limma.R: limma
# eBayes(trend = TRUE) on per-sample log2(AUC per 1,000 + 1), stock 1 A-C vs mock_hyd_a + mock_hyd_c, BH over all tested genes.
# The tested genes are 02's (detected unthinned: AUC per 1,000 >= 5 in >= 2 samples; 12,554), so the BH family is unchanged.
# Primary depth p5; p1 and p10 as sensitivity. Also the Fig 6 C-E genes with 's correction (BH over the six tested shown genes).
# /usr/local/bin/Rscript 08_auc_6h_limma_depth_matched.R | tee 08_auc_6h_limma_depth_matched.out.txt
suppressPackageStartupMessages(library(limma))
S <- c(mock_hyd_a = "Mock", mock_hyd_c = "Mock", `PV-UnaG_hiMOI_Hyd_A` = "h6", `PV-UnaG_hiMOI_Hyd_B` = "h6", `PV-UnaG_hiMOI_Hyd_C` = "h6")
g <- factor(S, levels = c("Mock", "h6")); design <- model.matrix(~0 + g); colnames(design) <- levels(g)
tested <- read.csv("rg61_6h_auc_limma_all_genes.csv", check.names = FALSE)
tested <- tested$gene[tested$tested %in% c(TRUE, "TRUE")]
SHOWN <- c("PTGS2", "EZR", "ATF3", "RHOB", "GDF15", "CDKN1A")
fit1 <- function(lab) {
  E <- as.matrix(read.csv(sprintf("rg65_auc_per1000_depth_matched_%s.csv", lab), row.names = 1, check.names = FALSE))[, names(S)]
  y <- log2(E[tested, ] + 1)
  f <- eBayes(contrasts.fit(lmFit(y, design), makeContrasts(h6 - Mock, levels = design)), trend = TRUE)
  tt <- topTable(f, coef = 1, number = Inf, sort.by = "none", adjust.method = "BH")
  cat(sprintf("%-4s %d genes; prior df %.1f; up at q < 0.05: %d, down: %d; median log2 FC %.3f\n", lab, nrow(tt), median(f$df.prior),
              sum(tt$adj.P.Val < 0.05 & tt$logFC > 0), sum(tt$adj.P.Val < 0.05 & tt$logFC < 0), median(tt$logFC)))
  list(E = E, tt = tt)
}
R <- lapply(c(p5 = "p5", p1 = "p1", p10 = "p10"), fit1)
P <- R$p5
out <- data.frame(gene = rownames(P$E), P$E, check.names = FALSE); out$tested <- out$gene %in% tested
m <- match(out$gene, rownames(P$tt))
out$log2fc <- P$tt$logFC[m]; out$fold <- 2^out$log2fc; out$t <- P$tt$t[m]; out$p <- P$tt$P.Value[m]; out$q <- P$tt$adj.P.Val[m]
for (k in c("p1", "p10")) { mk <- match(out$gene, rownames(R[[k]]$tt)); out[[paste0("log2fc_", k)]] <- R[[k]]$tt$logFC[mk]; out[[paste0("q_", k)]] <- R[[k]]$tt$adj.P.Val[mk] }
num <- setdiff(names(out), c("gene", "tested", names(S))); out[num] <- lapply(out[num], function(x) signif(x, 6))
write.csv(out, "rg65_6h_auc_limma_depth_matched_all_genes.csv", row.names = FALSE, na = "")
# Fig 6 C-E, 6 h comparison: 's family (the six tested shown genes)
f6 <- do.call(rbind, lapply(names(R), function(k) { tt <- R[[k]]$tt[SHOWN, ]
  data.frame(depth = k, gene = SHOWN, log2fc = tt$logFC, p = tt$P.Value, q_bh_over_shown = p.adjust(tt$P.Value, "BH"),
             q_genome_wide = tt$adj.P.Val) }))
f6[c("log2fc", "p", "q_bh_over_shown", "q_genome_wide")] <- lapply(f6[c("log2fc", "p", "q_bh_over_shown", "q_genome_wide")], signif, 4)
write.csv(f6, "rg65_fig6ce_6h_depth_matched_tests.csv", row.names = FALSE)
cat("\nFig 6 C-E, 6 h vs matched mock (depth-matched):\n"); print(f6, row.names = FALSE)
cat("wrote rg65_6h_auc_limma_depth_matched_all_genes.csv, rg65_fig6ce_6h_depth_matched_tests.csv\n")
