# step 2: moderated t for Fig 6 C-F. limma eBayes(trend = TRUE) on per-sample log2(AUC per 1,000 + 1),
# each condition against its own mock; variance prior from all detected genes; BH over the genes Fig 6 shows, per comparison.
# Primary: Fig 6's own samples; detected = AUC per 1,000 >= 5 in >= 2 samples (2 = smallest group). Sensitivity: thresholds
# 1 and 10, and expt 3 fitted on all 12 samples. ACOT2 and SPP1 fail detection and are reported untested (Z2-69).
# /usr/local/bin/Rscript 02_limma.R | tee 02_limma.out.txt -> rc49_fig6_moderated_t.csv
suppressPackageStartupMessages(library(limma))
SHOWN <- c("PTGS2", "EZR", "ATF3", "RHOB", "GDF15", "CDKN1A", "SPP1", "ACOT2")
E3 <- as.matrix(read.csv("auc_per1000_all_genes_expt3.csv", row.names = 1, check.names = FALSE))
E1 <- as.matrix(read.csv("auc_per1000_all_genes_expt1.csv", row.names = 1, check.names = FALSE))
S3 <- c(mock_A = "Mock", mock_B = "Mock", `60_0_A` = "c60", `60_0_B` = "c60", `60_30_medium_A` = "c60p30",
        `60_30_medium_B` = "c60p30", `60_60_medium_A` = "c60p60", `60_60_medium_B` = "c60p60")
S3all <- c(S3, `30_0_A` = "c30", `30_0_B` = "c30", `60_30_GuHCl_A` = "c90", `60_30_GuHCl_B` = "c90")
S1 <- c(mock_hyd_a = "Mock", mock_hyd_c = "Mock", `PV-UnaG_hiMOI_Hyd_A` = "h6", `PV-UnaG_hiMOI_Hyd_B` = "h6",
        `PV-UnaG_hiMOI_Hyd_C` = "h6")
LABEL <- c(c60 = "60 vs Mock", c60p30 = "60+30 vs Mock", c60p60 = "60+60 vs Mock", h6 = "6 h vs Mock (Expt 1)")

run <- function(E, S, expt, thr, tests) {
  A <- E[, names(S)]; g <- factor(S, levels = unique(c("Mock", S)))
  det <- rowSums(A >= thr) >= 2
  y <- log2(A[det, ] + 1); design <- model.matrix(~0 + g); colnames(design) <- levels(g)
  cm <- makeContrasts(contrasts = paste0(tests, " - Mock"), levels = design)
  fit <- eBayes(contrasts.fit(lmFit(y, design), cm), trend = TRUE)
  out <- do.call(rbind, lapply(seq_along(tests), function(j) {
    tt <- topTable(fit, coef = j, number = Inf, sort.by = "none")
    d <- data.frame(experiment = expt, comparison = LABEL[[tests[j]]], gene = SHOWN, detected = SHOWN %in% rownames(tt),
                    stringsAsFactors = FALSE)
    m <- match(SHOWN, rownames(tt))
    d$logFC <- tt$logFC[m]; d$t <- tt$t[m]; d$p <- tt$P.Value[m]; d$ave_log2_auc <- tt$AveExpr[m]
    d$q_bh_over_shown <- p.adjust(d$p, "BH")      # NAs (untested genes) are left out of the family
    d$df_residual <- fit$df.residual[1]; d$df_prior <- round(fit$df.prior, 2); d$genes_in_prior <- sum(det)
    d$note <- ifelse(d$detected, "", sprintf("not tested: AUC per 1,000 below %g in all but %s sample(s)", thr,
                                                ifelse(SHOWN %in% rownames(A), rowSums(A[SHOWN[SHOWN %in% rownames(A)], , drop = FALSE] >= thr)[SHOWN], 0)))
    d }))
  out
}
T3 <- c("c60", "c60p30", "c60p60"); T1 <- "h6"
prim <- rbind(run(E3, S3, "Expt3", 5, T3), run(E1, S1, "Expt1", 5, T1))
num <- c("logFC", "t", "p", "ave_log2_auc", "q_bh_over_shown")
out <- prim; out[num] <- lapply(out[num], function(x) signif(x, 4))
write.csv(out, "rc49_fig6_moderated_t.csv", row.names = FALSE)
cat(sprintf("primary: detected = AUC per 1,000 >= 5 in >= 2 samples; expt 3 %d genes in the prior (df residual %d, prior %.2f), expt 1 %d (df residual %d, prior %.2f)\n\n",
    prim$genes_in_prior[prim$experiment == "Expt3"][1], prim$df_residual[prim$experiment == "Expt3"][1], prim$df_prior[prim$experiment == "Expt3"][1],
    prim$genes_in_prior[prim$experiment == "Expt1"][1], prim$df_residual[prim$experiment == "Expt1"][1], prim$df_prior[prim$experiment == "Expt1"][1]))
print(out[, c("comparison", "gene", "logFC", "p", "q_bh_over_shown")], row.names = FALSE)

sens <- list(`thr 1` = rbind(run(E3, S3, "Expt3", 1, T3), run(E1, S1, "Expt1", 1, T1)),
             `thr 10` = rbind(run(E3, S3, "Expt3", 10, T3), run(E1, S1, "Expt1", 10, T1)),
             `expt 3 all 12 samples` = rbind(run(E3, S3all, "Expt3", 5, T3), run(E1, S1, "Expt1", 5, T1)))
cat("\nsensitivity, tested genes only: q < 0.05 calls that change, and the largest p ratio against the primary\n")
k <- prim$detected
for (nm in names(sens)) {
  s <- sens[[nm]]; flip <- sum((prim$q_bh_over_shown[k] < 0.05) != (s$q_bh_over_shown[k] < 0.05), na.rm = TRUE)
  cat(sprintf("  %-22s genes in prior: expt 3 %5d, expt 1 %5d | calls changed: %d of %d | max p ratio %.2f\n", nm,
      s$genes_in_prior[s$experiment == "Expt3"][1], s$genes_in_prior[s$experiment == "Expt1"][1], flip, sum(k),
      max(pmax(s$p[k] / prim$p[k], prim$p[k] / s$p[k]))))
}
