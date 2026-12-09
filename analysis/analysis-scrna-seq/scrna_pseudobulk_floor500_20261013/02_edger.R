# Expt 3 pseudobulk differential expression, each condition against mock — edgeR quasi-likelihood.
#
# Written 2026-09-28 (Chicago) by Claude; see 01_pseudobulk_and_auc.py for the question.
# Input: pseudobulk_counts.csv (raw UMI counts summed per sample, 12 samples = 6 conditions x replicates A/B).
# Standard pseudobulk workflow (Crowell et al. 2020; Squair et al. 2021): filterByExpr, TMM, glmQLFit(robust),
# glmQLFTest per contrast, BH within each contrast.
#
# Primary design: ~ 0 + condition. Sensitivity: ~ 0 + condition + replicate (A/B as a block).
#
# Rscript 02_edger.R | tee 02_edger.out.txt
suppressPackageStartupMessages(library(edgeR))
cat("edgeR", as.character(packageVersion("edgeR")), "| limma", as.character(packageVersion("limma")),
    "|", R.version.string, "\n")

counts <- as.matrix(read.csv("pseudobulk_counts.csv", row.names = 1, check.names = FALSE))
samp <- read.csv("pseudobulk_samples.csv", check.names = FALSE)
stopifnot(identical(colnames(counts), samp$sample_id))
key <- c("mock" = "mock", "30/0" = "m30", "60/0" = "m60", "60/30 guhcl" = "m90",
         "60/30 medium" = "m60p30", "60/60 medium" = "m60p60")
cond <- factor(key[samp$condition], levels = key)
rep <- factor(samp$replicate)

run <- function(design, label) {
  y <- DGEList(counts, group = cond)
  keep <- filterByExpr(y, group = cond)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design, robust = TRUE)
  cat(sprintf("\n[%s] genes tested %d of %d; common BCV %.3f; prior df %.1f\n", label, sum(keep), length(keep),
              sqrt(y$common.dispersion), median(fit$df.prior)))
  out <- data.frame(gene = rownames(y), logCPM = aveLogCPM(y))
  for (k in key[-1]) {
    con <- rep(0, ncol(design)); names(con) <- colnames(design)
    con[paste0("cond", k)] <- 1; con["condmock"] <- -1
    tt <- topTags(glmQLFTest(fit, contrast = con), n = Inf, sort.by = "none")$table
    out[[paste0("logFC_", k)]] <- tt$logFC
    out[[paste0("PValue_", k)]] <- tt$PValue
    out[[paste0("FDR_", k)]] <- tt$FDR
    cat(sprintf("  %-7s FDR<0.05: %5d up, %5d down | and |logFC|>=1: %4d up, %4d down\n", k,
                sum(tt$FDR < 0.05 & tt$logFC > 0), sum(tt$FDR < 0.05 & tt$logFC < 0),
                sum(tt$FDR < 0.05 & tt$logFC >= 1), sum(tt$FDR < 0.05 & tt$logFC <= -1)))
  }
  out
}

d1 <- model.matrix(~ 0 + cond)
res1 <- run(d1, "~ 0 + condition")
write.csv(res1, "edger_condition.csv", row.names = FALSE)
d2 <- model.matrix(~ 0 + cond + rep)
res2 <- run(d2, "~ 0 + condition + replicate")
write.csv(res2, "edger_condition_plus_replicate.csv", row.names = FALSE)
cat("\nwrote edger_condition.csv, edger_condition_plus_replicate.csv\n")
