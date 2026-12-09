# step 4: Fig 5's moderated t on expt 3's per-sample AUC, unthinned, depth-matched (A, B) and the unmatched control C (step 2).
# Fig 5 (Figure 5 data.xlsx, Notes): log2(AUC per 1,000 + 1) per sample, 8 samples (Mock, 60, 60+30, 60+60 x 2), genes with mean
# AUC per 1,000 >= 10 (11,908); moderated t, six pairwise comparisons, one BH over all 71,448 tests. Fig 5's script is not on this
# Mac; its Notes say "prior estimated within 20 abundance bins; prior df 49.4". limma eBayes(trend = TRUE) and the binned prior are both
# checked against the placed q values. Whichever reproduces the placed classes is used for A and B.
# Classes: increased = logFC > 0 and q < 0.05. 1 = increased vs mock at 60, 60+30, 60+60, no time difference; 2A = also rising
# (60+60 above 60 at q < 0.05, both steps up); 2B = increased at all three, other; 3 = not at 60, increased at 60+30 and 60+60.
# /usr/local/bin/Rscript 04_fig5_model.R | tee 04_fig5_model.out.txt
suppressMessages(library(limma))
S <- c("mock_A", "mock_B", "60_0_A", "60_0_B", "60_30_medium_A", "60_30_medium_B", "60_60_medium_A", "60_60_medium_B")
cond <- factor(c("Mock", "Mock", "T60", "T60", "T6030", "T6030", "T6060", "T6060"), levels = c("Mock", "T60", "T6030", "T6060"))
design <- model.matrix(~ 0 + cond); colnames(design) <- levels(cond)
cm <- makeContrasts(c60 = T60 - Mock, c6030 = T6030 - Mock, c6060 = T6060 - Mock, d6030_60 = T6030 - T60,
                    d6060_6030 = T6060 - T6030, d6060_60 = T6060 - T60, levels = design)
placed <- read.csv("input_fig5_classes_placed.csv", check.names = FALSE, stringsAsFactors = FALSE)
PCG <- read.csv("input_protein_coding_genes.csv", stringsAsFactors = FALSE)$gene   # Fig 5's universe: 18,902 protein-coding genes
cat("placed Fig 5: ", nrow(placed), " tested genes; classes ", paste(names(table(placed$`AUC class`)), table(placed$`AUC class`), collapse = ", "), "\n", sep = "")

classify <- function(lfc, q) {   # the placed rules, as inferred from the placed classes (2A: rising = 60+60 > 60 at q < 0.05 and
  up <- (lfc > 0) & (q < 0.05); sig <- q < 0.05          # both steps' log2 FC > 0; 1: no time comparison at q < 0.05)
  all3 <- up[, "c60"] & up[, "c6030"] & up[, "c6060"]
  cls <- rep("None", nrow(q))
  cls[!up[, "c60"] & up[, "c6030"] & up[, "c6060"]] <- "3"
  cls[all3] <- "2B"
  cls[all3 & !sig[, "d6030_60"] & !sig[, "d6060_6030"] & !sig[, "d6060_60"]] <- "1"
  cls[all3 & up[, "d6060_60"] & lfc[, "d6030_60"] > 0 & lfc[, "d6060_6030"] > 0] <- "2A"
  cls
}
fit5 <- function(file, tested = NULL, prior = c("trend", "bins")) {
  prior <- match.arg(prior)
  A <- read.csv(file, row.names = 1, check.names = FALSE)[PCG, S]
  if (is.null(tested)) tested <- rownames(A)[rowMeans(A) >= 10]
  y <- log2(as.matrix(A[tested, ]) + 1)
  f <- contrasts.fit(lmFit(y, design), cm)
  if (prior == "trend") {
    e <- eBayes(f, trend = TRUE); d0 <- e$df.prior
  } else {   # Fig 5's prior, backed out of its placed SEs (exact to 2e-5): s0^2 constant within 20 equal-count bins of the
             # gene mean log2 AUC, by limma's log-moment formula; one d0 for all, the fixed point of fitFDist on s^2 / s0^2(bin)
    e <- f; b <- cut(rank(f$Amean, ties.method = "first"), 20, labels = FALSE); s2 <- f$sigma^2; dfr <- f$df.residual[1]
    z <- log(s2) - digamma(dfr / 2) + log(dfr / 2); zm <- as.vector(tapply(z, b, mean))
    d0 <- 50; for (it in 1:100) { s0 <- exp(zm + digamma(d0 / 2) - log(d0 / 2))[b]
      d1 <- fitFDist(s2 / s0, rep(dfr, length(s2)))$df2; if (abs(d1 - d0) < 1e-8) break; d0 <- d1 }
    s2p <- (d0 * s0 + dfr * s2) / (d0 + dfr); e$s2.post <- s2p; e$df.total <- dfr + d0
    e$t <- f$coefficients / f$stdev.unscaled / sqrt(s2p); e$p.value <- 2 * pt(-abs(e$t), df = e$df.total)
  }
  q <- matrix(p.adjust(as.vector(e$p.value), "BH"), nrow = nrow(e$p.value), dimnames = dimnames(e$p.value))
  lfc <- e$coefficients
  mn <- sapply(levels(cond), function(l) rowMeans(y[, cond == l, drop = FALSE]))
  list(lfc = lfc, q = q, cls = setNames(classify(lfc, q), rownames(q)), d0 = d0, tested = tested, means = mn,
       se = sqrt(as.vector(e$s2.post)), dft = as.vector(e$df.total)[1])
}
qcol <- c(c60 = "q 60 vs mock", c6030 = "q 60+30 vs mock", c6060 = "q 60+60 vs mock", d6030_60 = "q 60+30 vs 60",
          d6060_6030 = "q 60+60 vs 60+30", d6060_60 = "q 60+60 vs 60")
pc <- placed$`AUC class`; pc[is.na(pc) | pc == ""] <- "None"; names(pc) <- placed$Gene
agree <- c()
for (pr in c("trend", "bins")) {
  r <- fit5("rg70_expt3_auc_per1000_by_sample_unthinned.csv", prior = pr)
  g <- intersect(names(r$cls), names(pc))
  lq <- sapply(names(qcol), function(k) cor(log10(r$q[g, k]), log10(placed[match(g, placed$Gene), qcol[k]]), use = "complete.obs"))
  cat(sprintf("\nprior = %s: %d tested (placed %d, shared %d); prior df %.1f; classified %d (placed %d); class agreement %d of %d\n",
              pr, length(r$tested), nrow(placed), length(g), r$d0, sum(r$cls != "None"), sum(pc != "None"),
              sum(r$cls[g] == pc[g]), length(g)))
  cat("  cor(log10 q, placed) by comparison: ", paste(sprintf("%s %.4f", names(lq), lq), collapse = ", "), "\n")
  print(table(ours = r$cls[g], placed = pc[g]))
  agree[pr] <- sum(r$cls[g] == pc[g])
}
PR <- names(which.max(agree)); cat("\nusing prior =", PR, "for the depth-matched runs\n")

# depth-matched runs: same model; the tested genes are the unthinned run's (B's thinner AUC would otherwise change the family)
base <- fit5("rg70_expt3_auc_per1000_by_sample_unthinned.csv", prior = PR)
out <- list(unthinned = base)
for (lab in c("A", "B", "C")) out[[lab]] <- fit5(sprintf("rg70_expt3_auc_per1000_by_sample_%s.csv", lab), tested = base$tested, prior = PR)
for (lab in names(out)) {
  r <- out[[lab]]
  df <- data.frame(gene = rownames(r$q), class = r$cls, round(r$lfc, 5), signif(r$q, 5), check.names = FALSE)
  names(df)[3:8] <- paste0("log2FC ", colnames(r$lfc)); names(df)[9:14] <- paste0("q ", colnames(r$q))
  for (l in colnames(r$means)) df[[paste0("mean log2 AUC ", l)]] <- round(r$means[, l], 5)
  df[["SE of a comparison"]] <- signif(r$se, 5); df[["moderated df"]] <- round(r$dft, 2)
  write.csv(df, sprintf("rg70_fig5_model_%s.csv", lab), row.names = FALSE)
  tb <- table(factor(r$cls, levels = c("1", "2A", "2B", "3", "None")))
  cat(sprintf("%-9s prior df %.1f; classified %d (%s)\n", lab, r$d0, sum(r$cls != "None"),
              paste(names(tb), tb, sep = ": ", collapse = ", ")))
}
for (lab in c("A", "B", "C")) {
  a <- out$unthinned$cls; b <- out[[lab]]$cls
  cat(sprintf("\n%s vs unthinned: %d genes change class; into the 1,348-type set %d, out of it %d\n", lab, sum(a != b),
              sum(a == "None" & b != "None"), sum(a != "None" & b == "None")))
  print(table(unthinned = a, matched = b))
  for (k in c("c60", "c6030", "c6060")) {
    u <- (out$unthinned$lfc[, k] > 0) & (out$unthinned$q[, k] < 0.05); m <- (out[[lab]]$lfc[, k] > 0) & (out[[lab]]$q[, k] < 0.05)
    dn <- (out$unthinned$lfc[, k] < 0) & (out$unthinned$q[, k] < 0.05); mdn <- (out[[lab]]$lfc[, k] < 0) & (out[[lab]]$q[, k] < 0.05)
    cat(sprintf("  %s vs mock: increased %d -> %d (lost %d, gained %d); decreased %d -> %d; median log2FC %.4f -> %.4f\n", k,
                sum(u), sum(m), sum(u & !m), sum(!u & m), sum(dn), sum(mdn),
                median(out$unthinned$lfc[, k]), median(out[[lab]]$lfc[, k])))
  }
}
# robustness: the same comparison under the other prior
OTH <- setdiff(c("trend", "bins"), PR); cat("\nsame runs under prior =", OTH, "(classified; leaving / entering vs its own unthinned):\n")
o0 <- fit5("rg70_expt3_auc_per1000_by_sample_unthinned.csv", prior = OTH)
for (lab in c("A", "B", "C")) {
  o <- fit5(sprintf("rg70_expt3_auc_per1000_by_sample_%s.csv", lab), tested = o0$tested, prior = OTH)
  cat(sprintf("  %s: %d -> %d; leaving %d, entering %d\n", lab, sum(o0$cls != "None"), sum(o$cls != "None"),
              sum(o0$cls != "None" & o$cls == "None"), sum(o0$cls == "None" & o$cls != "None")))
}
cat("wrote rg70_fig5_model_{unthinned,A,B,C}.csv\n")
