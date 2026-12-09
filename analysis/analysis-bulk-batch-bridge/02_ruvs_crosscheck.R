# Cross-check of 01_bridge_check.py's factor 1 against the published implementation, RUVSeq::RUVs (Risso et al. 2014).
# Same input (the 80-library counts matrix and library sizes), same scale (log2(CPM + 1), CPM over all genes the provider
# counted), same expressed genes (>= 20 reads in all 80), same eight replicate groups (aliquots of one lysate).
# RUVs is given that log matrix with isLog = TRUE, k = 1, and every expressed gene as a control (cIdx).
# Rscript 02_ruvs_crosscheck.R | tee 02_ruvs_crosscheck.out.txt
# R 4.4.0, RUVSeq 1.38.0. Deterministic (an SVD).
suppressPackageStartupMessages(library(RUVSeq))
D <- file.path(path.expand("~/Desktop/cameron lab/manuscript 2026/to Craig/20261027 shared folder"),
               "for Craig 20261027 (shared folder)", "bulk RNA-seq, Plasmidsaurus (raw counts, all 4 orders)",
               "combined - the manuscript's 80 samples")
M <- "final bulk rnaseq expt combined counts matrix"
counts <- read.csv(file.path(D, paste0(M, ".csv")), check.names = FALSE)
lib <- read.csv(file.path(D, paste0(M, " - library sizes.csv")), check.names = FALSE)
S <- lib$sample
keep <- !(startsWith(counts$gene_id, "ERCC-") | counts$gene_biotype == "transgene")
C <- as.matrix(counts[keep, S]); rownames(C) <- counts$gene_id[keep]
Y <- log2(sweep(C, 2, lib$library_size_all_genes, "/") * 1e6 + 1)
E <- apply(C >= 20, 1, all)
cat("expressed genes:", sum(E), "\n")
stem <- sub("(?<=[0-9])[abc]$|_[abc]$", "", S, perl = TRUE)
tab <- table(stem)
grp <- names(tab)[tab > 1 & !grepl("untreated", names(tab))]
cat("replicate groups:", length(grp), " libraries:", sum(tab[grp]), "\n")
sc <- makeGroups(ifelse(stem %in% grp, stem, S))
sc <- sc[rowSums(sc > 0) >= 2, , drop = FALSE]
r <- RUVs(Y[E, ], cIdx = rownames(Y)[E], k = 1, scIdx = sc, isLog = TRUE)
w <- setNames(r$W[, 1], S)
py <- read.csv("library_scores.csv", row.names = 1)[S, "score_factor1"]
cat(sprintf("r(RUVs W_1, 01's factor-1 score) = %.10f\n", cor(w, py)))
fitw <- lm(py ~ w)
cat(sprintf("01's score = %.6f + %.6f x RUVs W; max |residual| %.2e\n", coef(fitw)[1], coef(fitw)[2],
            max(abs(resid(fitw)))))
