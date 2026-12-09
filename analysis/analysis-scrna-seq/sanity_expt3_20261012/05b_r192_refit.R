# exact refit: expression ~ PV_genome + (1 | sample) on infected cells, per gene, for the 143, on Sanity values
# (the published model, Rmd l. 291/308) -- all infected cells; without the share-rule droplets (19 = 's 18 + 1 that
# QC had removed); without the >100-UMI droplets (31 = 30 + 1). lmerTest t-test on the slope, which equals afex's
# P_val_PVgen for this one-predictor model (r257_fig3_contrast_p_20261012/02_afex_vs_lme4_coding.out.txt).
# Rscript 05b_r192_refit.R 2>&1 | tee 05b_r192_refit.out.txt
suppressPackageStartupMessages({library(lme4); library(lmerTest)})
d <- read.csv(gzfile("sanity_long_143.csv.gz")); d <- d[d$treatment != "mock", ]
fl <- read.csv(gzfile("cell_flags.csv.gz")); key <- paste(fl$sample, fl$barcode)
m <- match(paste(d$sample, d$barcode), key); stopifnot(!anyNA(m))
d$share <- fl$share_rule[m] == "True" | fl$share_rule[m] == TRUE
d$count <- fl$count_rule[m] == "True" | fl$count_rule[m] == TRUE
genes <- unique(d$gene)
cat(sprintf("infected cells %d | share-rule %d | count-rule %d\n", length(unique(paste(d$sample, d$cell))),
            length(unique(paste(d$sample, d$cell)[d$share])), length(unique(paste(d$sample, d$cell)[d$count]))))
pvq <- unique(d[, c("sample", "cell", "PV_genome", "share")])
cat(sprintf("Sanity PV_genome: infected median %.2f, 99th pct %.2f; share-rule droplets %.2f to %.2f\n",
            median(pvq$PV_genome), quantile(pvq$PV_genome, 0.99), min(pvq$PV_genome[pvq$share]), max(pvq$PV_genome[pvq$share])))
res <- list()
for (s in c("all", "drop_share19", "drop_count31")) {
  for (g in genes) {
    x <- d[d$gene == g & (s == "all" | (s == "drop_share19" & !d$share) | (s == "drop_count31" & !d$count)), ]
    co <- summary(lmer(expression ~ PV_genome + (1 | sample), data = x))$coefficients["PV_genome", ]
    res[[length(res) + 1]] <- data.frame(set = s, gene = g, slope = co[["Estimate"]], se = co[["Std. Error"]], p = co[["Pr(>|t|)"]])
  }
}
r <- do.call(rbind, res); r$p_BH <- ave(r$p, r$set, FUN = function(x) p.adjust(x, "BH"))
write.csv(r, "r192_refit_slopes.csv", row.names = FALSE)
w <- reshape(r[, c("set", "gene", "slope", "se", "p_BH")], idvar = "gene", timevar = "set", direction = "wide")
for (s in c("drop_share19", "drop_count31")) {
  shift <- abs(w[[paste0("slope.", s)]] - w$slope.all) / w$se.all
  sig0 <- w$p_BH.all < 0.05; sig1 <- w[[paste0("p_BH.", s)]] < 0.05
  cat(sprintf("\n%s vs all (143 genes):\n  |slope shift| / SE: median %.2f; > 1 SE in %d genes; sign flips %d\n", s, median(shift),
              sum(shift > 1), sum(sign(w[[paste0("slope.", s)]]) != sign(w$slope.all))))
  cat(sprintf("  BH < 0.05: %d with all cells, %d without; lost %s; gained %s\n", sum(sig0), sum(sig1),
              paste(w$gene[sig0 & !sig1], collapse = ", "), paste(w$gene[!sig0 & sig1], collapse = ", ")))
}
for (g in c("FOS", "EGR1", "IER2")) {
  x <- r[r$gene == g, ]
  cat(sprintf("%-5s slope (all / -share19 / -count31): %s | BH p: %s\n", g, paste(sprintf("%.4f", x$slope), collapse = " / "),
              paste(sprintf("%.2g", x$p_BH), collapse = " / ")))
}
