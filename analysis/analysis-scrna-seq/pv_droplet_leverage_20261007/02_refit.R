#, step 2: expression ~ PV + (1 | sample) on infected cells, per gene, for the 142 — all cells, without the
# share-rule droplets (18), and without the >100-UMI droplets (30). Proxy inputs: log-normalized values from
# expt3.h5ad (see 01_extract.py); the published fits use Sanity values.
#
# Written 2026-10-07 (Chicago) by Claude. lme4 + lmerTest (Satterthwaite df); the Rmd used
# afex::mixed, whose default p-value method differs, so compare these fits with each other, not with Fig 3.
# Rscript 02_refit.R | tee 02_refit.out.txt
suppressPackageStartupMessages({library(lme4); library(lmerTest)})
cat("lme4", as.character(packageVersion("lme4")), "| lmerTest", as.character(packageVersion("lmerTest")), "\n")
d <- read.csv(gzfile("cells_infected_142.csv.gz"), check.names = FALSE, row.names = 1)
genes <- setdiff(colnames(d), c("sample_id", "PV_lognorm", "PV_counts", "PV_share", "share_rule", "count_rule"))
stopifnot(length(genes) == 142)
sets <- list(all = rep(TRUE, nrow(d)), drop_share18 = !as.logical(d$share_rule), drop_count30 = !as.logical(d$count_rule))
cat(sprintf("cells: all %d, without share-rule %d, without >100 UMI %d\n", nrow(d), sum(sets[[2]]), sum(sets[[3]])))
res <- list()
for (s in names(sets)) {
  dd <- d[sets[[s]], ]
  for (g in genes) {
    f <- suppressMessages(lmer(dd[[g]] ~ PV_lognorm + (1 | sample_id), data = dd, REML = TRUE))
    co <- summary(f)$coefficients["PV_lognorm", ]
    res[[length(res) + 1]] <- data.frame(set = s, gene = g, slope = co[["Estimate"]], se = co[["Std. Error"]],
                                         t = co[["t value"]], p = co[["Pr(>|t|)"]])
  }
}
r <- do.call(rbind, res)
r$p_BH <- ave(r$p, r$set, FUN = function(x) p.adjust(x, "BH"))
write.csv(r, "refit_slopes.csv", row.names = FALSE)
w <- reshape(r[, c("set", "gene", "slope", "p_BH")], idvar = "gene", timevar = "set", direction = "wide")
for (s in c("drop_share18", "drop_count30")) {
  ratio <- w[[paste0("slope.", s)]] / w$slope.all
  sig0 <- w$p_BH.all < 0.05; sig1 <- w[[paste0("p_BH.", s)]] < 0.05
  cat(sprintf("\n%s vs all:\n  slope ratio median %.3f, 5th-95th pct %.3f-%.3f; sign flips %d\n", s,
              median(ratio), quantile(ratio, 0.05), quantile(ratio, 0.95), sum(sign(w[[paste0("slope.", s)]]) != sign(w$slope.all))))
  cat(sprintf("  BH < 0.05: %d genes with all cells, %d without; lost %d, gained %d\n", sum(sig0), sum(sig1),
              sum(sig0 & !sig1), sum(!sig0 & sig1)))
  big <- order(-abs(ratio - 1))[1:5]
  cat("  largest relative changes:", paste(sprintf("%s %.2f", w$gene[big], ratio[big]), collapse = ", "), "\n")
}
for (g in c("FOS", "EGR1", "IER2")) {
  x <- r[r$gene == g, ]
  cat(sprintf("%-5s slope (all / -share18 / -count30): %s | BH p: %s\n", g, paste(sprintf("%.4f", x$slope), collapse = " / "),
              paste(sprintf("%.2g", x$p_BH), collapse = " / ")))
}
cat("wrote refit_slopes.csv\n")
