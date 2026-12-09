#: is Fig 3's "GuHCl removal" coefficient the media-change effect at total_time = 0 (time uncentred, in minutes)?
# Refit the time model for the 142 (floor-500 Sanity values) with time as run, and with time centred at 90 min, and
# check change_mediaTRUE(centred) = change_mediaTRUE(raw) + 90 * interaction, with slope and interaction unchanged.
# Rscript check_time_zero.R | tee check_time_zero.out.txt
suppressPackageStartupMessages({library(lme4); library(lmerTest)})
d <- read.csv(gzfile("../sanity_expt3_floor500_20261013/sanity_long_142.csv.gz"))
d <- d[d$treatment != "mock", ]; d$change_media <- as.logical(d$change_media)
cat("total_time values in the time model (minutes):", sort(unique(d$total_time)), "\n")
print(unique(d[, c("treatment", "total_time", "change_media")])[order(unique(d[, c("treatment", "total_time", "change_media")])$total_time), ], row.names = FALSE)
res <- do.call(rbind, lapply(unique(d$gene), function(g) {
  x <- d[d$gene == g, ]
  a <- summary(lmer(expression ~ total_time * change_media + (1 | sample), data = x))$coefficients
  x$t90 <- x$total_time - 90
  b <- summary(lmer(expression ~ t90 * change_media + (1 | sample), data = x))$coefficients
  data.frame(gene = g, rem_raw = a["change_mediaTRUE", 1], p_raw = a["change_mediaTRUE", 5], int = a["total_time:change_mediaTRUE", 1],
             rem_90 = b["change_mediaTRUE", 1], p_90 = b["change_mediaTRUE", 5],
             d_slope = abs(a["total_time", 1] - b["t90", 1]), d_int = abs(a["total_time:change_mediaTRUE", 1] - b["t90:change_mediaTRUE", 1]))
}))
cat(sprintf("genes %d | max |rem_90 - (rem_raw + 90*int)| = %.2e | max |slope diff| %.2e | max |interaction diff| %.2e\n", nrow(res),
            max(abs(res$rem_90 - (res$rem_raw + 90 * res$int))), max(res$d_slope), max(res$d_int)))
cat(sprintf("GuHCl removal BH < 0.05 across the 142: at t = 0 (as run) %d; at t = 90 min %d\n",
            sum(p.adjust(res$p_raw, "BH") < 0.05), sum(p.adjust(res$p_90, "BH") < 0.05)))
cat("cross-check vs the figure's values:", isTRUE(all.equal(res$rem_raw,
    read.csv("../sanity_expt3_floor500_20261013/fits_142.csv")$coef_GuHCl_removal[match(res$gene, read.csv("../sanity_expt3_floor500_20261013/fits_142.csv")$gene)])), "\n")
