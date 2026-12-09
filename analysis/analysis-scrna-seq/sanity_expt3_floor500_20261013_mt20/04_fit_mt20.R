#, Sanity at < 20% mt, step 4: Fig 4's models. 2026-12-06.
#../sanity_expt3_floor500_20261013/04_fit.R verbatim in the model code (the Rmd's three models per gene, afex and lmerTest
# tests, treatment releveled to mock), plus, in the same loop,../r292_time_centering_20261015/refit_t90.R's time model
# centred at 90 min.
# Rscript 04_fit_mt20.R <long table> <pv scale> <out fits> <out t90>
# check: Rscript 04_fit_mt20.R../sanity_expt3_floor500_20261013/sanity_long_142.csv.gz \
#../sanity_expt3_floor500_20261013/pv_scale.csv check10_fits.csv check10_t90.csv
# 20%: Rscript 04_fit_mt20.R sanity_long_142_mt20.csv.gz pv_scale_mt20.csv fits_142_mt20.csv time_model_t90_mt20.csv
suppressPackageStartupMessages({library(afex); library(lme4); library(lmerTest)})
a <- commandArgs(trailingOnly = TRUE); stopifnot(length(a) == 4)
cat("R", as.character(getRversion()), "| afex", as.character(packageVersion("afex")), "| lme4", as.character(packageVersion("lme4")),
    "| lmerTest", as.character(packageVersion("lmerTest")), "\n")
d <- read.csv(gzfile(a[1]))
d$treatment <- factor(d$treatment, levels = c("mock", "30_0", "60_0", "60_30_guhcl", "60_30_medium", "60_60_medium"))
d$change_media <- as.logical(d$change_media)
sc <- read.csv(a[2]); pvk <- sc$samp_mean_PV - sc$mock_mean_PV
genes <- unique(d$gene); stopifnot(length(genes) == 142)
cat("input", a[1], "| cells", length(unique(paste(d$sample, d$cell))), "| PV scale", round(pvk, 4), "\n")
co <- function(f, term) summary(f)$coefficients[term, c("Estimate", "Std. Error", "Pr(>|t|)")]
res <- vector("list", length(genes)); r90 <- vector("list", length(genes)); t0 <- Sys.time()
for (i in seq_along(genes)) {
  x <- d[d$gene == genes[i], ]; xi <- x[x$treatment != "mock", ]
  a_tr <- suppressMessages(mixed(expression ~ treatment + (1 | sample), data = x, progress = FALSE))
  l_tr <- lmer(expression ~ treatment + (1 | sample), data = x)
  a_pv <- suppressMessages(mixed(expression ~ PV_genome + (1 | sample), data = xi, progress = FALSE))
  l_pv <- lmer(expression ~ PV_genome + (1 | sample), data = xi)
  a_tm <- suppressMessages(mixed(expression ~ total_time * change_media + (1 | sample), data = xi, progress = FALSE))
  l_tm <- lmer(expression ~ total_time * change_media + (1 | sample), data = xi)
  inf <- co(l_tr, "treatment30_0"); pv <- co(l_pv, "PV_genome"); tm <- co(l_tm, "total_time")
  cm <- co(l_tm, "change_mediaTRUE"); ix <- co(l_tm, "total_time:change_mediaTRUE")
  avg <- lmerTest::contest(l_tm, c(0, 1, 0, 0.5))
  res[[i]] <- data.frame(gene = genes[i],
    coef_Infection = inf[[1]], coef_PV = pv[[1]] * pvk, coef_Time = 60 * tm[[1]], coef_GuHCl_removal = cm[[1]],
    coef_Time_x_GuHCl = 60 * ix[[1]],
    p_own_Infection = inf[[3]], p_own_PV = pv[[3]], p_own_Time = tm[[3]], p_own_GuHCl_removal = cm[[3]], p_own_Time_x_GuHCl = ix[[3]],
    p_afex_treat = a_tr$anova_table$`Pr(>F)`[1], p_afex_PV = a_pv$anova_table$`Pr(>F)`[1],
    p_afex_time = a_tm$anova_table$`Pr(>F)`[1], p_afex_change_media = a_tm$anova_table$`Pr(>F)`[2],
    p_afex_time_x_media = a_tm$anova_table$`Pr(>F)`[3], p_avg_slope_contest = avg$`Pr(>F)`,
    coef_Time_avg_slope = 60 * (tm[[1]] + 0.5 * ix[[1]]))
  # refit_t90.R's model, verbatim
  xi$t90 <- xi$total_time - 90
  c9 <- summary(lmer(expression ~ t90 * change_media + (1 | sample), data = xi))$coefficients
  r90[[i]] <- data.frame(gene = genes[i], coef_Time = 60 * c9["t90", 1], p_Time = c9["t90", 5],
    coef_GuHCl_removal_t90 = c9["change_mediaTRUE", 1], p_GuHCl_removal_t90 = c9["change_mediaTRUE", 5],
    coef_Time_x_GuHCl = 60 * c9["t90:change_mediaTRUE", 1], p_Time_x_GuHCl = c9["t90:change_mediaTRUE", 5])
  if (i %% 20 == 0) cat(i, "genes,", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}
write.csv(do.call(rbind, res), a[3], row.names = FALSE)
write.csv(do.call(rbind, r90), a[4], row.names = FALSE)
cat("wrote", a[3], "and", a[4], "(", length(genes), "genes )\n")
