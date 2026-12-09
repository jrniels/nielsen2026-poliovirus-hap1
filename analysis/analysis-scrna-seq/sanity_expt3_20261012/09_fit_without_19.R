# Downstream check ( follow-up): step 4 without the 19 share-rule cells. Step 4: the Rmd's three models per gene for the 143 (jrn_04_regression_on_expt3_Sanity_250505.Rmd
# l. 284-360), with both tests for every plotted coefficient:
# afex::mixed (type III, Satterthwaite) -> the P_val_* the drawn figure used
# lmerTest t-test on the coefficient itself -> what asks for
# treatment releveled to mock, so treatment30_0 = mu_30_0 - mu_mock = the drawn Infection coefficient.
# Rscript 04_fit.R 2>&1 | tee 04_fit.out.txt
suppressPackageStartupMessages({library(afex); library(lme4); library(lmerTest)})
cat("R", as.character(getRversion()), "| afex", as.character(packageVersion("afex")), "| lme4", as.character(packageVersion("lme4")),
    "| lmerTest", as.character(packageVersion("lmerTest")), "\n")
d <- read.csv(gzfile("sanity_long_143.csv.gz")); p19 <- read.csv("droplets_19_profile.csv"); p19$sample <- tolower(sub("GuHCl", "guhcl", p19$sample_id)); d <- d[!(paste(d$sample, d$barcode) %in% paste(p19$sample, p19$barcode)), ]; cat("excluded the 19 share-rule cells\n")
d$treatment <- factor(d$treatment, levels = c("mock", "30_0", "60_0", "60_30_guhcl", "60_30_medium", "60_60_medium"))
d$change_media <- as.logical(d$change_media)
sc <- read.csv("pv_scale.csv"); pvk <- sc$samp_mean_PV - sc$mock_mean_PV
genes <- unique(d$gene); stopifnot(length(genes) == 143)
cat("cells", length(unique(paste(d$sample, d$cell))), "| PV scale", round(pvk, 4), "\n")
co <- function(f, term) summary(f)$coefficients[term, c("Estimate", "Std. Error", "Pr(>|t|)")]
res <- vector("list", length(genes)); t0 <- Sys.time()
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
  if (i %% 20 == 0) cat(i, "genes,", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}
r <- do.call(rbind, res)
write.csv(r, "fits_143_without19.csv", row.names = FALSE)
cat("wrote fits_143_without19.csv (", nrow(r), "genes )\n")
