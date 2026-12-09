# option 2: read GuHCl removal at total_time = 90 min. Refit the time model for the 142 (floor-500 Sanity
# values) with time centred at 90 min; own lmerTest t-tests. Only change_mediaTRUE changes; time and time x GuHCl are unchanged.
# Rscript refit_t90.R | tee refit_t90.out.txt -> time_model_t90.csv
suppressPackageStartupMessages({library(lme4); library(lmerTest)})
d <- read.csv(gzfile("../sanity_expt3_floor500_20261013/sanity_long_142.csv.gz"))
d <- d[d$treatment != "mock", ]; d$change_media <- as.logical(d$change_media); d$t90 <- d$total_time - 90
r <- do.call(rbind, lapply(unique(d$gene), function(g) {
  co <- summary(lmer(expression ~ t90 * change_media + (1 | sample), data = d[d$gene == g, ]))$coefficients
  data.frame(gene = g, coef_Time = 60 * co["t90", 1], p_Time = co["t90", 5], coef_GuHCl_removal_t90 = co["change_mediaTRUE", 1],
             p_GuHCl_removal_t90 = co["change_mediaTRUE", 5], coef_Time_x_GuHCl = 60 * co["t90:change_mediaTRUE", 1], p_Time_x_GuHCl = co["t90:change_mediaTRUE", 5])
}))
write.csv(r, "time_model_t90.csv", row.names = FALSE); cat("wrote time_model_t90.csv (", nrow(r), "genes )\n")
