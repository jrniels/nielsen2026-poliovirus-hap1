# step 2: does each afex F-test (P_val_*) test the lme4 coefficient Fig 3 plots?
# Simulated data with expt 3's non-mock design (Rmd l. 232-245, 291-315); the question is about coding, not data.
suppressPackageStartupMessages({library(afex); library(lme4)})
cat("afex", as.character(packageVersion("afex")), "| lme4", as.character(packageVersion("lme4")),
    "| lmerTest", as.character(packageVersion("lmerTest")), "| mixed() default method:", eval(formals(afex::mixed)$method)[1], "\n")
set.seed(1)
smp <- data.frame(sample = c("30_0_a","30_0_b","60_0_a","60_0_b","60_30_guhcl_a","60_30_guhcl_b",
                             "60_30_medium_a","60_30_medium_b","60_60_medium_a","60_60_medium_b"),
                  total_time = c(30,30,60,60,90,90,90,90,120,120))
smp$change_media <- grepl("medium", smp$sample)          # logical, as the Rmd builds it
d <- smp[rep(1:10, each = 150), ]
re <- rnorm(10, 0, 0.15)[rep(1:10, each = 150)]
run <- function(b_time, b_media, b_int, b_pv) {
  d$PV_genome <- rnorm(nrow(d), 0, 1) + d$total_time / 60
  d$expression <- -10 + b_time * d$total_time + b_media * d$change_media + b_int * d$total_time * d$change_media +
                  b_pv * d$PV_genome + re + rnorm(nrow(d), 0, 1)
  a  <- suppressMessages(mixed(expression ~ total_time * change_media + (1 | sample), data = d, progress = FALSE))
  l  <- lmerTest::lmer(expression ~ total_time * change_media + (1 | sample), data = d)
  ap <- suppressMessages(mixed(expression ~ PV_genome + (1 | sample), data = d, progress = FALSE))
  lp <- lmerTest::lmer(expression ~ PV_genome + (1 | sample), data = d)
  ct <- summary(l)$coefficients; cp <- summary(lp)$coefficients
  data.frame(term = c("time", "change media", "time x media", "PV"),
             afex_p = c(a$anova_table$`Pr(>F)`, ap$anova_table$`Pr(>F)`),
             lme4_coef_p = c(ct[2:4, "Pr(>|t|)"], cp[2, "Pr(>|t|)"]),
             afex_F = c(a$anova_table$F, ap$anova_table$F),
             t_sq = c(ct[2:4, "t value"]^2, cp[2, "t value"]^2), row.names = NULL)
}
# scenario A: reference-level (no media change) slope zero, media-change slope steep -> a contr.sum "time" test would see it
cat("\nA: slope 0 without media change, +0.01/min with it\n"); print(run(0, 0, 0.01, 0.2), digits = 3)
# scenario B: slopes equal and opposite -> averaged slope 0, reference slope non-zero
cat("\nB: slope +0.005/min without media change, -0.005/min with it\n"); print(run(0.005, 0.5, -0.01, 0), digits = 3)
d$cm <- d$change_media
cat("\ncontrasts afex applies to the logical change_media:\n")
a <- suppressMessages(mixed(expression ~ total_time * change_media + (1 | sample), data = transform(d, expression = rnorm(nrow(d))), progress = FALSE))
print(colnames(model.matrix(a$full_model)))

# What afex's "time" row tests: the slope averaged over the two media tracks, b_time + 0.5 * b_int?
cat("\nafex time p against lmerTest contrasts (reference slope; equal-weight average slope):\n")
for (sc in list(c(0, 0, 0.01), c(0.005, 0.5, -0.01), c(0.002, 0, 0.003))) {
  d$expression <- -10 + sc[1] * d$total_time + sc[2] * d$change_media + sc[3] * d$total_time * d$change_media + re + rnorm(nrow(d))
  a <- suppressMessages(mixed(expression ~ total_time * change_media + (1 | sample), data = d, progress = FALSE))
  l <- lmerTest::lmer(expression ~ total_time * change_media + (1 | sample), data = d)
  cat(sprintf("  slopes %.3f / %.3f: afex %.4g | ref slope %.4g | average slope %.4g\n", sc[1], sc[1] + sc[3],
      a$anova_table$`Pr(>F)`[1], lmerTest::contest(l, c(0, 1, 0, 0))$`Pr(>F)`,
      lmerTest::contest(l, c(0, 1, 0, 0.5))$`Pr(>F)`))
}
