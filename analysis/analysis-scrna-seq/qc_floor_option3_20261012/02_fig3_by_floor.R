# Option 3 exploration, Fig 3: the Rmd's three models per gene for the 143 on the Sanity values
# (../sanity_expt3_20261012/sanity_long_143.csv.gz), restricted to the paper's QC cells and then to each floor; each
# coefficient's own lmerTest t-test. Cells are excluded after Sanity (03_presanity_check tests whether that matters).
# Rscript 02_fig3_by_floor.R 2>&1 | tee 02_fig3_by_floor.out.txt -> fig3_by_floor.csv
suppressPackageStartupMessages({library(lme4); library(lmerTest)})
d <- read.csv(gzfile("../sanity_expt3_20261012/sanity_long_143.csv.gz"))
q <- read.csv(gzfile("cells_qc.csv.gz"))
q$sample <- tolower(sub("GuHCl", "guhcl", q$sample_id))
m <- match(paste(d$sample, d$barcode), paste(q$sample, q$barcode)); stopifnot(!anyNA(m))
for (f in c("paper_qc", "share19", "f_g200", "f_g500", "f_mad5", "f_mad3")) d[[f]] <- as.logical(q[[f]][m])
d$treatment <- factor(d$treatment, levels = c("mock", "30_0", "60_0", "60_30_guhcl", "60_30_medium", "60_60_medium"))
d$change_media <- as.logical(d$change_media)
SC <- list(all_cells = rep(TRUE, nrow(d)), paper_qc = d$paper_qc, paper_qc_excl19 = d$paper_qc & !d$share19,
           paper_qc_g200 = d$paper_qc & d$f_g200, paper_qc_g500 = d$paper_qc & d$f_g500,
           paper_qc_mad5 = d$paper_qc & d$f_mad5, paper_qc_mad3 = d$paper_qc & d$f_mad3)
co <- function(f, term) summary(f)$coefficients[term, c("Estimate", "Pr(>|t|)")]
out <- list()
for (s in names(SC)) {
  x0 <- d[SC[[s]], ]; ncell <- length(unique(paste(x0$sample, x0$cell)))
  pvk <- mean(unique(x0[x0$treatment != "mock", c("sample", "cell", "PV_genome")])$PV_genome) -
         mean(unique(x0[x0$treatment == "mock", c("sample", "cell", "PV_genome")])$PV_genome)
  for (g in unique(d$gene)) {
    x <- x0[x0$gene == g, ]; xi <- x[x$treatment != "mock", ]
    a <- co(lmer(expression ~ treatment + (1 | sample), data = x), "treatment30_0")
    b <- co(lmer(expression ~ PV_genome + (1 | sample), data = xi), "PV_genome")
    tm <- lmer(expression ~ total_time * change_media + (1 | sample), data = xi)
    t1 <- co(tm, "total_time"); t2 <- co(tm, "change_mediaTRUE"); t3 <- co(tm, "total_time:change_mediaTRUE")
    out[[length(out) + 1]] <- data.frame(scenario = s, cells = ncell, pv_scale = pvk, gene = g,
      coef_Infection = a[[1]], p_Infection = a[[2]], coef_PV = b[[1]] * pvk, p_PV = b[[2]],
      coef_Time = 60 * t1[[1]], p_Time = t1[[2]], coef_GuHCl_removal = t2[[1]], p_GuHCl_removal = t2[[2]],
      coef_Time_x_GuHCl = 60 * t3[[1]], p_Time_x_GuHCl = t3[[2]])
  }
  cat(s, "done:", ncell, "cells, PV scale", round(pvk, 4), "\n")
}
r <- do.call(rbind, out); write.csv(r, "fig3_by_floor.csv", row.names = FALSE)
eff <- c("Infection", "PV", "Time", "GuHCl_removal", "Time_x_GuHCl")
cat("\nBH < 0.05 across the 143, own tests\n"); cat(sprintf("%-18s %6s %s\n", "scenario", "cells", paste(sprintf("%14s", eff), collapse = "")))
base <- r[r$scenario == "all_cells", ]
for (s in names(SC)) {
  x <- r[r$scenario == s, ]; n <- sapply(eff, function(e) sum(p.adjust(x[[paste0("p_", e)]], "BH") < 0.05))
  cat(sprintf("%-18s %6d %s\n", s, x$cells[1], paste(sprintf("%14d", n), collapse = "")))
}
cat("\nViral RNA/cell, genes gained/lost vs all cells:\n")
b0 <- p.adjust(base$p_PV, "BH") < 0.05
for (s in names(SC)[-1]) {
  x <- r[r$scenario == s, ]; b1 <- p.adjust(x$p_PV, "BH") < 0.05
  cat(sprintf("  %-18s +%s | -%s\n", s, paste(x$gene[b1 & !b0], collapse = ","), paste(x$gene[b0 & !b1], collapse = ",")))
}
