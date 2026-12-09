# Does afex::mixed warn about the time model as specified (Rmd l. 298)? One gene (FOS), floor-500 Sanity values, messages kept.
suppressPackageStartupMessages({library(afex)})
d <- read.csv(gzfile("../sanity_expt3_floor500_20261013/sanity_long_142.csv.gz"))
x <- d[d$gene == "FOS" & d$treatment != "mock", ]; x$change_media <- as.logical(x$change_media)
withCallingHandlers(m <- mixed(expression ~ total_time * change_media + (1 | sample), data = x, progress = FALSE),
  message = function(e) { cat("MESSAGE:", conditionMessage(e)); invokeRestart("muffleMessage") },
  warning = function(w) { cat("WARNING:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") })
