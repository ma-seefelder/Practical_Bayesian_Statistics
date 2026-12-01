# Uses BayesFactor as bundled with JASP 0.98.1 (same engine as JASP's Bayesian t-test).
# Prepend the library that holds these packages, e.g. .libPaths(c("<path-to-jasp-r-library>", .libPaths()))
suppressPackageStartupMessages(library(BayesFactor))
res <- data.frame()
for (n in c(3, 4, 5, 6, 10, 20)) {
  df <- 2 * n - 2
  for (p in c(0.05, 0.01)) {
    t <- qt(1 - p / 2, df)
    bf <- exp(ttest.tstat(t = t, n1 = n, n2 = n, rscale = sqrt(2) / 2)$bf)
    d <- t * sqrt(2 / n)   # observed Cohen's d for equal groups
    res <- rbind(res, data.frame(n = n, p = p, t = t, d = d, BF10 = bf))
  }
}
print(res, digits = 3)
jsonlite_ok <- requireNamespace("jsonlite", quietly = TRUE)
if (jsonlite_ok) writeLines(jsonlite::toJSON(res, digits = 4, pretty = TRUE), "small_n.json")
