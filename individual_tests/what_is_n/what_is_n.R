# "What is N?" - synthetic Western blot data set with technical replicates (Ch. 6, Linear Mixed Models)
#
# Design: 2 groups (Control, Treated) x 3 independent cell cultures per group x 3 lanes per lysate.
# Outcome: relative mHTT level (mHTT / beta-actin band intensity; control mean ~ 1).
# Assumed variation (realistic for Western blots): biological SD between cultures 0.15,
# technical SD between lanes of the same lysate 0.06; true treatment effect -0.30.
#
# Three analyses with BayesFactor as bundled with JASP 0.98.1 (same engine as JASP):
#   1. Bayesian independent t-test on all 9 lanes per group (pseudoreplication)
#   2. Bayesian independent t-test on the 3 culture means per group (correct n)
#   3. Bayesian mixed model with a random intercept per culture
#      (= JASP Bayesian ANOVA with "culture" as random factor; the random factor is in every model)
# Default priors as in JASP: t-test r = 0.707, ANOVA fixed effects r = 0.5, random effects r = 1.
#
# Prepend the library that holds these packages, e.g.
#   .libPaths(c("<path-to-jasp-r-library>", .libPaths()))
# Run from this folder: Rscript what_is_n.R  -> writes western_blot.csv and what_is_n.json

suppressPackageStartupMessages(library(BayesFactor))

set.seed(2026)
effect <- -0.30; sd_bio <- 0.15; sd_tech <- 0.06
d <- expand.grid(lane = 1:3, cult = 1:3, group = c("Control", "Treated"), stringsAsFactors = FALSE)
d$culture <- paste0(substr(d$group, 1, 1), d$cult)       # C1..C3, T1..T3 (6 independent cultures)
culture_dev <- setNames(rnorm(6, 0, sd_bio), unique(d$culture))
d$level <- 1 + ifelse(d$group == "Treated", effect, 0) + culture_dev[d$culture] +
  rnorm(nrow(d), 0, sd_tech)
# round first, so that the CSV loaded into JASP reproduces exactly the numbers below
d$level <- round(d$level, 3)
d <- d[, c("group", "culture", "lane", "level")]
write.csv(d, "western_blot.csv", row.names = FALSE)

d$group <- factor(d$group); d$culture <- factor(d$culture)
lanes_t <- d$level[d$group == "Treated"]; lanes_c <- d$level[d$group == "Control"]
m <- aggregate(level ~ group + culture, d, mean)
means_t <- m$level[m$group == "Treated"]; means_c <- m$level[m$group == "Control"]

# 1. pseudoreplication: every lane counted as an independent observation
bf_lanes <- extractBF(ttestBF(lanes_t, lanes_c, rscale = "medium"))
# 2. one value per independent culture
bf_means <- extractBF(ttestBF(means_t, means_c, rscale = "medium"))
# 3. mixed model: culture as random intercept, included in both models
#    Monte Carlo estimate: across seeds it varies between about 1.81 and 1.91 (mean 1.86),
#    so JASP may show 1.8 or 1.9; the conclusion (anecdotal evidence) does not change.
set.seed(2026)
full <- lmBF(level ~ group + culture, data = d, whichRandom = "culture", iterations = 1e5, progress = FALSE)
null <- lmBF(level ~ culture, data = d, whichRandom = "culture", iterations = 1e5, progress = FALSE)
bf_lmm <- extractBF(full / null)

res <- list(
  design = list(groups = 2, cultures_per_group = 3, lanes_per_culture = 3,
                effect = effect, sd_bio = sd_bio, sd_tech = sd_tech, seed = 2026),
  data = d,
  culture_means = data.frame(group = as.character(m$group), culture = as.character(m$culture),
                             level = round(m$level, 4)),
  results = data.frame(
    analysis = c("lanes", "means", "lmm"),
    n_per_group = c(9, 3, 3),
    BF10 = c(bf_lanes$bf, bf_means$bf, bf_lmm$bf),
    error = c(bf_lanes$error, bf_means$error, bf_lmm$error),
    p_classical = c(t.test(lanes_t, lanes_c, var.equal = TRUE)$p.value,
                    t.test(means_t, means_c, var.equal = TRUE)$p.value, NA)
  )
)
print(res$results, digits = 3)
writeLines(jsonlite::toJSON(res, digits = 6, pretty = TRUE, dataframe = "rows", auto_unbox = TRUE, na = "null"),
           "what_is_n.json")
