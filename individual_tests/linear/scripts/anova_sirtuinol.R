# Ch. 6, Bayesian one-way ANOVA: Sirtuinol dose-response in HD mice (synthetic data)
#
# Design: 30 HD mice, randomized 10/10/10 to vehicle, 10 mg/kg ("low") or 50 mg/kg ("high") Sirtuinol for 4 weeks.
# Outcome: striatal soluble mHTT (immunoassay, arbitrary units; vehicle mean ~ 100).
# Assumed truth: means 100 / 92 / 82, residual SD 13 (between-mouse CV ~ 13%), i.e. d = 0.6 (low) and 1.4 (high).
# Seed: the first seed in 1:100 whose data give an omnibus BF10 between 30 and 300, a clear high-vs-vehicle
# comparison (BF > 30), an inconclusive low-vs-vehicle comparison (1 < BF < 3) and an ordered sample
# (vehicle > low > high), so that the slides show a strong omnibus result next to a borderline post hoc result.
#
# Analyses (same engines as JASP 0.98.1, see common.R):
#   1. Bayesian ANOVA (BayesFactor::lmBF, r = 0.5): model comparison table
#   2. Post hoc tests (default t-tests, r = 0.707, prior odds corrected for multiplicity)
#   3. Posterior of the group means and differences under the group model ("Single model inference")
#   4. Order-restricted hypothesis vehicle > low > high (JASP module Bain: bain::bain on lm(y ~ dose - 1));
#      cross-check with the encompassing-prior Bayes factor from the BayesFactor posterior samples
# Output: ../data/sirtuinol_dose.csv (data for JASP), ../data/anova.json (all numbers on the slides)

source("common.R")
suppressPackageStartupMessages(library(bain))

doses <- c("vehicle", "low", "high")
mu_true <- c(vehicle = 100, low = 92, high = 82)
sd_true <- 13

simulate <- function(seed) {
  set.seed(seed)
  d <- data.frame(dose = rep(doses, each = 10), stringsAsFactors = FALSE)
  d$mhtt <- round(mu_true[d$dose] + rnorm(nrow(d), 0, sd_true), 1)
  d <- d[sample(nrow(d)), ]                       # random row order (order of dissection)
  d$mouse <- sprintf("M%02d", seq_len(nrow(d)))
  d$dose <- factor(d$dose, levels = doses)
  rownames(d) <- NULL
  d[, c("mouse", "dose", "mhtt")]
}

bf_pair <- function(d, a, b) exp(ttestBF(d$mhtt[d$dose == a], d$mhtt[d$dose == b], rscale = 1 / sqrt(2))@bayesFactor$bf)

for (seed in 1:100) {
  d <- simulate(seed)
  omni <- exp(lmBF(mhtt ~ dose, d, rscaleFixed = r_fixed, progress = FALSE)@bayesFactor$bf)
  m <- tapply(d$mhtt, d$dose, mean)
  ok <- omni > 30 && omni < 300 && bf_pair(d, "vehicle", "high") > 30 &&
    bf_pair(d, "vehicle", "low") > 1 && bf_pair(d, "vehicle", "low") < 3 && m[1] > m[2] && m[2] > m[3]
  if (ok) break
}
cat("seed:", seed, "\n")
write.csv(d, file.path(data_dir, "sirtuinol_dose.csv"), row.names = FALSE)

## 1. model comparison (JASP: Bayesian ANOVA, default settings)
set.seed(2026)
full <- log_bf(mhtt ~ dose, d)
models <- model_table(c("Null model", "dose"), c(0, full[["logbf"]]), c(NA, full[["error"]]))

## 2. post hoc tests
posthoc <- posthoc_table(d$mhtt, d$dose, doses)

## 3. posterior of group means and differences under the group model
set.seed(2026)
post <- posterior(lmBF(mhtt ~ dose, d, rscaleFixed = r_fixed, progress = FALSE), iterations = 1e5, progress = FALSE)
post <- as.matrix(post)
gm <- sapply(doses, function(g) post[, "mu"] + post[, paste0("dose-", g)])
means <- do.call(rbind, lapply(doses, function(g) data.frame(dose = g, t(summ(gm[, g])))))
diffs <- rbind(
  data.frame(contrast = "low - vehicle", t(summ(gm[, "low"] - gm[, "vehicle"]))),
  data.frame(contrast = "high - vehicle", t(summ(gm[, "high"] - gm[, "vehicle"]))),
  data.frame(contrast = "high - low", t(summ(gm[, "high"] - gm[, "low"])))
)

## 4. order-restricted hypothesis vehicle > low > high
set.seed(2026)
fit <- lm(mhtt ~ dose - 1, data = d)
bn <- bain(fit, "dosevehicle > doselow > dosehigh", fraction = 1, standardize = FALSE)
order_bain <- list(BF_u = bn$fit$BF.u[1], BF_c = bn$fit$BF.c[1], PMP_u = bn$fit$PMPb[1],
                   fit = bn$fit$Fit[1], complexity = bn$fit$Com[1])
# encompassing prior (same JZS prior as the ANOVA): posterior share of draws with the order / prior share (1/6)
ordered <- mean(gm[, "vehicle"] > gm[, "low"] & gm[, "low"] > gm[, "high"])
# against the complement (any other order): posterior odds / prior odds (1/6 vs. 5/6)
order_enc <- list(post_share = ordered, prior_share = 1 / 6, BF_order_full = ordered / (1 / 6),
                  BF_order_complement = (ordered / (1 - ordered)) / ((1 / 6) / (5 / 6)),
                  BF_order_null = ordered / (1 / 6) * models$BF10[2])

desc <- do.call(rbind, lapply(doses, function(g) {
  y <- d$mhtt[d$dose == g]
  data.frame(dose = g, n = length(y), mean = mean(y), sd = sd(y))
}))

res <- list(
  design = list(n_per_group = 10, mu_true = as.list(mu_true), sd_true = sd_true, seed = seed,
                dose_mg_kg = list(vehicle = 0, low = 10, high = 50)),
  data = d, descriptives = desc, models = models, posthoc = posthoc,
  group_means = means, differences = diffs, order_bain = order_bain, order_encompassing = order_enc
)
print(models, digits = 4); print(posthoc, digits = 4); print(diffs, digits = 3)
str(order_bain); str(order_enc)
write_json_file(res, "anova.json")
