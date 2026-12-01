# Bayesian correlation and Bayesian linear regression with model averaging (regression.typ).
# Reproduces the JASP 0.98.1 analyses with the same engines and defaults:
#   - Correlation: bstats::bcor.test, stretched beta prior with width kappa = 1 (JASP default)
#   - Regression: BAS::bas.lm, JZS prior with r = 0.354 (alpha = r^2), Beta-binomial(1, 1) model
#     prior, enumeration of all models ("BAS", No. models = 0); posterior summaries as in JASP's
#     "Posterior summaries of coefficients" (model-averaged, 95% CrI by simulation)
# Uses the R packages bundled with JASP 0.98.1 (BAS 2.0.2, bstats).
#
# Input:  ../data/hd_motor.csv (simulate_hd_motor.R)
# Output: ../data/correlation.json, ../data/regression_bma.json
# Run from the repository root: Rscript individual_tests/regcat/scripts/regression.R

suppressMessages({
  library(BAS)
  library(bstats)
  library(jsonlite)
})
dir <- file.path("individual_tests", "regcat", "data")
d <- read.csv(file.path(dir, "hd_motor.csv"))

# ---- Bayesian Pearson correlations ---------------------------------------------------------
cor_pair <- function(x, y, alternative) {
  b <- bstats::bcor.test(d[[x]], d[[y]], kappa = 1, ciValue = 0.95)
  ci <- bstats::computePearsonCredibleInterval(betaA = b$betaA, betaB = b$betaB, ciValue = 0.95)
  side <- switch(alternative, less = b$less, greater = b$greater, two.sided = b$two.sided)
  list(x = x, y = y, n = side$n, r = side$stat, alternative = alternative,
       bf = side$bf, bf10 = b$two.sided$bf,
       # estimate: unrestricted (two-sided) posterior, as shown by JASP for H1: rho != 0
       median = ci$two.sided$posteriorMedian, lower = ci$two.sided$lowerCi, upper = ci$two.sided$upperCi)
}
correlation <- list(
  cag_onset = cor_pair("cag", "age_onset", "less"),           # H-: rho < 0
  depression_tms = cor_pair("depression", "tms", "two.sided") # H1: rho != 0
)
write_json(correlation, file.path(dir, "correlation.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)

# ---- Bayesian linear regression with model averaging (JASP: Bayesian Linear Regression) ----
predictors <- c("cag", "age", "duration", "nfl_log2", "mhtt_log2", "bmi", "education", "wbc", "depression")
fml <- as.formula(paste("tms ~", paste(predictors, collapse = " + ")))
k <- length(predictors)

set.seed(1)
fit <- bas.lm(fml, data = d, prior = "JZS", alpha = 0.354^2,
              modelprior = beta.binomial(1, 1), method = "BAS",
              initprobs = c(1, rep(0.5, k)), renormalize = TRUE)
fit <- force.heredity.bas(fit) # as in JASP (no effect without interaction terms)
fit$priorprobs <- fit$priorprobs / sum(fit$priorprobs)

# model names and the JASP model comparison table
model_names <- vapply(fit$which, function(w) {
  if (length(w) == 1) "Null model" else paste(fit$namesx[w[-1] + 1], collapse = " + ")
}, "")
ord <- order(fit$postprobs, decreasing = TRUE)
null_idx <- which(lengths(fit$which) == 1)
bf_m <- function(i) (fit$postprobs[i] / (1 - fit$postprobs[i])) / (fit$priorprobs[i] / (1 - fit$priorprobs[i]))
model_row <- function(i) list(
  model = model_names[i], size = length(fit$which[[i]]) - 1,
  prior = fit$priorprobs[i], posterior = fit$postprobs[i], bf_m = bf_m(i),
  bf10_null = exp(fit$logmarg[i] - fit$logmarg[null_idx]), # "Compare to null model"
  bf_best = exp(fit$logmarg[i] - fit$logmarg[ord[1]]),     # "Compare to best model" (JASP default)
  r2 = fit$R2[i]
)
models <- lapply(ord[1:10], model_row)

# inclusion Bayes factors as in JASP (.basregComputeInclusionBF): summed prior/posterior model probabilities
incl_prior <- incl_post <- numeric(k + 1)
for (i in seq_along(fit$which)) {
  idx <- fit$which[[i]] + 1
  incl_prior[idx] <- incl_prior[idx] + fit$priorprobs[i]
  incl_post[idx] <- incl_post[idx] + fit$postprobs[i]
}
bf_incl <- (incl_post / (1 - incl_post)) / (incl_prior / (1 - incl_prior))

# model-averaged coefficients with 95% CrI by simulation (more draws than the JASP default of 1000)
set.seed(1)
cf <- coef(fit, estimator = "BMA")
ci <- confint(cf, level = 0.95, nsim = 10000) # JASP uses 1000 draws (last digit varies)
sds <- sapply(predictors, function(v) sd(d[[v]]))

# each predictor alone vs. the null model: associated on its own, but needed given the others?
alone <- sapply(predictors, function(v) {
  i <- which(vapply(fit$which, function(w) length(w) == 2 && fit$namesx[w[2] + 1] == v, TRUE))
  exp(fit$logmarg[i] - fit$logmarg[null_idx])
})
coefficients <- lapply(seq_len(k), function(j) {
  v <- predictors[j]
  list(name = v, p_incl_prior = incl_prior[j + 1], p_incl = incl_post[j + 1], bf_incl = bf_incl[j + 1],
       mean = cf$postmean[j + 1], sd = cf$postsd[j + 1], lower = ci[j + 1, 1], upper = ci[j + 1, 2],
       sd_x = unname(sds[v]), bf10_alone = unname(alone[v]), r_tms = cor(d$tms, d[[v]]))
})

# median probability model (Barbieri & Berger, 2004): all predictors with P(incl | data) > 0.5
mpm <- predictors[incl_post[-1] > 0.5]
mpm_idx <- which(model_names == paste(mpm, collapse = " + "))

# predictions for two new (hypothetical) patients: BMA vs. median probability model
new <- data.frame(
  cag = c(42, 47), age = c(58, 41), duration = c(4, 4), nfl_log2 = c(11.2, 11.6),
  mhtt_log2 = c(5.9, 6.2), bmi = c(24, 23), education = c(13, 13), wbc = c(6.4, 6.4), depression = c(5, 5)
)
pred_bma <- predict(fit, newdata = new, estimator = "BMA", se.fit = TRUE)
pi_bma <- confint(pred_bma, level = 0.95) # prediction intervals (include the residual variance)
pred_mpm <- predict(fit, newdata = new, estimator = "MPM", se.fit = TRUE)
pi_mpm <- confint(pred_mpm, level = 0.95)
predictions <- lapply(1:2, function(i) c(as.list(new[i, ]),
  list(bma = pred_bma$fit[i], bma_lower = pi_bma[i, 1], bma_upper = pi_bma[i, 2],
       mpm = pred_mpm$fit[i], mpm_lower = pi_mpm[i, 1], mpm_upper = pi_mpm[i, 2])))

out <- list(
  n = nrow(d), k = k, n_models = length(fit$which), prior = "JZS", r_scale = 0.354,
  model_prior = "beta.binomial(1, 1)",
  models = models,
  null = model_row(null_idx),
  coefficients = coefficients,
  intercept = list(mean = cf$postmean[1], lower = ci[1, 1], upper = ci[1, 2]),
  mpm = mpm, mpm_model = model_row(mpm_idx),
  r2_full = summary(lm(fml, data = d))$r.squared,
  cor = list(nfl_mhtt = cor(d$nfl_log2, d$mhtt_log2), cag_age = cor(d$cag, d$age),
             duration_age = cor(d$duration, d$age)),
  predictions = predictions
)
write_json(out, file.path(dir, "regression_bma.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
cat("written: correlation.json, regression_bma.json\n")
