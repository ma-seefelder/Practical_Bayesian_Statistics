# Ch. 6, Linear mixed model: Sirtuinol follow-up study in HD mice from 8 litters (synthetic data)
#
# Design: HD mice from 8 litters of an in-house colony (3-6 HD pups per litter); each pup is randomized
# individually (coin flip) to vehicle or 50 mg/kg Sirtuinol. Outcome: striatal soluble mHTT (a.u., as in the
# ANOVA example). Litters differ strongly (e.g. CAG-repeat drift between breeders, maternal effects; litter
# effects can explain more variance than the treatment, Lazic & Essioux, BMC Neurosci 2013).
# Assumed truth: litter SD 12, residual SD 7, treatment effect -10 a.u.
# Seed: the first seed in 1:200 with both arms in every litter, at least 10 mice per arm and a chance imbalance
# that puts the "sicker" litters into the Sirtuinol arm (correlation between litter effect and share of treated
# pups > 0.3), so that ignoring the litters gives an inconclusive BF (< 1) while the litter-aware analysis
# gives a strong BF (30 to 300): the scenario of the 2025 slides, now with the correct drug.
#
# Analyses (JASP 0.98.1 engines):
#   1. Bayesian ANOVA ignoring litter (lmBF, r = 0.5) and posterior difference Sirtuinol - vehicle
#   2. Bayesian ANOVA with litter as random factor (lmBF, whichRandom = "litter", r = 1 for random effects):
#      BF for group, with litter in both models
#   3. Bayesian linear mixed model as in JASP (stanova::stanova -> rstanarm::stan_lmer, default rstanarm priors,
#      3 chains, 4000 iterations, 2000 warm-up, adapt_delta 0.8): estimated marginal means and the contrast
#      Sirtuinol - vehicle (emmeans, 95% HPD as in JASP), SD of the litter intercepts, Rhat and ESS.
# Output: ../data/sirtuinol_litters.csv, ../data/lmm.json

source("common.R")
suppressPackageStartupMessages({
  library(rstanarm)
  library(stanova)
  library(emmeans)
  library(posterior)
})

simulate <- function(seed) {
  set.seed(seed)
  nl <- 8
  ids <- paste0("L", 1:nl)
  size <- sample(3:6, nl, replace = TRUE)
  litter <- rep(ids, size)
  u <- setNames(rnorm(nl, 0, 12), ids)
  grp <- ifelse(runif(length(litter)) < 0.5, "vehicle", "Sirtuinol")
  y <- round(100 + u[litter] - 10 * (grp == "Sirtuinol") + rnorm(length(litter), 0, 7), 1)
  d <- data.frame(mouse = sprintf("M%02d", seq_along(y)), litter = factor(litter, ids),
                  group = factor(grp, c("vehicle", "Sirtuinol")), mhtt = y)
  list(d = d, u = u)
}

bf_naive <- function(d) lmBF(mhtt ~ group, d, rscaleFixed = r_fixed, progress = FALSE)
bf_litter <- function(d, iterations) {
  f <- lmBF(mhtt ~ group + litter, d, whichRandom = "litter", rscaleFixed = r_fixed, rscaleRandom = r_random,
            iterations = iterations, progress = FALSE)
  n0 <- lmBF(mhtt ~ litter, d, whichRandom = "litter", rscaleRandom = r_random, iterations = iterations, progress = FALSE)
  f / n0
}

for (seed in 1:200) {
  s <- simulate(seed); d <- s$d
  if (min(table(d$group)) < 10 || any(table(d$litter, d$group) == 0)) next
  conf <- cor(tapply(d$group == "Sirtuinol", d$litter, mean), s$u)
  if (conf <= 0.3) next
  naive <- exp(bf_naive(d)@bayesFactor$bf)
  set.seed(1)
  lit <- exp(bf_litter(d, 2e4)@bayesFactor$bf)
  if (naive < 1 && lit > 30 && lit < 300) break
}
cat("seed:", seed, "\n")
write.csv(d, file.path(data_dir, "sirtuinol_litters.csv"), row.names = FALSE)

## 1. litter ignored
set.seed(2026)
b_naive <- bf_naive(d)
p_naive <- as.matrix(posterior(b_naive, iterations = 1e5, progress = FALSE))
diff_naive <- summ(p_naive[, "group-Sirtuinol"] - p_naive[, "group-vehicle"])

## 2. litter as random factor (Bayesian ANOVA, JASP "Random factors")
set.seed(2026)
b_lit <- bf_litter(d, 1e5)
p_lit <- as.matrix(posterior(lmBF(mhtt ~ group + litter, d, whichRandom = "litter", rscaleFixed = r_fixed,
                                  rscaleRandom = r_random, progress = FALSE), iterations = 1e5, progress = FALSE))
diff_lit <- summ(p_lit[, "group-Sirtuinol"] - p_lit[, "group-vehicle"])

## 3. Bayesian LMM as in JASP (BLMM: stanova with contr.bayes, rstanarm default priors)
contr.bayes <- stanova::contr.bayes
fit <- stanova(mhtt ~ group + (1 | litter), data = d, check_contrasts = "contr.bayes", model_fun = "lmer",
               chains = 3, iter = 4000, warmup = 2000, adapt_delta = 0.8, control = list(max_treedepth = 10),
               seed = 2026, refresh = 0)
emm <- emmeans(fit, specs = "group")
emm_df <- as.data.frame(summary(emm, level = 0.95))
con <- as.data.frame(summary(contrast(emm, list("Sirtuinol - vehicle" = c(-1, 1))), level = 0.95))
dr <- as_draws_df(fit$stanfit)
sd_litter <- summ(sqrt(dr[["Sigma[litter:(Intercept),(Intercept)]"]]))
sd_resid <- summ(dr[["sigma"]])
conv <- summarise_draws(subset_draws(as_draws_array(fit$stanfit),
                                     variable = c("(Intercept)", "group1", "sigma", "Sigma[litter:(Intercept),(Intercept)]")),
                        "rhat", "ess_bulk", "ess_tail")

lit_tab <- do.call(rbind, lapply(levels(d$litter), function(l) {
  s <- d[d$litter == l, ]
  data.frame(litter = l, n = nrow(s), n_sirtuinol = sum(s$group == "Sirtuinol"), mean = mean(s$mhtt))
}))
lit_tab$true_u <- unname(s$u[lit_tab$litter])   # simulated litter effect (not known in practice)
# LMM estimate of each litter's vehicle level (posterior median of the linear predictor), used to order the figure
nd <- data.frame(group = factor("vehicle", levels(d$group)), litter = factor(lit_tab$litter, levels(d$litter)))
lp <- rstanarm::posterior_linpred(fit, newdata = nd)
lit_tab$vehicle_level <- apply(lp, 2, median)

res <- list(
  design = list(n_litters = 8, sd_litter = 12, sd_res = 7, effect_true = -10, seed = seed),
  data = d, litters = lit_tab,
  naive = list(BF10 = exp(b_naive@bayesFactor$bf), error = 100 * b_naive@bayesFactor$error, diff = as.list(diff_naive)),
  litter_random = list(BF10 = exp(b_lit@bayesFactor$bf), error = 100 * b_lit@bayesFactor$error, diff = as.list(diff_lit)),
  lmm = list(emm = emm_df, contrast = con, sd_litter = as.list(sd_litter), sd_resid = as.list(sd_resid),
             convergence = as.data.frame(conv), rhat_max = max(conv$rhat), ess_bulk_min = min(conv$ess_bulk),
             ess_tail_min = min(conv$ess_tail),
             settings = list(chains = 3, iter = 4000, warmup = 2000, adapt_delta = 0.8, seed = 2026))
)
str(res[c("naive", "litter_random")]); print(emm_df); print(con); print(conv); print(sd_litter)
write_json_file(res, "lmm.json")
