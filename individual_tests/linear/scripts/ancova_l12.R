# Ch. 6, Bayesian ANCOVA: Compound L-12 Phase II trial, final LDL adjusted for baseline LDL (synthetic data)
#
# Design: 40 adults with elevated LDL cholesterol, randomized 1:1 (20/20) to placebo or L-12 for 6 months.
# Outcome: LDL-C after 6 months (mg/dL); pre-specified covariate: baseline LDL-C (prognostic for the outcome;
# classical trial ANCOVA, Vickers & Altman, BMJ 2001). No baseline test: differences at baseline are chance.
# Assumed truth: baseline ~ N(165, 22) truncated at 130 mg/dL (inclusion criterion; values below are redrawn);
# final = 165 + 0.75 (baseline - 165)
# - 4 (placebo drift) - 18 (L-12, about -11%) + noise (SD 15, within-person CV ~ 9%), giving a
# baseline-final correlation of ~0.7.
# Seed: the first seed in 1:100 with a small chance imbalance at baseline (|difference| < 3 mg/dL), an
# inconclusive unadjusted comparison (1 < BF10 < 3), a strong adjusted comparison (30 < BF < 300) and no hint of
# non-parallel slopes (BF10 of the Group x Baseline term < 0.5): the gain from the covariate is precision only.
#
# Analyses as JASP 0.98.1 Bayesian ANCOVA (fixed r = 0.5, covariate r = 0.354, uniform model prior):
#   model comparison table, BF for Group adjusted for baseline = BF(Group + Baseline) / BF(Baseline),
#   Bayesian ANOVA without the covariate, slope check (model with Group x Baseline), posterior of the
#   adjusted and the unadjusted difference (L-12 - Placebo) under the respective model.
# Output: ../data/l12_ldl.csv, ../data/ancova.json

source("common.R")

simulate <- function(seed) {
  set.seed(seed)
  n <- 40
  base <- rnorm(n, 165, 22)
  while (any(base < 130)) base[base < 130] <- rnorm(sum(base < 130), 165, 22)   # truncated normal
  base <- round(base)
  grp <- sample(rep(c("Placebo", "L-12"), each = n / 2))      # randomization list, recruitment order
  final <- round(165 + 0.75 * (base - 165) - 4 - 18 * (grp == "L-12") + rnorm(n, 0, 15))
  data.frame(patient = sprintf("P%02d", 1:n), group = factor(grp, c("Placebo", "L-12")),
             ldl_baseline = base, ldl_6m = final)
}

bf_of <- function(f, d) lmBF(f, d, rscaleFixed = r_fixed, rscaleCont = r_cont, progress = FALSE)

for (seed in 1:100) {
  d <- simulate(seed)
  g <- bf_of(ldl_6m ~ group, d); b <- bf_of(ldl_6m ~ ldl_baseline, d)
  gb <- bf_of(ldl_6m ~ group + ldl_baseline, d)
  gbi <- bf_of(ldl_6m ~ group + ldl_baseline + group:ldl_baseline, d)
  bf_g <- exp(g@bayesFactor$bf); bf_adj <- exp((gb / b)@bayesFactor$bf); bf_int <- exp((gbi / gb)@bayesFactor$bf)
  dbase <- diff(tapply(d$ldl_baseline, d$group, mean))
  if (abs(dbase) < 3 && bf_g > 1 && bf_g < 3 && bf_adj > 30 && bf_adj < 300 && bf_int < 0.5) break
}
cat("seed:", seed, "\n")
write.csv(d, file.path(data_dir, "l12_ldl.csv"), row.names = FALSE)

## model comparison as in JASP (4 models)
set.seed(2026)
fs <- list(ldl_6m ~ group, ldl_6m ~ ldl_baseline, ldl_6m ~ group + ldl_baseline)
lb <- t(sapply(fs, log_bf, data = d))
models <- model_table(c("Null model", "group", "ldl_baseline", "group + ldl_baseline"),
                      c(0, lb[, "logbf"]), c(NA, lb[, "error"]))
bf_group_adjusted <- models$BF10[4] / models$BF10[3]
bf_group_unadjusted <- models$BF10[2]
# the same comparison as JASP shows it when ldl_baseline is ticked "Add to null model" (Model section)
models_nuisance <- model_table(c("Null model (incl. ldl_baseline)", "group + ldl_baseline"),
                               c(0, lb[3, "logbf"] - lb[2, "logbf"]), c(NA, sqrt(lb[2, "error"]^2 + lb[3, "error"]^2)))

## slope homogeneity: Group x Baseline interaction added to the ANCOVA model
set.seed(2026)
lbi <- log_bf(ldl_6m ~ group + ldl_baseline + group:ldl_baseline, d)
bf_interaction <- exp(lbi[["logbf"]] - lb[3, "logbf"])

## posterior of the difference L-12 - Placebo with and without the covariate
draws <- function(f) {
  set.seed(2026)
  as.matrix(posterior(bf_of(f, d), iterations = 1e5, progress = FALSE))
}
p_adj <- draws(ldl_6m ~ group + ldl_baseline)
p_raw <- draws(ldl_6m ~ group)
diff_adj <- p_adj[, "group-L-12"] - p_adj[, "group-Placebo"]
diff_raw <- p_raw[, "group-L-12"] - p_raw[, "group-Placebo"]
estimates <- rbind(data.frame(analysis = "ANCOVA (adjusted for baseline LDL)", t(summ(diff_adj))),
                   data.frame(analysis = "ANOVA (no covariate)", t(summ(diff_raw))))
estimates$width <- estimates$hi - estimates$lo
slope <- summ(p_adj[, "ldl_baseline-ldl_baseline"])

## parallel regression lines for the figure (posterior medians under the ANCOVA model; covariate centred)
xbar <- mean(d$ldl_baseline)
lines <- data.frame(group = c("Placebo", "L-12"),
                    intercept_at_mean = c(median(p_adj[, "mu"] + p_adj[, "group-Placebo"]),
                                          median(p_adj[, "mu"] + p_adj[, "group-L-12"])),
                    slope = slope[["median"]], xbar = xbar)

desc <- do.call(rbind, lapply(levels(d$group), function(g) {
  s <- d[d$group == g, ]
  data.frame(group = g, n = nrow(s), base_mean = mean(s$ldl_baseline), base_sd = sd(s$ldl_baseline),
             final_mean = mean(s$ldl_6m), final_sd = sd(s$ldl_6m),
             r = cor(s$ldl_baseline, s$ldl_6m))
}))

res <- list(
  design = list(n_per_arm = 20, effect_true = -18, slope_true = 0.75, sd_res = 15, seed = seed),
  data = d, descriptives = desc, models = models, models_nuisance = models_nuisance,
  bf_group_adjusted = bf_group_adjusted, bf_group_unadjusted = bf_group_unadjusted,
  bf_interaction = bf_interaction, estimates = estimates, slope = as.list(slope), lines = lines,
  cor_all = cor(d$ldl_baseline, d$ldl_6m)
)
print(models, digits = 4); print(models_nuisance, digits = 4)
cat("BF group adjusted:", bf_group_adjusted, " unadjusted:", bf_group_unadjusted, " interaction:", bf_interaction, "\n")
print(estimates, digits = 3); print(desc, digits = 3)
write_json_file(res, "ancova.json")
