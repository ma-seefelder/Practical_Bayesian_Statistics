# Ch. 6, Bayesian repeated-measures ANOVA: Sirtuinol in HD iPSC-derived neurons (synthetic data)
#
# Design: striatal-like neurons differentiated from 6 HD patient iPSC lines (donor = subject = unit of replication).
# Per line, sister wells receive vehicle, 1 uM ("low") or 10 uM ("high") Sirtuinol after BDNF withdrawal; the same
# wells are imaged at 24, 48 and 72 h (live-cell imaging). Outcome: viable neurons in % of the 0 h count
# (mean of 3 wells). Both factors are within-donor: Dose (3) x Time (3), 54 values.
# BDNF withdrawal kills HD iPSC neurons over days (HD iPSC Consortium, Cell Stem Cell 2012); here viability falls
# from ~85% (24 h) to ~61% (72 h) under vehicle; Sirtuinol "high" keeps ~8 percentage points more alive at 72 h.
# Variation (percentage points): donor intercept SD 5; donor-specific decline from 24 to 72 h with SD 8 (lines
# differ in vulnerability, e.g. by CAG length); donor x dose SD 1.5; residual SD 3.
# Seed: the first seed in 1:200 whose data give BF_incl (matched) for Time between 300 and 10^4, for Dose between
# 3 and 30 and for Dose x Time between 1.5 and 2.8 (borderline, anecdotal), with a monotone decline in every dose
# group and no value above 100%. With these settings the median Time BF over seeds is ~4000, i.e. the targets are
# typical, not extreme draws. Search with 1e4 iterations; reported numbers use 1e5 iterations.
#
# Analysis as JASP 0.98.1 Bayesian RM-ANOVA with default settings: subject as random factor (r = 1), fixed
# effects r = 0.5, random slopes for Dose and Time in every model (JASP >= 0.17, van den Bergh et al., 2023;
# the Dose x Time slope is not identifiable with one value per cell), uniform model prior,
# Effects -> "Across matched models".
# For comparison: JASP's "legacy" option (JASP <= 0.16, no random slopes; subject only).
# Output: ../data/ipsc_viability_wide.csv (JASP wide format), ../data/rm_anova.json

source("common.R")

doses <- c("vehicle", "low", "high")
times <- c("24h", "48h", "72h")
n_donor <- 6
tt <- c(0, 0.5, 1)                                  # time since 24 h, in units of 48 h
base <- c(85, 73, 61)
cell_mu <- rbind(vehicle = base, low = base + 4 * tt + 0.8, high = base + 8 * tt + 1.6)
sd_donor <- 5; sd_decline <- 8; sd_dose <- 1.5; sd_res <- 3

simulate <- function(seed) {
  set.seed(seed)
  ids <- paste0("D", seq_len(n_donor))
  d <- expand.grid(time = times, dose = doses, donor = ids, stringsAsFactors = FALSE)
  u0 <- setNames(rnorm(n_donor, 0, sd_donor), ids)
  us <- setNames(rnorm(n_donor, 0, sd_decline), ids)   # extra decline 24 -> 72 h of each line
  ud <- matrix(rnorm(n_donor * 3, 0, sd_dose), n_donor, dimnames = list(ids, doses))
  d$viability <- round(cell_mu[cbind(match(d$dose, doses), match(d$time, times))] + u0[d$donor] -
    us[d$donor] * tt[match(d$time, times)] + ud[cbind(d$donor, d$dose)] + rnorm(nrow(d), 0, sd_res), 1)
  d$dose <- factor(d$dose, doses); d$time <- factor(d$time, times); d$donor <- factor(d$donor, ids)
  d[, c("donor", "dose", "time", "viability")]
}

# model space of JASP: all models contain donor + dose:donor + time:donor (nuisance)
nuis <- "donor + dose:donor + time:donor"
model_names <- c("Null model", "dose", "time", "dose + time", "dose + time + dose:time")
model_terms <- list(character(0), "dose", "time", c("dose", "time"), c("dose", "time", "dose:time"))
formulas <- lapply(c("1", "dose", "time", "dose + time", "dose + time + dose:time"), function(f)
  as.formula(paste("viability ~", if (f == "1") nuis else paste(f, "+", nuis))))

fit_models <- function(d, iterations) {
  lb <- t(sapply(formulas, function(f) log_bf(f, d, whichRandom = "donor", iterations = iterations)))
  logbf <- lb[, "logbf"] - lb[1, "logbf"]
  err <- sqrt(lb[, "error"]^2 + lb[1, "error"]^2); err[1] <- NA
  tab <- model_table(model_names, logbf, err)
  list(models = tab, effects = matched_inclusion(c("dose", "time", "dose:time"), model_terms, tab))
}


for (seed in 1:200) {
  d <- simulate(seed)
  set.seed(1)
  m <- tapply(d$viability, list(d$dose, d$time), mean)
  if (!all(m[, 1] > m[, 2] & m[, 2] > m[, 3]) || max(d$viability) > 100) next
  e <- fit_models(d, 1e4)$effects
  ok <- e$BFincl[e$effect == "time"] > 300 && e$BFincl[e$effect == "time"] < 1e4 &&
    e$BFincl[e$effect == "dose"] > 3 && e$BFincl[e$effect == "dose"] < 30 &&
    e$BFincl[e$effect == "dose:time"] > 1.5 && e$BFincl[e$effect == "dose:time"] < 2.8
  if (ok) break
}
cat("seed:", seed, "\n")

set.seed(2026)
fit <- fit_models(d, 1e5)

## posterior under the full model: cell means, dose effect averaged over time, protection (difference in decline)
set.seed(2026)
full_bf <- lmBF(formulas[[5]], d, whichRandom = "donor", rscaleFixed = r_fixed, rscaleRandom = r_random,
                iterations = 1e5, progress = FALSE)
post <- as.matrix(posterior(full_bf, iterations = 1e5, progress = FALSE))
cell <- function(g, t) post[, "mu"] + post[, paste0("dose-", g)] + post[, paste0("time-", t)] +
  post[, paste0("dose:time-", g, ".&.", t)]
cm <- outer(doses, times, Vectorize(function(g, t) median(cell(g, t))))
dimnames(cm) <- list(doses, times)
dose_mean <- function(g) (cell(g, "24h") + cell(g, "48h") + cell(g, "72h")) / 3
estimates <- rbind(
  data.frame(quantity = "high - vehicle (mean over time)", t(summ(dose_mean("high") - dose_mean("vehicle")))),
  data.frame(quantity = "decline 24-72 h, vehicle", t(summ(cell("vehicle", "24h") - cell("vehicle", "72h")))),
  data.frame(quantity = "decline 24-72 h, high", t(summ(cell("high", "24h") - cell("high", "72h")))),
  data.frame(quantity = "protection (decline vehicle - decline high)",
             t(summ((cell("vehicle", "24h") - cell("vehicle", "72h")) - (cell("high", "24h") - cell("high", "72h")))))
)

## descriptives with within-subject 95% intervals (Morey, 2008), as in JASP's descriptives plot
norm <- d$viability - ave(d$viability, d$donor) + mean(d$viability)
M <- length(doses) * length(times)
desc <- do.call(rbind, lapply(doses, function(g) do.call(rbind, lapply(times, function(t) {
  i <- d$dose == g & d$time == t
  se <- sd(norm[i]) / sqrt(sum(i)) * sqrt(M / (M - 1))
  data.frame(dose = g, time = t, mean = mean(d$viability[i]), ci = qt(0.975, sum(i) - 1) * se)
}))))

wide <- reshape(transform(d, cell = paste(dose, time, sep = "_"))[, c("donor", "cell", "viability")],
                idvar = "donor", timevar = "cell", direction = "wide")
names(wide) <- sub("^viability\\.", "", names(wide))
write.csv(wide, file.path(data_dir, "ipsc_viability_wide.csv"), row.names = FALSE)

## legacy results (no random slopes), for the assumptions slide
legacy_formulas <- lapply(c("1", "dose", "time", "dose + time", "dose + time + dose:time"), function(f)
  as.formula(paste("viability ~", if (f == "1") "donor" else paste(f, "+ donor"))))
set.seed(2026)
lbl <- t(sapply(legacy_formulas, function(f) log_bf(f, d, whichRandom = "donor", iterations = 1e5)))
legacy_tab <- model_table(model_names, lbl[, "logbf"] - lbl[1, "logbf"], c(NA, lbl[-1, "error"]))
effects_legacy <- matched_inclusion(c("dose", "time", "dose:time"), model_terms, legacy_tab)

res <- list(
  design = list(n_donor = n_donor, cell_mu_true = cell_mu, sd = list(donor = sd_donor, decline = sd_decline,
                dose = sd_dose, residual = sd_res), seed = seed, dose_uM = list(vehicle = 0, low = 1, high = 10)),
  data = d, descriptives = desc, models = fit$models, effects = fit$effects,
  cell_median = cm, estimates = estimates, effects_legacy = effects_legacy
)
print(fit$models, digits = 4); print(fit$effects, digits = 4); print(estimates, digits = 3)
print(effects_legacy, digits = 4)
write_json_file(res, "rm_anova.json")
