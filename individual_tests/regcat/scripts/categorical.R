# Tests for proportions and contingency tables (categorical.typ), incl. the solution of mini-lab 3.
# Reproduces the JASP 0.98.1 analyses with the same engines, formulas and defaults:
#   - Binomial test: Beta(1, 1) prior under H1; one-sided BF as in jaspFrequencies
#   - A/B test: abtest::ab_test, normal prior N(0, 1) on the log odds ratio (psi), N(0, 1) on beta,
#     prior model probabilities H0 = 0.5, H+ = 0.25, H- = 0.25, 10000 posterior samples
#   - Multinomial test: Dirichlet(1, 1, 1) prior under H1 (analytic BF as in jaspFrequencies)
#   - Contingency tables: BayesFactor::contingencyTableBF (Gunel & Dickey), prior concentration a = 1;
#     one-sided BF = BF10 * P(direction | data, H1) / 0.5; log odds ratio summarized by a normal
#     approximation of the posterior samples (as in JASP)
# Figures in the style of JASP (jaspGraphs, abtest); estimates always from the unrestricted
# (two-sided) posterior. Uses the R packages bundled with JASP 0.98.1.
#
# Input:  ../data/listerism.csv (MacAlister's 1881 problem), health_habits.csv, emily_rosa.csv
#         (real data); all three from the JASP Data Library
# Output: ../data/categorical.json, ../figs/*.svg
# Run from the repository root: Rscript individual_tests/regcat/scripts/categorical.R

suppressMessages({
  library(BayesFactor)
  library(abtest)
  library(jaspGraphs)
  library(ggplot2)
  library(jsonlite)
})
base <- file.path("individual_tests", "regcat")
data_dir <- file.path(base, "data")
fig_dir <- file.path(base, "figs")
# small export size, so that the JASP font sizes stay readable when the figure is ~3.5 cm high on a slide
save_svg <- function(p, name, width = 4.4, height = 3.3) {
  grDevices::svg(file.path(fig_dir, name), width = width, height = height)
  if (inherits(p, "jaspGraphsPlot")) plot(p) else if (is.function(p)) p() else print(p)
  invisible(grDevices::dev.off())
}
# dashed reference line (test value) in a jaspGraphs prior/posterior plot; wider margins and a
# legend inside the panel, so that nothing is clipped at the small export size
add_vline <- function(p, x, legend = c(0.3, 0.85)) {
  layer <- list(
    ggplot2::geom_vline(xintercept = x, linetype = "dashed", colour = "grey40"),
    ggplot2::theme(plot.margin = ggplot2::margin(6, 14, 4, 14), legend.position = legend)
  )
  if (inherits(p, "jaspGraphsPlot")) {
    p$subplots$mainGraph <- p$subplots$mainGraph + layer
    p
  } else p + layer
}

# ---- binomial test (JASP formulas) --------------------------------------------------------------
binom_bf10 <- function(k, n, theta0, a = 1, b = 1)
  exp(lbeta(k + a, n - k + b) - lbeta(a, b) - k * log(theta0) - (n - k) * log(1 - theta0))
binom_bf_onesided <- function(k, n, theta0, alternative, a = 1, b = 1) {
  lower <- alternative == "less"
  log_h0 <- k * log(theta0) + (n - k) * log(1 - theta0)
  log_h1 <- pbeta(theta0, a + k, b + n - k, lower.tail = lower, log.p = TRUE) + lbeta(a + k, b + n - k) -
    lbeta(a, b) - pbeta(theta0, a, b, lower.tail = lower, log.p = TRUE)
  exp(log_h1 - log_h0)
}
binom_summary <- function(k, n, theta0, alternative) {
  q <- qbeta(c(0.025, 0.5, 0.975), 1 + k, 1 + n - k)
  list(k = k, n = n, theta0 = theta0, alternative = alternative,
       bf_dir = binom_bf_onesided(k, n, theta0, alternative), bf10 = binom_bf10(k, n, theta0),
       median = q[2], lower = q[1], upper = q[3],
       p_below = pbeta(theta0, 1 + k, 1 + n - k),
       p_freq = binom.test(k, n, theta0, alternative = alternative)$p.value)
}

# heart valve (guest example): 16 of 20 successful, benchmark 90 %, H-: theta < 0.9
valve <- binom_summary(16, 20, 0.9, "less")

theta <- seq(0, 1, length.out = 1001)
p_valve <- jaspGraphs::PlotPriorAndPosterior(
  dfLines = data.frame(x = rep(theta, 2), y = c(dbeta(theta, 1, 1), dbeta(theta, 17, 5)),
                       g = rep(c("Prior", "Posterior"), each = length(theta))),
  CRI = c(valve$lower, valve$upper), drawCRItxt = FALSE,
  xName = expression(paste("Population proportion ", theta)))
p_valve <- add_vline(p_valve, 0.9, legend = c(0.3, 0.8))
save_svg(p_valve, "binomial_posterior.svg")

# ---- A/B test: e-mail recruitment for an HD trial (abtest, JASP defaults) ---------------------------
ab_data <- list(y1 = 25, n1 = 500, y2 = 40, n2 = 500)
prior_prob <- c(H1 = 0, "H+" = 0.25, "H-" = 0.25, H0 = 0.5)
default_par <- list(mu_psi = 0, sigma_psi = 1, mu_beta = 0, sigma_beta = 1)
set.seed(1)
ab <- ab_test(data = ab_data, prior_par = default_par, prior_prob = prior_prob, posterior = TRUE, nsamples = 10000)
# unrestricted posterior of the log odds ratio, summarized as in JASP's "Prior and posterior" plot
# (normal distribution fitted to the H1 samples)
q_psi <- abtest:::qposterior(p = c(0.025, 0.5, 0.975), what = "logor", hypothesis = "H1",
                             fit = abtest:::fitdist(post_samples = ab$post$H1, what = "logor"))
ab_res <- list(
  data = ab_data,
  prior = as.list(prior_prob[c("H0", "H+", "H-")]),
  post = as.list(ab$post_prob[c("H0", "H+", "H-")]),
  bf = list(bf10 = ab$bf$bf10, bfplus0 = ab$bf$bfplus0, bfminus0 = ab$bf$bfminus0),
  logor = list(median = q_psi[2], lower = q_psi[1], upper = q_psi[3]),
  or = list(median = exp(q_psi[2]), lower = exp(q_psi[1]), upper = exp(q_psi[3])),
  p_z = prop.test(c(40, 25), c(500, 500), alternative = "greater", correct = FALSE)$p.value,
  p_fisher = fisher.test(matrix(c(40, 460, 25, 475), 2, byrow = TRUE), alternative = "greater")$p.value
)
fit_psi <- abtest:::fitdist(post_samples = ab$post$H1, what = "logor")$pars
psi_grid <- seq(-2, 2, length.out = 801)
p_ab <- jaspGraphs::PlotPriorAndPosterior(
  dfLines = data.frame(x = rep(psi_grid, 2),
                       y = c(dnorm(psi_grid, 0, 1), dnorm(psi_grid, fit_psi$mean, fit_psi$sd)),
                       g = rep(c("Prior", "Posterior"), each = length(psi_grid))),
  CRI = q_psi[c(1, 3)], drawCRItxt = FALSE, xName = "Log odds ratio (B vs. A)")
save_svg(add_vline(p_ab, 0, legend = "none"), "ab_posterior.svg") # legend in the slide text

# robustness check for the reported hypothesis H+ (BF+0): normal priors N(mu_psi, sigma_psi) on psi
# (range as in JASP for BF+0: mu 0 to 0.5, sigma 0.1 to 1; finer grid instead of 5 x 5 + interpolation;
# the same seed for every grid point keeps the importance-sampling noise from making the surface jagged)
grid <- expand.grid(mu = round(seq(0, 0.5, by = 0.025), 3), sigma = round(seq(0.1, 1, by = 0.05), 3))
grid$bf <- apply(grid, 1, function(g) {
  par <- list(mu_psi = g[["mu"]], sigma_psi = g[["sigma"]], mu_beta = 0, sigma_beta = 1)
  set.seed(1)
  exp(ab_test(data = ab_data, prior_par = par, prior_prob = prior_prob, posterior = FALSE)$logbf$bfplus0)
})
p_rob <- ggplot(grid, aes(x = mu, y = sigma)) +
  geom_contour_filled(aes(z = bf, fill = after_stat(level_mid)), breaks = seq(1.5, 6, by = 0.25)) +
  geom_contour(aes(z = bf), breaks = 3, colour = "black", linewidth = 0.6, linetype = "dashed") +
  scale_fill_stepsn(expression(BF["+"][0]), breaks = 2:5, limits = c(1.5, 6),
                    colours = grDevices::hcl.colors(18, "YlOrRd", rev = TRUE)) +
  annotate("point", x = 0, y = 1, size = 3.5, shape = 21, fill = "white", colour = "black", stroke = 1) +
  scale_x_continuous(expression(mu[psi]), breaks = c(0, 0.25, 0.5), expand = c(0, 0)) +
  scale_y_continuous(expression(sigma[psi]), breaks = seq(0.2, 1, 0.2), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  guides(fill = guide_colorbar(barheight = unit(1, "null"))) +
  jaspGraphs::themeJaspRaw(fontsize = 17) +
  theme(legend.position = "right", axis.title.y = element_text(angle = 0, vjust = 0.5),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        plot.margin = margin(12, 20, 6, 16))
save_svg(p_rob, "ab_robustness.svg")
ab_res$robustness <- list(min = min(grid$bf), max = max(grid$bf),
                          at_default = grid$bf[grid$mu == 0 & abs(grid$sigma - 1) < 1e-9])

# ---- multinomial test: genotypes of a het x het cross vs. Mendel 1:2:1 -------------------------------
mult_bf10 <- function(x, p, a = rep(1, length(x)))
  exp(sum(lgamma(a + x)) - lgamma(sum(a + x)) - (sum(lgamma(a)) - lgamma(sum(a))) - sum(x * log(p)))
geno <- c(WT = 30, het = 55, hom = 11) # pups genotyped at weaning (synthetic)
mendel <- c(0.25, 0.5, 0.25)
post_a <- 1 + geno # Dirichlet(1 + counts); marginal of each proportion: Beta(a_i, sum(a) - a_i)
mult_res <- list(
  counts = as.list(geno), expected = as.list(setNames(sum(geno) * mendel, names(geno))), n = sum(geno),
  bf10 = mult_bf10(geno, mendel),
  proportions = lapply(seq_along(geno), function(i) {
    q <- qbeta(c(0.025, 0.5, 0.975), post_a[i], sum(post_a) - post_a[i])
    list(level = names(geno)[i], observed = unname(geno[i] / sum(geno)), median = q[2], lower = q[1], upper = q[3])
  }),
  p_chisq = chisq.test(geno, p = mendel)$p.value
)

# ---- contingency table: Lister's antiseptic method (MacAlister, 1881) ------------------------------
li <- read.csv(file.path(data_dir, "listerism.csv"))
lister <- xtabs(Count ~ Method + Outcome, data = li)[c("Lister", "Standard"), c("Did Well", "Blood Poisoning")]
ct_bf10 <- function(m, type, margin = NULL)
  exp(contingencyTableBF(m, sampleType = type, fixedMargin = margin, priorConcentration = 1)@bayesFactor$bf)
schemes <- list(
  poisson = ct_bf10(lister, "poisson"),
  joint = ct_bf10(lister, "jointMulti"),
  rows = ct_bf10(lister, "indepMulti", "rows"),
  cols = ct_bf10(lister, "indepMulti", "cols"),
  hypergeom = ct_bf10(lister, "hypergeom")
)
bf_rows <- contingencyTableBF(lister, sampleType = "indepMulti", fixedMargin = "rows", priorConcentration = 1)
set.seed(1)
ch <- as.data.frame(posterior(bf_rows, iterations = 10000))
p_plus <- mean(ch[["omega[1,1]"]] > ch[["omega[2,1]"]]) # P(did well | Lister) > P(did well | standard)
log_or <- log((ch[["omega[1,1]"]] * ch[["omega[2,2]"]]) / (ch[["omega[2,1]"]] * ch[["omega[1,2]"]]))
q_or <- qnorm(c(0.025, 0.5, 0.975), mean(log_or), sd(log_or)) # JASP: normal approximation, two-sided
lister_res <- list(
  table = list(lister_well = lister[1, 1], lister_sepsis = lister[1, 2],
               standard_well = lister[2, 1], standard_sepsis = lister[2, 2]),
  bf10 = schemes$rows, bfplus0 = schemes$rows * p_plus / 0.5, p_plus = p_plus,
  schemes = schemes,
  logor = list(median = q_or[2], lower = q_or[1], upper = q_or[3],
               sample = log((7 * 5) / (3 * 9))),
  p_fisher = fisher.test(lister, alternative = "greater")$p.value
)
xs <- seq(-3, 4, length.out = 1001)
p_ct <- jaspGraphs::PlotPriorAndPosterior(
  dfLines = data.frame(x = xs, y = dnorm(xs, mean(log_or), sd(log_or)), g = "Posterior"),
  CRI = q_or[c(1, 3)], drawCRItxt = FALSE, xName = "Log odds ratio")
p_ct <- add_vline(p_ct, 0, legend = "none")
save_svg(p_ct, "contingency_posterior.svg")

# ---- mini-lab 3 (real data): Health Habits, 3 x 3 table; extra: Emily Rosa, binomial ---------------
hh <- read.csv(file.path(data_dir, "health_habits.csv"), check.names = FALSE)
lv_act <- c("Low", "Moderate", "Vigorous"); lv_fruit <- c("Low", "Medium", "High")
hh_tab <- table(factor(hh[["Fruit Consumption"]], lv_fruit), factor(hh[["Physical Activity"]], lv_act))
chi <- suppressWarnings(chisq.test(hh_tab))
lab <- list(
  n = sum(hh_tab),
  table = lapply(lv_fruit, function(f) as.list(setNames(as.integer(hh_tab[f, ]), lv_act))),
  col_pct_low_fruit = as.list(setNames(prop.table(hh_tab, 2)["Low", ], lv_act)),
  col_n = as.list(setNames(as.integer(colSums(hh_tab)), lv_act)),
  schemes = list(joint = ct_bf10(hh_tab, "jointMulti"), poisson = ct_bf10(hh_tab, "poisson"),
                 rows = ct_bf10(hh_tab, "indepMulti", "rows"), cols = ct_bf10(hh_tab, "indepMulti", "cols")),
  chisq = unname(chi$statistic), df = unname(chi$parameter), p = chi$p.value,
  cramers_v = sqrt(unname(chi$statistic) / (sum(hh_tab) * (min(dim(hh_tab)) - 1)))
)
er <- read.csv(file.path(data_dir, "emily_rosa.csv"))
rosa <- binom_summary(sum(er$Outcome == "Correct"), nrow(er), 0.5, "greater")

out <- list(binomial = valve, ab = ab_res, multinomial = mult_res, lister = lister_res,
            lab = lab, rosa = rosa)
write_json(out, file.path(data_dir, "categorical.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
cat("written: categorical.json and figures\n")
