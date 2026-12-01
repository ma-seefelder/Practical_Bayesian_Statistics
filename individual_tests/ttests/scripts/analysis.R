# Results and JASP-style figures for the t-test family of Ch. 6 (individual_tests/ttests.typ)
#
# Reads ../data/*.csv (written by simulate.R) and writes
#   ../data/results.json   every number printed on the slides (read by individual_tests/ttests/plots.typ)
#   ../figures/*.svg       sequential, prior/posterior and robustness plots drawn with jaspGraphs
#
# Engine: the computations follow JASP 0.98.1 (module jaspTTests 0.95.5):
#   - Bayes factors: BayesFactor::ttest.tstat with the JZS prior delta ~ Cauchy(0, 0.707) and
#     nullInterval c(0, Inf) for one-sided H+ (as in JASP's main table and sequential plot)
#   - posterior median and 95% credible interval of delta: same t-likelihood and quantile
#     definition as JASP's "Prior and posterior" plot. Directional tests (BF+0) report the
#     estimate from the unrestricted two-sided model (JASP: alt. hypothesis "≠"), because an
#     interval under H+ excludes 0 by construction (same convention throughout Ch. 6);
#     the interval under H+ is kept in the JSON as delta_restricted
#   - robustness curve: BF over Cauchy widths 0.0005-1.5 (JASP samples the one-sided curve by
#     MCMC; here it is computed exactly with ttest.tstat, which gives the same values up to
#     Monte Carlo error)
#
# Usage: Rscript individual_tests/ttests/scripts/analysis.R
# Uses the R packages bundled with JASP 0.98.1 (BayesFactor 0.9.12-4.7, jaspGraphs 0.20.0,
# ggplot2, jsonlite); optionally set JASP_RLIB to a library that holds them.

if (nzchar(Sys.getenv("JASP_RLIB"))) .libPaths(c(Sys.getenv("JASP_RLIB"), .libPaths()))
suppressMessages({
  library(BayesFactor)
  library(jaspGraphs)
  library(ggplot2)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
here <- if (length(file_arg)) dirname(normalizePath(file_arg)) else getwd()
data_dir <- normalizePath(file.path(here, "..", "data"), mustWork = FALSE)
fig_dir <- normalizePath(file.path(here, "..", "figures"), mustWork = FALSE)
dir.create(fig_dir, showWarnings = FALSE)
read <- function(name) read.csv(file.path(data_dir, name), stringsAsFactors = FALSE)

r_default <- 0.707                     # JASP default prior width
r_marked <- c(user = r_default, wide = 1, ultrawide = sqrt(2))

# ---- Bayes factors ------------------------------------------------------------------------
null_interval <- function(side) switch(side, two = c(-Inf, Inf), plus = c(0, Inf), minus = c(-Inf, 0))
bf_t <- function(t, n1, n2 = 0, side = "two", r = r_default)
  exp(ttest.tstat(t = t, n1 = n1, n2 = n2, rscale = r, nullInterval = null_interval(side))$bf)

# ---- posterior of delta (JZS prior, t likelihood) -------------------------------------------
# n2 = NULL: one-sample or paired (n1 = number of pairs)
dims <- function(n1, n2) if (is.null(n2)) list(neff = n1, nu = n1 - 1) else list(neff = n1 * n2 / (n1 + n2), nu = n1 + n2 - 2)
post_unnorm <- function(delta, t, n1, n2, r) {
  d <- dims(n1, n2)
  suppressWarnings(dt(t, d$nu, ncp = sqrt(d$neff) * delta) * dcauchy(delta, 0, r))
}
make_posterior <- function(t, n1, n2 = NULL, side = "two", r = r_default) {
  # finite integration range around the observed effect (the mass outside is negligible)
  se <- 1 / sqrt(dims(n1, n2)$neff)
  lo <- min(0, t * se) - 15 * se - 1
  hi <- max(0, t * se) + 15 * se + 1
  const <- integrate(post_unnorm, lo, hi, t = t, n1 = n1, n2 = n2, r = r, subdivisions = 1000L)$value
  cdf <- function(x) integrate(post_unnorm, lo, x, t = t, n1 = n1, n2 = n2, r = r, subdivisions = 1000L)$value / const
  below0 <- cdf(0)
  # quantiles of the posterior restricted to the side of H+ / H- (as in JASP)
  q <- function(p) {
    p_full <- switch(side, two = p, plus = below0 + (1 - below0) * p, minus = below0 * p)
    uniroot(function(x) cdf(x) - p_full, c(lo, hi), tol = 1e-9)$root
  }
  dens <- function(x) {
    y <- post_unnorm(x, t, n1, n2, r) / const
    switch(side, two = y, plus = ifelse(x < 0, 0, y / (1 - below0)), minus = ifelse(x > 0, 0, y / below0))
  }
  prior <- function(x) switch(side, two = dcauchy(x, 0, r),
                              plus = ifelse(x < 0, 0, 2 * dcauchy(x, 0, r)),
                              minus = ifelse(x > 0, 0, 2 * dcauchy(x, 0, r)))
  list(median = q(0.5), lower = q(0.025), upper = q(0.975), q005 = q(0.005), q995 = q(0.995),
       dens = dens, prior = prior, side = side, r = r)
}

# ---- summaries ----------------------------------------------------------------------------------
summary_one <- function(x, mu0 = 0, side = "plus") {
  n <- length(x)
  t <- unname(t.test(x - mu0)$statistic)
  post <- make_posterior(t, n, side = "two")
  post_h <- make_posterior(t, n, side = side)
  p_alt <- switch(side, two = "two.sided", plus = "greater", minus = "less")
  list(n = n, mean = mean(x), sd = sd(x), t = t, df = n - 1,
       p = t.test(x, mu = mu0, alternative = p_alt)$p.value,
       p_two = t.test(x, mu = mu0)$p.value, bf10 = bf_t(t, n),
       bf = bf_t(t, n, side = side),
       bf_wide = bf_t(t, n, side = side, r = 1), bf_ultrawide = bf_t(t, n, side = side, r = sqrt(2)),
       delta = list(median = post$median, lower = post$lower, upper = post$upper),
       delta_restricted = list(median = post_h$median, lower = post_h$lower, upper = post_h$upper))
}
summary_two <- function(x, y, side = "plus") {
  n1 <- length(x); n2 <- length(y)
  t <- unname(t.test(x, y, var.equal = TRUE)$statistic)
  post <- make_posterior(t, n1, n2, side = "two")
  post_h <- make_posterior(t, n1, n2, side = side)
  p_alt <- switch(side, two = "two.sided", plus = "greater", minus = "less")
  welch <- t.test(x, y, var.equal = FALSE, alternative = p_alt)
  list(n1 = n1, n2 = n2, mean1 = mean(x), mean2 = mean(y), sd1 = sd(x), sd2 = sd(y),
       sd_ratio = max(sd(x), sd(y)) / min(sd(x), sd(y)),
       t = t, df = n1 + n2 - 2, p = t.test(x, y, var.equal = TRUE, alternative = p_alt)$p.value,
       p_two = t.test(x, y, var.equal = TRUE)$p.value, bf10 = bf_t(t, n1, n2),
       welch = list(t = unname(welch$statistic), df = unname(welch$parameter), p = welch$p.value),
       bf = bf_t(t, n1, n2, side = side),
       bf_wide = bf_t(t, n1, n2, side = side, r = 1), bf_ultrawide = bf_t(t, n1, n2, side = side, r = sqrt(2)),
       delta = list(median = post$median, lower = post$lower, upper = post$upper),
       delta_restricted = list(median = post_h$median, lower = post_h$lower, upper = post_h$upper))
}

# ---- jaspGraphs figures ------------------------------------------------------------------------
hyp_name <- function(side) switch(side, two = "equal", plus = "greater", minus = "smaller")
bf_sub <- function(side) switch(side, two = "[1][0]", plus = "['+'][0]", minus = "['-'][0]")
# 3:2 like JASP's default plot size (480 x 320 px); the same size for all figures of the chapter
save_svg <- function(plot, name, width = 6.75, height = 4.5) {
  grDevices::svg(file.path(fig_dir, name), width = width, height = height)
  print(plot)
  invisible(grDevices::dev.off())
}

# prior and posterior of delta, as JASP's "Prior and posterior" plot; bf = NULL drops the BF
# header (used for the two-sided estimate next to a directional test)
plot_prior_posterior <- function(t, n1, n2 = NULL, side = "two", bf = NULL) {
  post <- make_posterior(t, n1, n2, side = side)
  q <- function(p) {   # prior quantiles (JASP uses the 15 % and 85 % quantiles for the x range)
    switch(side, two = qcauchy(p, 0, r_default), plus = qcauchy(0.5 + 0.5 * p, 0, r_default),
           minus = qcauchy(0.5 * p, 0, r_default))
  }
  xlim <- c(min(-2, post$q005, post$lower, q(0.15)), max(2, post$q995, post$upper, q(0.85)))
  xticks <- pretty(xlim)
  xs <- seq(min(xticks), max(xticks), length.out = 1000L)
  df_lines <- data.frame(x = xs, y = c(post$dens(xs), post$prior(xs)),
                         g = factor(rep(c("Posterior", "Prior"), each = 1000L)))
  df_points <- data.frame(x = 0, y = c(post$dens(0), post$prior(0)), g = c("Posterior", "Prior"))
  PlotPriorAndPosterior(dfLines = df_lines, dfPoints = df_points, BF = bf,
                        CRI = c(post$lower, post$upper), CRItxt = "95% CI: ", median = post$median,
                        bfType = "BF10", hypothesis = hyp_name(side), bfSubscripts = NULL,
                        xName = bquote(paste("Effect size", ~delta)))
}

# BF over Cauchy prior widths, as JASP's "Bayes factor robustness check"
plot_robustness <- function(t, n1, n2 = 0, side = "plus") {
  rs <- seq(0.0005, 1.5, length.out = 400)
  bfs <- sapply(rs, function(r) bf_t(t, n1, n2, side = side, r = r))
  i_max <- which.max(bfs)
  marked <- sapply(r_marked, function(r) bf_t(t, n1, n2, side = side, r = r))
  sub <- bf_sub(side)
  label1 <- c(sprintf("paste(max~BF%s, ':')", sub), "paste(\"user prior\", ':')",
              "paste(\"wide prior\", ':')", "paste(\"ultrawide prior\", ':')")
  label2 <- c(sprintf("%s~at~r==%s", format(bfs[i_max], digits = 4), format(rs[i_max], digits = 4)),
              sprintf("BF%s==%s", sub, format(marked, digits = 4)))
  df_points <- data.frame(x = c(rs[i_max], r_marked), y = log(c(bfs[i_max], marked)), g = label1,
                          label1 = parseThis(label1), label2 = parseThis(label2), stringsAsFactors = FALSE)
  plot <- PlotRobustnessSequential(dfLines = data.frame(x = rs, y = log(bfs)), dfPoints = df_points,
                                   pointLegend = TRUE, xName = "Cauchy prior width",
                                   hypothesis = hyp_name(side), bfType = "BF10")
  list(plot = plot, max = list(r = rs[i_max], bf = bfs[i_max]))
}

# BF after each observation (one-sample, rows in recruitment order), as JASP's sequential plot
sequential_bf <- function(x, mu0, side = "plus") {
  sapply(seq_along(x), function(i) {
    if (i < 2) return(1)
    bf_t(unname(t.test(x[1:i] - mu0)$statistic), i, side = side)
  })
}

# 1. One-sample t-test: first look (n_min), sequential recruitment, final analysis -------------------------------
mu0 <- 500
rule <- list(n_min = 15, n_max = 60, upper = 20, lower = 1 / 20)
nfl <- read("nfl_premanifest.csv")$nfl
first_look <- summary_one(nfl[1:rule$n_min], mu0)
final <- summary_one(nfl, mu0)
seq_bf <- sequential_bf(nfl, mu0)
after_first <- seq(rule$n_min + 1, length(nfl))
dip <- after_first[which.min(seq_bf[after_first])]

seq_plot <- PlotRobustnessSequential(dfLines = data.frame(x = seq_along(seq_bf), y = log(seq_bf)),
                                     xName = "n", BF = final$bf, bfType = "BF10", hypothesis = "greater")
# annotations (not part of the JASP plot): first look at n_min and the pre-specified thresholds
seq_plot$subplots$mainGraph <- seq_plot$subplots$mainGraph +
  geom_vline(xintercept = rule$n_min, linetype = "dotted", linewidth = 0.8, colour = "#0B2A4A") +
  geom_hline(yintercept = log(c(rule$upper, rule$lower)), linetype = "dashed", linewidth = 0.7, colour = "#D55E00") +
  annotate("text", x = rule$n_min - 0.7, y = log(8), label = "first look", hjust = 1, size = 5, colour = "#0B2A4A") +
  annotate("text", x = 1, y = log(rule$upper) - 0.12, label = "stopping threshold", hjust = 0, vjust = 1,
           size = 5, colour = "#D55E00")
save_svg(seq_plot, "one_sample_sequential.svg")
save_svg(plot_prior_posterior(final$t, final$n), "one_sample_prior_posterior.svg")
rob_one <- plot_robustness(final$t, final$n)
save_svg(rob_one$plot, "one_sample_robustness.svg")

# 2. Independent samples: manifest vs. premanifest (H+: manifest > premanifest) ------------------
grp <- read("nfl_groups.csv")
man <- grp$nfl[grp$group == "manifest"]
pre <- grp$nfl[grp$group == "premanifest"]
ind <- summary_two(man, pre)
save_svg(plot_prior_posterior(ind$t, ind$n1, ind$n2), "independent_prior_posterior.svg")
rob_ind <- plot_robustness(ind$t, ind$n1, ind$n2)
save_svg(rob_ind$plot, "independent_robustness.svg")

# 3. Paired: D = control ASO - NeuroProtect (H+: NeuroProtect lowers mHTT) -----------------------
ips <- read("ipsc_mhtt.csv")
d <- ips$control_aso - ips$neuroprotect
pair <- summary_one(d)
pair$mean_control <- mean(ips$control_aso)
pair$mean_neuroprotect <- mean(ips$neuroprotect)
pair$pct_reduction <- 100 * mean(d / ips$control_aso)
pair$n_increase <- sum(d < 0)
pair$wrong_independent <- summary_two(ips$control_aso, ips$neuroprotect)[c("t", "df", "p", "bf")]
save_svg(plot_prior_posterior(pair$t, pair$n), "paired_prior_posterior.svg")
rob_pair <- plot_robustness(pair$t, pair$n)
save_svg(rob_pair$plot, "paired_robustness.svg")

# 4. Mini-lab: sleep data, two-sided, first wrongly as independent groups, then paired --------------
sw <- read("sleep_wide.csv")
sleep <- list(
  independent = summary_two(sw$drug1, sw$drug2, side = "two"),
  paired = summary_one(sw$drug1 - sw$drug2, side = "two")
)
sleep$paired$mean1 <- mean(sw$drug1)
sleep$paired$mean2 <- mean(sw$drug2)

res <- list(
  note = "generated by individual_tests/ttests/scripts/analysis.R; do not edit by hand",
  engine = paste("BayesFactor", packageDescription("BayesFactor")$Version,
                 "/ jaspGraphs", packageDescription("jaspGraphs")$Version),
  prior_r = r_default,
  one_sample = list(mu0 = mu0, rule = rule, first_look = first_look, final = final,
                    robustness_max = rob_one$max, dip = list(n = dip, bf = seq_bf[dip])),
  independent = c(ind, list(robustness_max = rob_ind$max)),
  paired = c(pair, list(robustness_max = rob_pair$max)),
  sleep = sleep
)
writeLines(toJSON(res, auto_unbox = TRUE, digits = 8, pretty = TRUE), file.path(data_dir, "results.json"))
cat("written:", file.path(data_dir, "results.json"), "\n")
