# Figures and numbers for chapter 2 "A short recap of frequentist statistics" (frequentist.typ)
#
#   1. two_questions: two-sample t-test, 20 vs. 20, t = 2.1. p-value from the null distribution;
#                     posterior of delta under JASP's default prior Cauchy(0, 0.707); BF10
#   2. cliff:         BF10 for the same design as a function of the two-sided p-value
#   3. sequential:    one illustrative run under H0 (one-sample design, true mean 0), tested
#                     after every observation from n = 20 to 300 (p-value and BF01), plus
#                     simulated error rates of "peeking" (stop as soon as p < .05) and of the
#                     Bayesian stopping rules BF10 > 10 or < 1/10 (n <= 300; Schoenbrodt et al.
#                     2017) and BF10 > 20 or < 1/20 (n <= 300 and n <= 1000), on the same studies
#   4. forking:       one simulated null data set analysed in 32 defensible ways ("garden of
#                     forking paths"), plus the share of null data sets with at least one p < .05
#   5. fpr:           false positive risk P(H0 | p = .05) against the prior probability of a real
#                     effect, for the scenario of Colquhoun (2017): two-sample t-test, 16 per
#                     group, true effect 1 SD ("p-equals"); exact curve plus a simulation check
# Output: ../data/frequentist.json (read by frequentist.typ). Seeds are fixed; the seeds of the
# two illustrative data sets were chosen by a documented search (see below), the simulated rates
# use independent seeds.
#
# Usage: Rscript frequentist/scripts/frequentist.R
# Uses the R packages bundled with JASP 0.98.1 (BayesFactor 0.9.12-4.7); optional: set JASP_RLIB
# to a library with these packages.

if (nzchar(Sys.getenv("JASP_RLIB"))) .libPaths(c(Sys.getenv("JASP_RLIB"), .libPaths()))
suppressMessages({
  library(BayesFactor)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
here <- if (length(file_arg)) dirname(normalizePath(file_arg)) else getwd()
out_file <- normalizePath(file.path(here, "..", "data", "frequentist.json"), mustWork = FALSE)

r_def <- 0.707 # JASP default Cauchy prior width on delta
bf10_two <- function(t, n1, n2, r = r_def) exp(ttest.tstat(t = t, n1 = n1, n2 = n2, rscale = r)$bf)
bf10_one <- function(t, n, r = r_def) exp(ttest.tstat(t = t, n1 = n, rscale = r)$bf)

# 1. two questions ------------------------------------------------------------------------
n1 <- 20; n2 <- 20; t_obs <- 2.1
df <- n1 + n2 - 2
neff <- n1 * n2 / (n1 + n2)
p_two <- 2 * pt(-abs(t_obs), df)
# posterior of delta: noncentral-t likelihood of t (sigma integrated out) x Cauchy prior.
# dt() warns about precision far out in the tails (|delta| large, density ~ 0); harmless:
# checked against BayesFactor posterior samples (P(delta > 0) 0.966 vs. 0.966)
unnorm <- function(d) suppressWarnings(dcauchy(d, 0, r_def) * dt(t_obs, df, ncp = d * sqrt(neff)))
z <- integrate(unnorm, -Inf, Inf)$value
p_pos <- integrate(unnorm, 0, Inf)$value / z
grid <- seq(-1.5, 2.5, by = 0.01)
bf10 <- bf10_two(t_obs, n1, n2)
two_questions <- list(
  n1 = n1, n2 = n2, t = t_obs, df = df, p_two = p_two,
  delta = grid, prior = dcauchy(grid, 0, r_def), posterior = unnorm(grid) / z,
  p_delta_pos = p_pos,
  bf10 = bf10,
  bf10_savage_dickey = dcauchy(0, 0, r_def) / (unnorm(0) / z), # check: equals bf10
  p_h1_equal_odds = bf10 / (1 + bf10)
)

# 2. cliff: BF10 along the p-value axis (same design) ---------------------------------------
p_grid <- round(seq(0.01, 0.10, by = 0.001), 3)
bf_grid <- sapply(p_grid, function(p) bf10_two(qt(1 - p / 2, df), n1, n2))
cliff <- list(n1 = n1, n2 = n2, p = p_grid, bf10 = bf_grid,
              bf10_p049 = bf10_two(qt(1 - 0.049 / 2, df), n1, n2),
              bf10_p051 = bf10_two(qt(1 - 0.051 / 2, df), n1, n2))

# 3. sequential testing under H0 -------------------------------------------------------------
n_min <- 20; n_max <- 300; bf_thr <- 10 # stopping rule: BF10 > 10 or BF10 < 1/10
n_search <- 10 # the example run was selected with p checked from n = 10 (seed search below)
p_path <- function(x) {
  n <- seq_along(x); m <- cumsum(x) / n
  s <- sqrt((cumsum(x^2) - n * m^2) / (n - 1))
  t <- m / (s / sqrt(n))
  list(t = t, p = 2 * pt(-abs(t), n - 1))
}
# documented seed search: first seed whose p-value dips below .05 between n = 20 and 150 and
# ends clearly non-significant (p > .3 at n_max): "one illustrative run", not a typical one
seed_seq <- NA
for (s in 1:5000) {
  set.seed(s); x <- rnorm(n_max)
  pp <- p_path(x)$p
  first <- which(pp < 0.05 & seq_along(pp) >= n_search)[1]
  if (!is.na(first) && first >= 20 && first <= 150 && pp[n_max] > 0.3) { seed_seq <- s; break }
}
set.seed(seed_seq); x <- rnorm(n_max)
pt_path <- p_path(x)
ns <- n_min:n_max
bf01_path <- sapply(ns, function(n) 1 / bf10_one(pt_path$t[n], n))
first_sig <- which(pt_path$p < 0.05 & seq_along(pt_path$p) >= n_min)[1]

# error rates over many null studies, checked after every observation from n_min to n_max.
# The JZS Bayes factor is computed with the same one-dimensional integral as BayesFactor
# (g ~ inverse-gamma(1/2, r^2/2)), vectorized on a fixed grid of log g; checked against
# ttest.tstat below.
lg <- seq(-20, 20, length.out = 401); g <- exp(lg); dlg <- lg[2] - lg[1]
w_g <- exp(log(r_def) - 0.5 * log(2 * pi) - 1.5 * lg - r_def^2 / (2 * g)) * g * dlg # density of g x dg
bf10_vec <- function(t, n) {
  nu <- n - 1
  a <- 1 + outer(n, g) # one row per (t, n), one column per g
  num <- (a^(-0.5) * (1 + (t^2 / nu) / a)^(-(nu + 1) / 2)) %*% w_g
  as.vector(num) / (1 + t^2 / nu)^(-(nu + 1) / 2)
}
chk_t <- c(0.3, 1.5, 2.6, 4); chk_n <- c(12, 40, 150, 300)
bf_check <- max(abs(bf10_vec(chk_t, chk_n) / mapply(bf10_one, chk_t, chk_n) - 1))
stopifnot(bf_check < 1e-3)

# first n (>= n_min) at which the Bayes factor crosses a boundary; checked in blocks of 50
bf_stop <- function(t, ns) {
  for (start in seq(1, length(ns), by = 50)) {
    idx <- start:min(start + 49, length(ns))
    bf <- bf10_vec(t[idx], ns[idx])
    hit <- which(bf > bf_thr | bf < 1 / bf_thr)[1]
    if (!is.na(hit)) return(list(decision = if (bf[hit] > bf_thr) "H1" else "H0", n = ns[idx][hit]))
  }
  list(decision = "undecided", n = max(ns))
}
ex_stop <- bf_stop(pt_path$t[ns], ns)

# The same 20 000 null studies (one seed per study, 1000 observations each) are judged by all
# rules; rules with n_max = 300 use the first 300 observations. To save time, the Bayes factor is
# only evaluated where a boundary can be crossed at all: BF10 > threshold needs |t| >= 2 (checked
# below), BF10 < 1/threshold needs n >= n_reach (the smallest n at which BF01 can reach the
# threshold). Skipping the other n does not change the first crossing.
n_sim <- 20000; n_long <- 1000
rules <- list(list(threshold = 10, n_max = 300), list(threshold = 20, n_max = 300), list(threshold = 20, n_max = n_long))
ns_long <- n_min:n_long
n_reach <- sapply(rules, function(r) { n <- n_min; while (1 / bf10_vec(0, n) < r$threshold && n <= n_long) n <- n + 1; n })
stopifnot(max(bf10_vec(rep(2, length(ns_long)), ns_long)) < min(sapply(rules, `[[`, "threshold")))
rule_stop <- function(t_all, r, n_r) {
  cand <- ns_long[ns_long <= r$n_max & (abs(t_all[ns_long]) >= 2 | ns_long >= n_r)]
  for (start in seq_len(ceiling(length(cand) / 50)) * 50 - 49) {
    idx <- cand[start:min(start + 49, length(cand))]
    bf <- bf10_vec(t_all[idx], idx)
    hit <- which(bf > r$threshold | bf < 1 / r$threshold)[1]
    if (!is.na(hit)) return(list(decision = if (bf[hit] > r$threshold) "H1" else "H0", n = idx[hit]))
  }
  list(decision = "undecided", n = r$n_max)
}
peek_sig <- logical(n_sim); peek_n <- integer(n_sim)
dec <- matrix("", n_sim, length(rules)); dec_n <- matrix(0L, n_sim, length(rules))
for (k in seq_len(n_sim)) {
  set.seed(20261009 + k)
  pk <- p_path(rnorm(n_long))
  sig <- which(pk$p[ns] < 0.05)[1]
  peek_sig[k] <- !is.na(sig); peek_n[k] <- if (is.na(sig)) n_max else ns[sig]
  for (j in seq_along(rules)) {
    st <- rule_stop(pk$t, rules[[j]], n_reach[j])
    dec[k, j] <- st$decision; dec_n[k, j] <- st$n
  }
}
rule_summary <- lapply(seq_along(rules), function(j) c(rules[[j]], list(
  false_h1 = mean(dec[, j] == "H1"), correct_h0 = mean(dec[, j] == "H0"),
  inconclusive = mean(dec[, j] == "undecided"), median_n = median(dec_n[, j]),
  median_n_h0 = if (any(dec[, j] == "H0")) median(dec_n[dec[, j] == "H0", j]) else NA,
  n_reach_h0 = n_reach[j])))
bf_decision <- dec[, 1]; bf_n <- dec_n[, 1] # BF 10, n <= 300 (the rule of the example run)
# asymmetry: smallest n at which BF01 can reach 20 at all (t = 0 gives the largest BF01)
n_reach_20 <- n_max
while (1 / bf10_one(0, n_reach_20) < 20) n_reach_20 <- n_reach_20 + 1

sequential <- list(
  seed = seed_seq, n_min = n_min, n_max = n_max,
  n = ns, p = pt_path$p[ns], bf01 = bf01_path,
  first_sig_n = first_sig, first_sig_p = pt_path$p[first_sig], bf01_at_first_sig = 1 / bf10_one(pt_path$t[first_sig], first_sig),
  p_end = pt_path$p[n_max], bf01_end = tail(bf01_path, 1),
  example_stop = list(decision = ex_stop$decision, n = ex_stop$n, bf01 = bf01_path[ns == ex_stop$n]),
  n_sim = n_sim,
  peeking_false_positive = mean(peek_sig), peeking_median_n = median(peek_n),
  bf_rule = list(threshold = bf_thr, false_h1 = mean(bf_decision == "H1"), correct_h0 = mean(bf_decision == "H0"),
                 inconclusive = mean(bf_decision == "undecided"), median_n = median(bf_n)),
  rules = rule_summary,
  max_bf01_at_n_max = 1 / bf10_one(0, n_max), n_reach_bf01_20 = n_reach_20,
  bf_vectorized_max_rel_error = bf_check
)

# 4. garden of forking paths ------------------------------------------------------------------
# Null data set: two groups, two correlated outcomes (r = .5), sex recorded; data collection
# planned with 20 per group, optionally extended to 30 per group.
make_data <- function() {
  n <- 30
  y1 <- rnorm(2 * n); y2 <- 0.5 * y1 + sqrt(0.75) * rnorm(2 * n)
  data.frame(group = rep(c("A", "B"), each = n), order = rep(1:n, 2), y1 = y1, y2 = y2,
             female = rbinom(2 * n, 1, 0.5))
}
forks <- expand.grid(stop = c(20, 30), outliers = c("keep", "remove"), test = c("t", "MW"),
                     outcome = c("y1", "y2"), subgroup = c("all", "women"), stringsAsFactors = FALSE)
analyse <- function(d, f) {
  d <- d[d$order <= f$stop, ]
  if (f$subgroup == "women") d <- d[d$female == 1, ]
  y <- d[[f$outcome]]
  if (f$outliers == "remove") {
    z <- ave(y, d$group, FUN = function(v) (v - mean(v)) / sd(v))
    keep <- abs(z) <= 2; d <- d[keep, ]; y <- y[keep]
  }
  if (f$test == "t") t.test(y ~ d$group)$p.value else wilcox.test(y ~ d$group, exact = FALSE)$p.value
}
all_p <- function(d) sapply(seq_len(nrow(forks)), function(i) analyse(d, forks[i, ]))
# documented seed search: first seed whose planned analysis (20 per group, all data, t-test,
# outcome 1, everybody) is not significant, while 2 to 4 of the 32 analyses give p < .05
seed_fork <- NA
for (s in 1:5000) {
  set.seed(s); d <- make_data(); p <- all_p(d)
  if (p[1] > 0.05 && sum(p < 0.05) >= 2 && sum(p < 0.05) <= 4) { seed_fork <- s; break }
}
set.seed(seed_fork); p_fork <- all_p(make_data())
n_sim_fork <- 5000
set.seed(20261010)
any_sig <- replicate(n_sim_fork, any(all_p(make_data()) < 0.05))
forking <- list(
  seed = seed_fork, forks = forks, p = p_fork, n_sig = sum(p_fork < 0.05), planned_p = p_fork[1],
  n_sim = n_sim_fork, any_sig_rate = mean(any_sig)
)

# 5. false positive risk (Colquhoun 2017 scenario) ----------------------------------------------
n_c <- 16; df_c <- 2 * n_c - 2; ncp_c <- 1 / sqrt(2 / n_c)
t_c <- qt(1 - 0.05 / 2, df_c) # observed p exactly .05
lr_c <- (dt(t_c, df_c, ncp_c) + dt(-t_c, df_c, ncp_c)) / (2 * dt(t_c, df_c)) # p(t_obs | H1) / p(t_obs | H0)
fpr_of <- function(pi1) 1 / (1 + lr_c * pi1 / (1 - pi1))
pi_grid <- seq(0.01, 0.99, by = 0.01)
# simulation as in Colquhoun (2017): 100 000 tests per prior, keep those with .045 < p < .05
set.seed(20261011)
pi_sim <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)
n_tests <- 100000
fpr_sim <- sapply(pi_sim, function(pi1) {
  real <- runif(n_tests) < pi1
  tt <- ifelse(real, rt(n_tests, df_c, ncp_c), rt(n_tests, df_c))
  p <- 2 * pt(-abs(tt), df_c)
  sel <- p > 0.045 & p < 0.05
  mean(!real[sel])
})
fpr <- list(n_per_group = n_c, effect_sd = 1, p_obs = 0.05, likelihood_ratio = lr_c,
            power = pt(t_c, df_c, ncp_c, lower.tail = FALSE) + pt(-t_c, df_c, ncp_c),
            prior = pi_grid, fpr = fpr_of(pi_grid), fpr_50 = fpr_of(0.5), fpr_10 = fpr_of(0.1),
            sim_prior = pi_sim, sim_fpr = fpr_sim, sim_n_tests = n_tests)

out <- list(
  note = "generated by frequentist/scripts/frequentist.R; do not edit by hand",
  engine = paste0("BayesFactor ", packageVersion("BayesFactor"), ", R ", getRversion()),
  two_questions = two_questions, cliff = cliff, sequential = sequential, forking = forking, fpr = fpr
)
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
tmp_file <- paste0(out_file, ".tmp") # write first, then replace: the slides never see a half-written file
write_json(out, tmp_file, auto_unbox = TRUE, digits = 6, pretty = TRUE, na = "null")
invisible(file.rename(tmp_file, out_file))
cat("written:", out_file, "\n")
str(out[c("two_questions")][[1]][c("p_two", "p_delta_pos", "bf10", "bf10_savage_dickey", "p_h1_equal_odds")])
str(cliff[c("bf10_p049", "bf10_p051")])
str(sequential[c("seed", "first_sig_n", "first_sig_p", "bf01_at_first_sig", "p_end", "bf01_end", "example_stop", "peeking_false_positive", "peeking_median_n", "bf_rule", "max_bf01_at_n_max", "n_reach_bf01_20", "bf_vectorized_max_rel_error")])
str(forking[c("seed", "n_sig", "planned_p", "any_sig_rate")])
print(round(p_fork, 3))
print(do.call(rbind, lapply(rule_summary, as.data.frame)))
str(fpr[c("likelihood_ratio", "power", "fpr_50", "fpr_10")]); print(round(fpr_sim, 3))
