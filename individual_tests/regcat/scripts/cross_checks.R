# Independent cross-checks of the numbers in correlation.json, regression_bma.json and categorical.json
# (different engine or closed-form formula; prints the absolute or relative differences).
# Uses the R packages bundled with JASP 0.98.1. Run from the repository root after regression.R
# and categorical.R: Rscript individual_tests/regcat/scripts/cross_checks.R

suppressMessages({
  library(BayesFactor)
  library(jsonlite)
})
dir <- file.path("individual_tests", "regcat", "data")
d <- read.csv(file.path(dir, "hd_motor.csv"))
cr <- fromJSON(file.path(dir, "correlation.json"))
rg <- fromJSON(file.path(dir, "regression_bma.json"), simplifyVector = FALSE)
ct <- fromJSON(file.path(dir, "categorical.json"), simplifyVector = FALSE)
rel <- function(a, b) sprintf("%.2g", abs(a - b) / abs(b))

# 1. correlation: exact likelihood of r (hypergeometric form) integrated over the uniform prior on rho
cor_bf10 <- function(r, n) {
  lik <- function(rho) exp(((n - 1) / 2) * log(1 - rho^2) - (n - 3 / 2) * log(1 - rho * r) +
    log(Re(hypergeo::hypergeo(1 / 2, 1 / 2, n - 1 / 2, (1 + rho * r) / 2))))
  num <- integrate(Vectorize(lik), -1, 1)$value / 2
  num / lik(0)
}
cat("correlation BF10 (CAG vs. onset): bstats", cr$cag_onset$bf10, " exact integral",
    cor_bf10(cr$cag_onset$r, 100), " BayesFactor",
    exp(correlationBF(d$cag, d$age_onset, rscale = 1)@bayesFactor$bf), "\n")
cat("correlation BF10 (depression vs. TMS): bstats", cr$depression_tms$bf10, " exact integral",
    cor_bf10(cr$depression_tms$r, 100), "\n")

# 2. regression: P(M) under Beta-binomial(1, 1), BF_M from P(M) and P(M | data), BF vs. null with BayesFactor
k <- rg$k
for (m in rg$models[1:5]) {
  pm <- 1 / ((k + 1) * choose(k, m$size))
  bfm <- (m$posterior / (1 - m$posterior)) / (pm / (1 - pm))
  f <- as.formula(paste("tms ~", m$model))
  bf_bayesfactor <- exp(lmBF(f, data = d, rscaleCont = 0.354)@bayesFactor$bf)
  cat(sprintf("%-38s P(M) diff %.1e | BF_M rel. diff %s | BF10 BAS %.4g vs. BayesFactor %.4g\n",
              m$model, abs(pm - m$prior), rel(m$bf_m, bfm), m$bf10_null, bf_bayesfactor))
}
for (cf in rg$coefficients) {
  cat(sprintf("%-11s BF_incl %.4g vs. odds of P(incl | data) %.4g\n", cf$name, cf$bf_incl, cf$p_incl / (1 - cf$p_incl)))
}

# 3. binomial test: closed form (Beta-binomial marginal likelihood)
b <- ct$binomial
m1 <- integrate(function(t) dbinom(16, 20, t), 0, 0.9)$value / 0.9 # theta ~ U(0, 0.9) under H-
cat("binomial BF-0:", b$bf_dir, " numerical", m1 / dbinom(16, 20, 0.9), "\n")

# 4. multinomial test: Dirichlet-multinomial marginal likelihood vs. multinomial under 1:2:1
x <- unlist(ct$multinomial$counts)
lm1 <- lgamma(3) + sum(lgamma(1 + x)) - lgamma(3 + sum(x))
cat("multinomial BF10:", ct$multinomial$bf10, " closed form",
    exp(lm1 - sum(x * log(c(0.25, 0.5, 0.25)))), "\n")

# 5. Lister, rows fixed: two independent Beta(1, 1) binomials vs. one common rate (Jamil et al., 2017)
bf_rows <- exp(lbeta(8, 4) + lbeta(10, 6) - lbeta(17, 9) - lbeta(1, 1))
cat("Lister BF10 (rows fixed):", ct$lister$bf10, " closed form", bf_rows, "\n")
p_plus <- integrate(function(t1) dbeta(t1, 8, 4) * pbeta(t1, 10, 6), 0, 1)$value
cat("Lister BF+0:", ct$lister$bfplus0, " closed form", bf_rows * p_plus / 0.5, "\n")

# 6. A/B test: BF+0 by brute-force integration over psi ~ N(0, 1) and beta ~ N(0, 1)
#    (p1 = plogis(beta - psi / 2), p2 = plogis(beta + psi / 2); Kass & Vaidyanathan, 1992)
lik_ab <- function(beta, psi) dbinom(25, 500, plogis(beta - psi / 2)) * dbinom(40, 500, plogis(beta + psi / 2))
inner <- function(psi) sapply(psi, function(p) integrate(function(bt) lik_ab(bt, p) * dnorm(bt), -8, 4)$value)
m_plus <- integrate(function(p) inner(p) * 2 * dnorm(p), 0, 6)$value
m_0 <- integrate(function(bt) lik_ab(bt, 0) * dnorm(bt), -8, 4)$value
cat("A/B BF+0:", ct$ab$bf$bfplus0, " numerical", m_plus / m_0, "\n")
