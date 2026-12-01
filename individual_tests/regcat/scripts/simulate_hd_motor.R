# Synthetic HD clinic cohort for the correlation and regression slides (Ch. 6, regression.typ).
# 100 patients with manifest Huntington's disease; outcome: UHDRS Total Motor Score (TMS).
#
# Data-generating process (plausible, not fitted to any real cohort):
#   - CAG repeat length of the expanded allele: 40 + negative binomial (mean ~ 43.5), max 56
#   - age at motor onset from the CAG-based logistic model of Langbehn et al. (2004, Clin Genet 65:267):
#       mean 21.54 + exp(9.556 - 0.146 CAG), variance 35.55 + exp(17.72 - 0.3269 CAG)
#   - disease duration since motor onset ~ Gamma(2, scale 2.5) years; age = onset + duration
#   - disease burden: CAP = age * (CAG - 33.66) (Zhang et al., 2011)
#   - CSF NfL (log2 pg/mL, median ~ 2400 pg/mL) rises with CAP (Byrne et al., 2017, 2018)
#   - CSF mHTT (log2 fM) rises with CAP and correlates with NfL, no own effect on TMS
#   - BMI falls slightly with CAP (weight loss), no own effect on TMS
#   - education, white blood cell count, depression score (HADS-D): unrelated to TMS
#   - TMS = 32 + 0.10 (CAP - 500) + 4 * NfL beyond CAP + noise (SD 8), at least 5 points
# Hence CAG and age carry the disease burden, NfL adds some information, and duration, mHTT
# and BMI are associated with TMS on their own but redundant given CAG, age and NfL.
#
# Output: ../data/hd_motor.csv (rows in generation order, i.e. random)
# Run from the repository root: Rscript individual_tests/regcat/scripts/simulate_hd_motor.R

out <- file.path("individual_tests", "regcat", "data", "hd_motor.csv")
set.seed(2026)
n <- 100

cag <- pmin(40 + rnbinom(n, size = 3, mu = 3.5), 56)

# age at onset: logistic distribution with CAG-dependent mean and SD, redrawn outside 20-75 years
mu_on <- 21.54 + exp(9.556 - 0.1460 * cag)
sd_on <- sqrt(35.55 + exp(17.72 - 0.3269 * cag))
draw_onset <- function(i) mu_on[i] + sd_on[i] * sqrt(3) / pi * qlogis(runif(length(i)))
onset <- draw_onset(seq_len(n))
while (any(bad <- onset < 20 | onset > 75)) onset[bad] <- draw_onset(which(bad))

duration <- pmin(pmax(rgamma(n, shape = 2, scale = 2.5), 0.3), 18)
age <- onset + duration
cap <- age * (cag - 33.66)

nfl_mean <- 11.2 + 0.0055 * (cap - 500)
nfl <- nfl_mean + rnorm(n, 0, 0.5)
nfl_res <- nfl - nfl_mean
mhtt <- 5.9 + 0.003 * (cap - 500) + 0.45 * nfl_res + rnorm(n, 0, 0.55)
bmi <- 24.5 - 0.01 * (cap - 500) + rnorm(n, 0, 3.4)
education <- round(pmin(pmax(rnorm(n, 13, 2.8), 8), 20))
wbc <- round(rlnorm(n, log(6.4), 0.22), 1)
depression <- pmin(rpois(n, 5), 21)

# motor score: redraw the noise for the few patients below 5 points (manifest HD)
tms_mean <- 32 + 0.10 * (cap - 500) + 4 * nfl_res
tms <- tms_mean + rnorm(n, 0, 8)
while (any(bad <- tms < 5)) tms[bad] <- tms_mean[bad] + rnorm(sum(bad), 0, 8)

d <- data.frame(
  id = sprintf("HD%03d", seq_len(n)),
  tms = round(tms),
  cag = cag,
  age = round(age, 1),
  age_onset = round(onset, 1),
  duration = round(duration, 1),
  nfl_log2 = round(nfl, 2),
  mhtt_log2 = round(mhtt, 2),
  bmi = round(bmi, 1),
  education = education,
  wbc = wbc,
  depression = depression
)
write.csv(d, out, row.names = FALSE)
cat("written:", out, "\n")
