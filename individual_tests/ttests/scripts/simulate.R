# Data for the t-test family of Ch. 6 (individual_tests/ttests.typ)
#
# Writes to ../data/:
#   nfl_premanifest.csv   one-sample t-test: CSF NfL (pg/mL) of premanifest HD gene carriers far
#                         from predicted onset, in the order of recruitment. First look = first 15 rows (n_min);
#                         recruitment continued under the pre-specified stopping rule below.
#   nfl_groups.csv        independent-samples t-test: CSF NfL of premanifest carriers close to
#                         predicted onset vs. early manifest HD (15 + 15), rows in random order
#   ipsc_mhtt.csv         paired t-test: mHTT in sister wells of iPSC-derived neurons from 8 HD
#                         patient lines, one well randomized to a control ASO, one to NeuroProtect
#   sleep_long.csv        REAL DATA (mini-lab): Cushny & Peebles (1905), analysed by Student (1908);
#   sleep_wide.csv        identical to "Sleep" in the JASP Data Library (1. Descriptives) and to
#                         R's datasets::sleep; long format as in JASP, wide format for the paired test
#
# All other data are synthetic. Distributions follow the literature (log-normal NfL; CSF NfL is
# raised already in premanifest HD and higher still in manifest HD: Byrne et al. 2017, 2018;
# Scahill et al. 2020), but the numbers do not come from any real study.
#
# Usage: Rscript individual_tests/ttests/scripts/simulate.R
# Uses the R packages bundled with JASP 0.98.1 (BayesFactor 0.9.12-4.7 for the stopping rule);
# optionally set JASP_RLIB to a library that holds them.

if (nzchar(Sys.getenv("JASP_RLIB"))) .libPaths(c(Sys.getenv("JASP_RLIB"), .libPaths()))
suppressMessages(library(BayesFactor))

args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
here <- if (length(file_arg)) dirname(normalizePath(file_arg)) else getwd()
data_dir <- normalizePath(file.path(here, "..", "data"), mustWork = FALSE)
dir.create(data_dir, showWarnings = FALSE)
out <- function(df, name) write.csv(df, file.path(data_dir, name), row.names = FALSE, quote = FALSE)

# one-sided JZS Bayes factor H+: delta > 0 vs. H0: delta = 0, as in JASP's main table
bf_plus0 <- function(x, mu0) {
  t <- unname(t.test(x - mu0)$statistic)
  exp(ttest.tstat(t = t, n1 = length(x), rscale = 0.707, nullInterval = c(0, Inf))$bf)
}

# 1. One-sample t-test with sequential recruitment -------------------------------------------
# reference value mu0 = 500 pg/mL (healthy adults of the same age, same assay; synthetic)
# stopping rule fixed before the first carrier: from n = 15 on, after every new patient,
# stop if BF+0 >= 20 or BF+0 <= 1/20; at the latest at n = 60
mu0 <- 500
rule <- list(n_min = 15, n_max = 60, upper = 20, lower = 1 / 20)
set.seed(2691)
nfl <- round(exp(rnorm(rule$n_max, log(570), 0.30)))
n_stop <- rule$n_max
for (n in rule$n_min:rule$n_max) {
  b <- bf_plus0(nfl[1:n], mu0)
  if (b >= rule$upper || b <= rule$lower) { n_stop <- n; break }
}
out(data.frame(patient = seq_len(n_stop), nfl = nfl[1:n_stop]), "nfl_premanifest.csv")

# 2. Independent samples: premanifest close to onset vs. early manifest HD ---------------------
# same coefficient of variation in both groups (log-normal), so the SDs differ moderately
set.seed(16)
pre <- round(exp(rnorm(15, log(1000), 0.33)))
man <- round(exp(rnorm(15, log(1380), 0.33)))
groups <- data.frame(group = rep(c("premanifest", "manifest"), each = 15), nfl = c(pre, man))
set.seed(116)
groups <- groups[sample(nrow(groups)), ]
out(data.frame(id = seq_len(nrow(groups)), groups), "nfl_groups.csv")

# 3. Paired: iPSC-derived neurons, 8 patient lines, sister wells ------------------------------
# the lines differ strongly in their mHTT level; NeuroProtect lowers it by about 20 %
set.seed(358)
n_lines <- 8
level <- exp(rnorm(n_lines, log(100), 0.30))
control <- round(level * exp(rnorm(n_lines, 0, 0.10)), 1)
neuroprotect <- round(level * exp(log(0.80) + rnorm(n_lines, 0, 0.10)), 1)
out(data.frame(line = sprintf("L%d", seq_len(n_lines)), control_aso = control, neuroprotect = neuroprotect),
    "ipsc_mhtt.csv")

# 4. Sleep (real data) -------------------------------------------------------------------------
# extra = additional hours of sleep compared with a control night; group = drug; ID = patient
sl <- datasets::sleep
out(data.frame(extra = sl$extra, group = as.integer(sl$group), ID = as.integer(sl$ID)), "sleep_long.csv")
out(data.frame(ID = 1:10, drug1 = sl$extra[sl$group == 1], drug2 = sl$extra[sl$group == 2]), "sleep_wide.csv")

cat("written to", data_dir, "\n")
