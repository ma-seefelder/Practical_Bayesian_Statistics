# Shared helpers for the linear-model examples of Ch. 6 (ANOVA, RM-ANOVA, ANCOVA, LMM, mini-lab).
#
# Uses the R packages bundled with JASP 0.98.1 (BayesFactor 0.9.12-4.7, rstanarm 2.32.2, stanova 0.3-0,
# emmeans 2.0.1, bain 0.2.11), i.e. the same engines as the JASP GUI. Prepend the library that holds them, e.g.
#   .libPaths(c("<path-to-jasp-r-library>", .libPaths()))
# The functions below re-implement the JASP output tables (jaspAnova 0.95.5, .BANOVAfinalizeInternalTable,
# BANOVAcomputMatchedInclusion, .BANOVAnullControlPostHocTable) on top of BayesFactor::lmBF, so that the
# numbers on the slides are what JASP shows (up to Monte Carlo error).
#
# Run all scripts from the folder individual_tests/linear/scripts; they write to ../data/.

suppressPackageStartupMessages({
  library(BayesFactor)
  library(jsonlite)
})

data_dir <- file.path("..", "data")

## JASP defaults (Bayesian ANOVA / ANCOVA / RM-ANOVA): r = 0.5 fixed, 1 random, 0.354 covariates
r_fixed <- 0.5
r_random <- 1
r_cont <- 0.354

#' log BF of one lmBF model against the intercept-only model (or against `null` if given)
log_bf <- function(formula, data, whichRandom = NULL, iterations = 1e5, null = NULL) {
  bf <- lmBF(formula, data = data, whichRandom = whichRandom, rscaleFixed = r_fixed,
             rscaleRandom = r_random, rscaleCont = r_cont, iterations = iterations, progress = FALSE)
  if (!is.null(null)) bf <- bf / null
  c(logbf = bf@bayesFactor$bf, error = bf@bayesFactor$error)
}

#' JASP model comparison table from log BF10 (against the null model, null first) with uniform model prior
model_table <- function(models, logbf, error) {
  prior <- rep(1 / length(models), length(models))
  lp <- logbf + log(prior)
  post <- exp(lp - max(lp)); post <- post / sum(post)
  bfm <- (post / (1 - post)) / (prior / (1 - prior))
  data.frame(model = models, pM = prior, pMdata = post, BFM = bfm, BF10 = exp(logbf),
             error = 100 * error, stringsAsFactors = FALSE)
}

#' inclusion BF across matched models (JASP: Effects -> Across matched models), as in BANOVAcomputMatchedInclusion
#' `terms`: list of character vectors, the effects in each model (same order as tab$model)
matched_inclusion <- function(effects, terms, tab) {
  contains_higher <- function(m, e) {
    comp <- strsplit(e, ":")[[1]]
    any(vapply(m, function(t) {
      tc <- strsplit(t, ":")[[1]]
      length(tc) > length(comp) && all(comp %in% tc)
    }, logical(1)))
  }
  lower_of <- function(e) {
    comp <- strsplit(e, ":")[[1]]
    effects[vapply(effects, function(t) {
      tc <- strsplit(t, ":")[[1]]
      length(tc) < length(comp) && all(tc %in% comp)
    }, logical(1))]
  }
  out <- lapply(effects, function(e) {
    incl <- vapply(terms, function(m) e %in% m && !contains_higher(m, e), logical(1))
    excl <- vapply(terms, function(m) !(e %in% m) && !contains_higher(m, e) && all(lower_of(e) %in% m), logical(1))
    p_in <- sum(tab$pM[incl]); p_ex <- sum(tab$pM[excl])
    q_in <- sum(tab$pMdata[incl]); q_ex <- sum(tab$pMdata[excl])
    data.frame(effect = e, pIncl = p_in, pExcl = p_ex, pInclData = q_in, pExclData = q_ex,
               BFincl = (q_in / q_ex) / (p_in / p_ex), stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

#' JASP post hoc table: default t-tests (r = 1/sqrt(2)), prior odds corrected for multiplicity
#' (Westfall, Johnson & Utts, 1997): P(H0) per comparison = 0.5^(2/J)
posthoc_table <- function(y, g, levels, paired = FALSE) {
  pH0 <- 0.5^(2 / length(levels))
  prior_odds <- (1 - pH0) / pH0
  pairs <- utils::combn(levels, 2)
  rows <- lapply(seq_len(ncol(pairs)), function(i) {
    x1 <- y[g == pairs[1, i]]; x2 <- y[g == pairs[2, i]]
    bf <- ttestBF(x = x1, y = x2, rscale = 1 / sqrt(2), paired = paired)
    data.frame(i = pairs[1, i], j = pairs[2, i], prior_odds = prior_odds,
               post_odds = prior_odds * exp(bf@bayesFactor$bf), BF10U = exp(bf@bayesFactor$bf),
               error = 100 * bf@bayesFactor$error, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' median and central 95% interval of a vector of posterior draws
summ <- function(x) c(median = median(x), lo = unname(quantile(x, 0.025)), hi = unname(quantile(x, 0.975)))

write_json_file <- function(x, file) {
  writeLines(toJSON(x, digits = 8, pretty = TRUE, dataframe = "rows", auto_unbox = TRUE, na = "null"),
             file.path(data_dir, file))
}
