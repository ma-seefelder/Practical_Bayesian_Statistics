# Ch. 6, Mini-lab 2: Bayesian two-way ANOVA on the JASP Data Library set "Tooth Growth" (REAL DATA)
#
# Data: ../data/tooth_growth.csv, copied unchanged from the JASP 0.98.1 Data Library (3. ANOVA/Tooth Growth.csv);
# originally Crampton (1947), J Nutr 33:491-504, distributed with R as `ToothGrowth`.
# 60 guinea pigs, length of odontoblasts (len) after vitamin C at 0.5, 1 or 2 mg/day (coded 500/1000/2000)
# given as orange juice (OJ) or ascorbic acid (VC); 10 animals per cell.
#
# Analysis as JASP Bayesian ANOVA with default settings: len ~ supp * dose (dose as nominal factor), r = 0.5,
# uniform model prior, Effects -> "Across matched models"; posterior cell means under the full model.
# Output: ../data/tooth_growth.json (solution slide of the mini-lab)

source("common.R")

d <- read.csv(file.path(data_dir, "tooth_growth.csv"))
d$supp <- factor(d$supp, c("OJ", "VC"))
d$dose <- factor(d$dose, c(500, 1000, 2000))

model_names <- c("Null model", "supp", "dose", "supp + dose", "supp + dose + supp:dose")
model_terms <- list(character(0), "supp", "dose", c("supp", "dose"), c("supp", "dose", "supp:dose"))
fs <- list(len ~ supp, len ~ dose, len ~ supp + dose, len ~ supp + dose + supp:dose)

set.seed(2026)
lb <- t(sapply(fs, log_bf, data = d))
models <- model_table(model_names, c(0, lb[, "logbf"]), c(NA, lb[, "error"]))
effects <- matched_inclusion(c("supp", "dose", "supp:dose"), model_terms, models)
interaction_by_hand <- models$BF10[5] / models$BF10[4]

set.seed(2026)
post <- as.matrix(posterior(lmBF(len ~ supp + dose + supp:dose, d, rscaleFixed = r_fixed, progress = FALSE),
                            iterations = 1e5, progress = FALSE))
cells <- do.call(rbind, lapply(levels(d$supp), function(s) do.call(rbind, lapply(levels(d$dose), function(g) {
  x <- post[, "mu"] + post[, paste0("supp-", s)] + post[, paste0("dose-", g)] + post[, paste0("supp:dose-", s, ".&.", g)]
  data.frame(supp = s, dose = as.numeric(g), mean_obs = mean(d$len[d$supp == s & d$dose == g]), t(summ(x)))
}))))
oj_minus_vc <- do.call(rbind, lapply(levels(d$dose), function(g) {
  x <- (post[, "supp-OJ"] + post[, paste0("supp:dose-OJ.&.", g)]) - (post[, "supp-VC"] + post[, paste0("supp:dose-VC.&.", g)])
  data.frame(dose = as.numeric(g), t(summ(x)))
}))

# classical two-way ANOVA for comparison (balanced design: type I = type III sums of squares)
aov_tab <- anova(lm(len ~ supp * dose, data = d))
classical <- data.frame(effect = c("supp", "dose", "supp:dose"), F = aov_tab$`F value`[1:3],
                        df1 = aov_tab$Df[1:3], df2 = aov_tab$Df[4], p = aov_tab$`Pr(>F)`[1:3])

res <- list(source = "JASP 0.98.1 Data Library, 3. ANOVA/Tooth Growth.csv (Crampton, 1947)",
            n = nrow(d), models = models, effects = effects, interaction_by_hand = interaction_by_hand,
            cells = cells, oj_minus_vc = oj_minus_vc, classical = classical)
print(models, digits = 4); print(effects, digits = 4); print(cells, digits = 3); print(oj_minus_vc, digits = 3); print(classical, digits = 3)
write_json_file(res, "tooth_growth.json")
