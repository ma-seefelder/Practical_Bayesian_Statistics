library(BAS)  # the engine behind JASP's Bayesian linear regression
d <- read.csv("hd_motor.csv")
fit <- bas.lm(tms ~ cag + age + duration + nfl_log2 + mhtt_log2 +
                bmi + education + wbc + depression, data = d,
              prior = "JZS", alpha = 0.354^2,       # JASP: JZS, r = 0.354
              modelprior = beta.binomial(1, 1))     # JASP default
summary(fit)                # best models: P(M | data), BF, R^2
fit$probne0                 # P(incl | data) of each predictor
confint(coef(fit))          # model-averaged estimates, 95% CrI
new <- data.frame(cag = 47, age = 41, duration = 4, nfl_log2 = 11.6,
  mhtt_log2 = 6.2, bmi = 23, education = 13, wbc = 6.4, depression = 5)
confint(predict(fit, new, estimator = "BMA", se.fit = TRUE))  # 95% PI
