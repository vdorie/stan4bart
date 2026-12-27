# stan4bart binary response

# predictions take their threads from the session when they run, at most 2 here
options(mc.cores = 2L)

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(100, TRUE, TRUE, TRUE)
rm(generateFriedmanData)

df <- with(testData, data.frame(x, g.1, g.2, y, z))
rm(testData)


# extract matches fitted in causal setting model, under either link
df.train <- df

for (family in list(binomial("probit"), binomial("logit"))) {
  fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df.train,
                   family = family,
                   cores = 2, verbose = -1L, chains = 3, warmup = 7, iter = 13,
                   bart_args = list(n.trees = 11),
                   treatment = z)

  samples.ev.train <- extract(fit)
  samples.ev.test  <- extract(fit, sample = "test")

  fitted.ev.train <- apply(samples.ev.train, 1, mean)
  fitted.ev.test  <- apply(samples.ev.test,  1, mean)

  expect_equal(fitted.ev.train, fitted(fit, "ev", "train"), info = family$link)
  expect_equal(fitted.ev.test,  fitted(fit, "ev", "test"), info = family$link)
}

# nonlinearities are estimated well
if (at_home() && requireNamespace("lme4", quietly = TRUE)) {
  rows.train <- seq_len(floor(0.8 * nrow(df)))
  rows.test  <- seq.int(floor(0.8 * nrow(df)) + 1L, nrow(df))

  df.train <- df[rows.train,]
  df.test  <- df[rows.test,]

  stan4bart_fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                             df.train,
                             verbose = -1L,
                             test = df.test,
                             cores = 2)

  stan4bart_fitted <- fitted(stan4bart_fit, sample = "test")
  stan4bart_dev <- -2 * mean(log(ifelse(df.test$y == 1, stan4bart_fitted, 1 - stan4bart_fitted)))

  glmer_control <- lme4::glmerControl(check.conv.grad     = "ignore",
                                      check.conv.singular = "ignore",
                                      check.conv.hess     = "ignore")
  glmer_fit <- lme4::glmer(y ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10 + z + (1 + X4 | g.1) + (1 | g.2),
                           df.train, family = binomial(link = "probit"),
                           control = glmer_control)

  glmer_fitted <- predict(glmer_fit, newdata = df.test, type = "response")
  glmer_dev <- -2 * mean(log(ifelse(df.test$y == 1, glmer_fitted, 1 - glmer_fitted)))


  base_bart_fit <- dbarts::bart(y ~ ., df.train, test = df.test, verbose = FALSE,
                                n.samples = 1000, n.burn = 1000, seed = 0, n.threads = 2)

  base_bart_fitted <- fitted(base_bart_fit, sample = "test")
  base_bart_dev <- -2 * mean(log(ifelse(df.test$y == 1, base_bart_fitted, 1 - base_bart_fitted)))


  # The third comparator used to be dbarts::rbart_vi. dbarts retired it in
  # favour of this package, so the two survivors carry the intent: beat the
  # parametric GLMM, and stay within reach of a forest with no group term.
  expect_true(stan4bart_dev <= glmer_dev)
  # low sample size, so we cut ourselves some slack
  expect_true(stan4bart_dev <= 1.35 * base_bart_dev)
}

# predict matches supplied data, under either link
df.train <- df[seq_len(floor(0.8 * nrow(df))),]
df.test  <- df[seq.int(floor(0.8 * nrow(df)) + 1L, nrow(df)),]

for (family in list(binomial("probit"), binomial("logit"))) {
  fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                   df.train,
                   family = family,
                   test = df.test,
                   cores = 1, verbose = -1L, chains = 3, warmup = 7, iter = 13,
                   bart_args = list(n.trees = 11, keepTrees = TRUE))

  samples.pred <- predict(fit, df.train, type = "indiv.bart")
  samples.ev   <- extract(fit, "indiv.bart", "train")
  expect_equal(samples.pred, samples.ev, info = family$link)

  samples.pred <- predict(fit, df.train, type = "indiv.fixef")
  samples.ev   <- extract(fit, "indiv.fixef", "train")
  expect_equal(samples.pred, samples.ev, info = family$link)

  samples.pred <- predict(fit, df.train, type = "indiv.ranef")
  samples.ev   <- extract(fit, "indiv.ranef", "train")
  expect_equal(samples.pred, samples.ev, info = family$link)

  samples.pred <- predict(fit, df.train, type = "ev")
  samples.ev   <- extract(fit, "ev", "train")
  expect_equal(samples.pred, samples.ev, info = family$link)


  samples.pred <- predict(fit, df.test, type = "indiv.bart")
  samples.ev   <- extract(fit, "indiv.bart", "test")
  expect_equal(samples.pred, samples.ev, info = family$link)

  samples.pred <- predict(fit, df.test, type = "indiv.fixef")
  samples.ev   <- extract(fit, "indiv.fixef", "test")
  expect_equal(samples.pred, samples.ev, info = family$link)

  samples.pred <- predict(fit, df.test, type = "indiv.ranef")
  samples.ev   <- extract(fit, "indiv.ranef", "test")
  expect_equal(samples.pred, samples.ev, info = family$link)

  samples.pred <- predict(fit, df.test, type = "ev")
  samples.ev   <- extract(fit, "ev", "test")
  expect_equal(samples.pred, samples.ev, info = family$link)
}

# ppd has approximately right amount of noise
if (at_home()) {
  df.train <- df

  set.seed(0)
  fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df.train,
                   cores = 1, verbose = -1L, chains = 3, warmup = 7, iter = 13,
                   bart_args = list(n.trees = 11))

  samples.ev  <- extract(fit)
  samples.ppd <- extract(fit, type = "ppd")

  expect_true(mean((apply(samples.ev, 2, mean) - apply(samples.ppd, 2, mean))^2) <= 1e-1)


  # Given ev, each standardized term has mean 0 and variance 1, so r has sd
  # 1 / sqrt(n) over the n finite terms: 0.024 for one ppd draw of this fit,
  # which put a fixed bar of 0.05 at two sd. Averaging 25 ppd draws of the
  # one fit gives sd 0.0047; the bar is 4 sd at the test's own n.
  samples.ppd <- replicate(25L, extract(fit, type = "ppd"))
  r <- (as.vector(samples.ev) - samples.ppd) / sqrt(as.vector(samples.ev) * (1 - as.vector(samples.ev)))
  r <- r[!is.nan(r)]
  expect_true(abs(mean(r)) <= 4 / sqrt(length(r)))
}
