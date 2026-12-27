# predicting/extracting random effects for grouping-factor levels not seen
# during training (sample_new_levels), including levels that are entirely
# new for a multi-predictor (random slope + intercept) grouping factor

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(120, TRUE, TRUE, FALSE)
rm(generateFriedmanData)

df <- with(testData, data.frame(x, g.1, g.2, y, z))
rm(testData)

df.train <- df[1:90,]
df.test  <- df[91:120,]

# g.1 has a random slope and intercept (p = 2, correlated), g.2 has a random
# intercept only (p = 1); mark half the test rows with brand-new levels for
# both grouping factors, disjoint from anything in training
set.seed(11)
new.rows <- sort(sample(nrow(df.test), 15))
df.test$g.1[new.rows] <- df.test$g.1[new.rows] + 1000L
df.test$g.2[new.rows] <- df.test$g.2[new.rows] + 1000L

fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                 df.train, test = df.test,
                 cores = 1, verbose = -1L, chains = 2, warmup = 3, iter = 8,
                 bart_args = list(n.trees = 5, keepTrees = TRUE))

# sample_new_levels = FALSE: brand-new groups get exactly zero random effect,
# levels seen during training keep their normal, non-zero contribution
indiv.ranef.false <- extract(fit, "indiv.ranef", sample = "test", sample_new_levels = FALSE)
expect_equal(dim(indiv.ranef.false), c(nrow(df.test), (8L - 3L) * 2L))
expect_true(all(indiv.ranef.false[new.rows,] == 0))
expect_true(any(indiv.ranef.false[-new.rows,] != 0))

# sample_new_levels = TRUE: brand-new groups get draws from the posterior
# predictive distribution (non-zero, reproducible under a fixed seed), while
# previously-seen levels are unaffected
set.seed(3)
indiv.ranef.true1 <- extract(fit, "indiv.ranef", sample = "test", sample_new_levels = TRUE)
set.seed(3)
indiv.ranef.true2 <- extract(fit, "indiv.ranef", sample = "test", sample_new_levels = TRUE)

expect_equal(indiv.ranef.true1, indiv.ranef.true2)
expect_true(var(as.vector(indiv.ranef.true1[new.rows,])) > 0)
expect_equal(indiv.ranef.true1[-new.rows,], indiv.ranef.false[-new.rows,])

# predict() agrees with extract() for both settings
predict.false <- predict(fit, df.test, type = "indiv.ranef", sample_new_levels = FALSE)
expect_equal(unname(predict.false), unname(indiv.ranef.false))

set.seed(3)
predict.true <- predict(fit, df.test, type = "indiv.ranef", sample_new_levels = TRUE)
expect_equal(unname(predict.true), unname(indiv.ranef.true1))

# ev/ppd still compose correctly when some rows draw new-level random effects
ev <- extract(fit, "ev", sample = "test", sample_new_levels = FALSE)
indiv.fixef <- extract(fit, "indiv.fixef", sample = "test")
indiv.bart  <- extract(fit, "indiv.bart",  sample = "test")
expect_equal(unname(ev), unname(indiv.fixef + indiv.ranef.false + indiv.bart))

# statistical check (larger n, single posterior sample): draws for brand-new
# groups should reproduce the fitted Sigma for a random-slope grouping factor,
# not merely be non-zero (regression test for the levelfun sample_new_levels
# reconstruction: a prior version of this code errored outright for p > 1
# grouping factors, and separately sampled draws with the wrong covariance
# orientation whenever the random slope and intercept were correlated)
if (at_home()) {
  n.big <- 400L
  set.seed(21)
  big.train <- df[sample(nrow(df), n.big, replace = TRUE),]
  big.test  <- big.train
  big.test$g.1 <- seq_len(n.big) + 10000L  # every test row is a brand-new g.1 level
  big.test$X4  <- 0                        # isolate the intercept component

  fit.big <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                       big.train, test = big.test,
                       cores = 1, verbose = -1L, chains = 1, warmup = 5, iter = 6,
                       bart_args = list(n.trees = 5, keepTrees = TRUE))

  Sigma.g1 <- extract(fit.big, "Sigma", combine_chains = FALSE)[["g.1"]][,,1L,1L]
  ranef.new <- extract(fit.big, "indiv.ranef", sample = "test", sample_new_levels = TRUE,
                       combine_chains = FALSE)[,1L,1L]
  # a test row's random part also holds the fitted intercept of its g.2
  # level, which the fit saw: that part alone is what the row reports with no
  # new level sampled, and it comes off before the variance is taken
  ranef.seen <- extract(fit.big, "indiv.ranef", sample = "test", sample_new_levels = FALSE,
                        combine_chains = FALSE)[,1L,1L]

  empirical.var <- var(ranef.new - ranef.seen)
  target.var <- Sigma.g1["(Intercept)", "(Intercept)"]
  # a Monte Carlo check, not a bitwise one: n.big independent draws under the
  # one kept draw's Sigma, so the ratio is a chi-squared on n.big - 1 degrees
  # of freedom over them, standard deviation 0.07. Over seeds 21 to 55 it ran
  # from 0.885 to 1.211.
  r <- empirical.var / target.var
  expect_true(r > 0.75 && r < 1.35)
}

# A level of the data's grouping factor that no fitted row holds, listed
# between levels the fit holds: each row takes its own level's effect, matched
# by name, and the level no fitted row holds is a new level. Here it is held
# only by a row missing its response, which goes to the test rows, and under
# na.exclude by a row a fixed effect drops, whose training row is missing.
set.seed(14)
n.lv <- 60L
df.lv <- data.frame(x = rnorm(n.lv), z = rnorm(n.lv),
                    g = factor(rep_len(c("a", "b", "c"), n.lv), levels = c("a", "unfit", "b", "c")))
df.lv$y <- df.lv$x + c(-3, 0, 0, 3)[as.integer(df.lv$g)] + rnorm(n.lv, 0, 0.3)
df.lv$g[1L] <- "unfit"
# each level's intercept draws, one row a level
ranef.of <- function(fit, levels) {
  ranef <- extract(fit, "ranef")$g
  matrix(ranef["(Intercept)", levels, ], length(levels))
}

missing.y <- df.lv
missing.y$y[1L] <- NA
test.lv <- missing.y[c(4L, 1L, 3L), ]
fit.lv <- stan4bart(y ~ bart(x) + (1 | g), missing.y, test = test.lv, cores = 1, verbose = -1L,
                    chains = 1, warmup = 10, iter = 20, seed = 1, bart_args = list(n.trees = 5))
ranef.test <- extract(fit.lv, "indiv.ranef", sample = "test", sample_new_levels = FALSE)
expect_equal(unname(ranef.test[c(1L, 3L), ]), unname(ranef.of(fit.lv, levels = c("a", "c"))))
expect_true(all(ranef.test[2L, ] == 0))
set.seed(5)
ranef.test.new <- extract(fit.lv, "indiv.ranef", sample = "test")
expect_equal(ranef.test.new[c(1L, 3L), ], ranef.test[c(1L, 3L), ])
expect_true(var(ranef.test.new[2L, ]) > 0)
set.seed(5)
expect_equal(unname(predict(fit.lv, test.lv, type = "indiv.ranef")), unname(ranef.test.new))

missing.z <- df.lv
missing.z$z[1L] <- NA
fit.lv <- stan4bart(y ~ bart(x) + z + (1 | g), missing.z, na.action = na.exclude, cores = 1, verbose = -1L,
                    chains = 1, warmup = 10, iter = 20, seed = 1, bart_args = list(n.trees = 5))
ranef.train <- extract(fit.lv, "indiv.ranef", sample = "train")
kept.g <- as.character(missing.z$g[-1L])
expect_equal(unname(ranef.train[-1L, ]), unname(ranef.of(fit.lv, levels = kept.g)))
expect_true(all(is.na(ranef.train[1L, ])))

# A new group's effects are L u, L the draw's stored lower factor of their
# covariance and u standard normals: the covariance L L' itself cannot be
# factored again where a slope's predictor is far from zero for its spread,
# as a time in seconds over a few seconds is.
set.seed(1)
n <- 100L
secs <- data.frame(g = sample(8L, n, replace = TRUE), x = runif(n), s = runif(n, 0, 30))
secs$y <- secs$x + rnorm(8L)[secs$g] + rnorm(8L, 0, 0.05)[secs$g] * secs$s + rnorm(n, 0, 0.5)
secs$t <- 1.7e9 + secs$s
new <- secs[1:2, ]
new$g <- 20L
new$s <- c(5, 25)
new$t <- 1.7e9 + new$s

for (column in c("s", "t")) {
  fit <- withCallingHandlers(
    stan4bart(as.formula(sprintf("y ~ bart(x) + (1 + %s | g)", column)), secs, cores = 1, verbose = -1L,
              chains = 2, warmup = 20, iter = 30, seed = 2, bart_args = list(n.trees = 5)),
    warning = function(w) if (startsWith(conditionMessage(w), "lme4 is not installed"))
      invokeRestart("muffleWarning"))
  theta <- fit$parametric[grep("^theta_L\\.", rownames(fit$parametric)), , ]
  theta <- matrix(theta, 3L)
  set.seed(5)
  effects <- predict(fit, new, type = "indiv.ranef")
  set.seed(5)
  u <- matrix(rnorm(2L * ncol(theta)), 2L)
  intercept <- theta[1L, ] * u[1L, ]
  slope <- theta[2L, ] * u[1L, ] + theta[3L, ] * u[2L, ]
  expected <- rbind(intercept + slope * new[[column]][1L], intercept + slope * new[[column]][2L])
  # in seconds since 1970 the two terms cancel to about 1e-9 of their size
  expect_equal(unname(as.matrix(effects)), expected, tolerance = if (column == "s") 1e-12 else 1e-6,
               info = column)
  set.seed(5)
  expect_equal(predict(fit, new, type = "indiv.ranef"), effects, info = column)
}
