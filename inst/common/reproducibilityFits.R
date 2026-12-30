# The fits behind the seeded-drift snapshot (inst/tinytest/test-reproducibility.R)
# and behind the bitwise base-against-head job on pull requests
# (benchmarks/R/bitwise-draws.R). reproducibilityValues() returns, per fit, each
# chain's BART fit at five rows, its residual standard deviation where it has
# one and its first coefficient, at the first and last sampling draws.
#
# By default no fit starts from lme4's estimates, whose last digits follow the
# Eigen version lme4 was compiled with: a continuous fit takes its range and
# start from a linear model, and a binary one starts from a regression on the
# fixed effects. 'lme4 = TRUE' starts them as stan4bart() does by default. No
# value of those is recorded; the bitwise job runs them, base and head against
# one build of lme4.
reproducibilityValues <- function(lme4 = FALSE) {
  source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)
  set.seed(99)
  testData <- generateFriedmanData(100, TRUE, TRUE, FALSE)
  df <- with(testData, data.frame(x, g.1, g.2, y, z))
  df$yb <- as.integer(testData$y > median(testData$y))

  # the option a binary fit's start follows; it warns as though lme4 were absent
  old <- options(stan4bart.lme4 = lme4)
  on.exit(options(old))
  bart_range <- if (lme4) "mixed" else "lm"

  fit <- function(formula, chains, warmup = 10L, ...)
    withCallingHandlers(
      stan4bart(formula, df, verbose = -1L, chains = chains, cores = 1L, warmup = warmup, iter = warmup + 10L,
                seed = 3L, bart_args = list(n.trees = 15L), ...),
      warning = function(w)
        if (!lme4 && grepl("lme4 is not installed", conditionMessage(w), fixed = TRUE))
          invokeRestart("muffleWarning"))
  pinned <- function(fit) {
    draws <- c(1L, dim(fit$parametric)[2L])
    rows <- intersect(c("aux.1", "beta.1"), rownames(fit$parametric))
    c(fit$bart_train[c(1L, 25L, 50L, 75L, 100L), draws, ], fit$parametric[rows, draws, ])
  }

  binary <- yb ~ bart(. - g.1 - g.2 - X4 - z - y) + X4 + z + (1 | g.1)
  one_group <- y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z + (1 | g.1)
  two_groups <- y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z + (1 + X4 | g.1) + (1 | g.2)
  list(
    continuous = pinned(fit(two_groups, 1L, bart_range = bart_range)),
    binary_thinned = pinned(fit(binary, 1L, skip = c(bart = 2L, parametric = 1L))),
    binary_chains = pinned(fit(binary, 2L)),
    # The sampler's mass and step size estimates restart at warmup sweeps 50,
    # 100, 200, ... that fall below half of warmup: here at 50 and not at 100.
    long_warmup = pinned(fit(y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z, 1L, warmup = 110L)),
    # The coefficients drawn beside the parametric sampler, which the fits
    # above, under the default normal prior, do not take.
    continuous_hs = pinned(fit(one_group, 1L, prior = hs(), bart_range = bart_range)),
    continuous_lasso = pinned(fit(one_group, 1L, prior = lasso(), bart_range = bart_range)),
    binary_logit = pinned(fit(binary, 2L, family = binomial)),
    # the first fit with its group slope's predictor as written, neither
    # centered nor scaled
    continuous_as_written = pinned(fit(two_groups, 1L, prior_covariance = decov(autoscale = FALSE),
                                       bart_range = bart_range)))
}
