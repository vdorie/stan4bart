# The fits behind the seeded-drift snapshot (inst/tinytest/test-reproducibility.R)
# and behind the bitwise base-against-head job on pull requests
# (benchmarks/R/bitwise-draws.R). reproducibilityValues() returns, per fit, each
# chain's BART fit at five rows, its residual standard deviation where it has
# one and its first coefficient, at the first and last sampling draws.
# reproducibilitySetup() returns the fit() and pinned() they are made with, for
# a fit recorded beside them.
reproducibilitySetup <- function() {
  source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)
  set.seed(99)
  testData <- generateFriedmanData(100, TRUE, TRUE, FALSE)
  df <- with(testData, data.frame(x, g.1, g.2, y, z))
  df$yb <- as.integer(testData$y > median(testData$y))

  fit <- function(formula, chains, warmup = 10L, ...)
    stan4bart(formula, df, verbose = -1L, chains = chains, cores = 1L, warmup = warmup, iter = warmup + 10L,
              seed = 3L, bart_args = list(n.trees = 15L), ...)
  pinned <- function(fit) {
    draws <- c(1L, dim(fit$parametric)[2L])
    rows <- intersect(c("aux.1", "beta.1"), rownames(fit$parametric))
    c(fit$bart_train[c(1L, 25L, 50L, 75L, 100L), draws, ], fit$parametric[rows, draws, ])
  }
  list(fit = fit, pinned = pinned)
}

reproducibilityValues <- function() {
  setup <- reproducibilitySetup()
  fit <- setup$fit
  pinned <- setup$pinned
  list(
    # This fit takes its range and start from lme4's fit, the default with a
    # group term, as the lasso() fit and the binary ones do, so a change there
    # shows in them. Another build of lme4, against another Eigen, can move
    # them in their last digits.
    continuous = pinned(fit(y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z + (1 + X4 | g.1) + (1 | g.2), 1L)),
    binary_thinned = pinned(fit(yb ~ bart(. - g.1 - g.2 - X4 - z - y) + X4 + z + (1 | g.1), 1L,
                                skip = c(bart = 2L, parametric = 1L))),
    binary_chains = pinned(fit(yb ~ bart(. - g.1 - g.2 - X4 - z - y) + X4 + z + (1 | g.1), 2L)),
    # The sampler's mass and step size estimates restart at warmup sweeps 50,
    # 100, 200, ... that fall below half of warmup: here at 50 and not at 100.
    long_warmup = pinned(fit(y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z, 1L, warmup = 110L)),
    # The coefficients drawn beside the parametric sampler, which the fits
    # above, under the default normal prior, do not take. The hs() fit takes
    # its range and start from a linear model: from lme4's, its last
    # trajectories enlarge a difference of 1e-12 to 1e-6.
    continuous_hs = pinned(fit(y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z + (1 | g.1), 1L, prior = hs(),
                               bart_range = "lm")),
    continuous_lasso = pinned(fit(y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z + (1 | g.1), 1L,
                                  prior = lasso())))
}
