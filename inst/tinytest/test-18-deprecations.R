# stan4bart WALNUTS-era control-arg deprecations

# The NUTS-specific stan_args controls are accepted-but-ignored with a one-time
# deprecation warning rather than silently doing nothing.

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(60, TRUE, FALSE, FALSE)
rm(generateFriedmanData)

df <- with(testData, data.frame(x, g.1, g.2, y))
rm(testData)

# The silence asserted below is of the deprecated arguments. The model has
# random terms, so where lme4 is not installed the fit warns of that: that one
# warning is muffled, and no other.
fit_call <- function(...) {
  withCallingHandlers(
    stan4bart(y ~ bart(. - g.1 - g.2 - X4) + X4 + (1 + X4 | g.1) + (1 | g.2), df,
              cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
              bart_args = list(n.trees = 3), ...),
    warning = function(w)
      if (startsWith(conditionMessage(w), "lme4 is not installed")) invokeRestart("muffleWarning"))
}

# the coefficient priors that have been there all along
local({
  expect_inherits(fit_call(prior = normal()), "stan4bartFit")
  expect_inherits(fit_call(prior = student_t()), "stan4bartFit")
  expect_inherits(fit_call(prior = cauchy()), "stan4bartFit")
})

# NUTS control args are accepted with a deprecation warning, not ignored silently
local({
  expect_warning(
    fit_call(stan_args = list(adapt_gamma = 0.9)),
    "'adapt_gamma' is ignored by the gradient-based sampler and is deprecated"
  )
  expect_warning(
    fit_call(stan_args = list(max_treedepth = 12, stepsize = 0.05)),
    "'max_treedepth' is ignored.*'stepsize' is ignored"
  )
})

# loop-level and init_r args do not warn
local({
  expect_silent(fit_call(init_r = 1.5))
})

# adapt_delta is a live WALNUTS control, not a deprecated no-op
local({
  # validated to the open interval (0, 1)
  expect_error(fit_call(adapt_delta = 0),   "adapt_delta")
  expect_error(fit_call(adapt_delta = 1),   "adapt_delta")
  expect_error(fit_call(adapt_delta = 1.5), "adapt_delta")

  # a live control no longer warns
  expect_silent(fit_call(adapt_delta = 0.9))

  # the value reaches the sampler: different acceptance-rate targets tune a
  # different frozen step size and move the draws, while an explicit default
  # matches an unset fit bit for bit (the mapped WarmupConfig target is 0.8
  # in both).
  seeded <- function(...) fit_call(seed = 12345L, ...)
  fit_lo      <- seeded(adapt_delta = 0.6)
  fit_hi      <- seeded(adapt_delta = 0.95)
  fit_unset   <- seeded()
  fit_default <- seeded(adapt_delta = 0.8)

  expect_false(isTRUE(all.equal(fit_lo$adaptation$step_size,
                                fit_hi$adaptation$step_size)))
  expect_false(isTRUE(all.equal(fit_lo$parametric, fit_hi$parametric)))
  expect_identical(fit_default$adaptation$step_size, fit_unset$adaptation$step_size)
  expect_identical(fit_default$parametric, fit_unset$parametric)
})

# a fit with no deprecated args produces no warning
local({
  expect_silent(fit_call())
})
