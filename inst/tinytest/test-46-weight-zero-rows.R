# A row of weight 0 has no say in a fit through its response: whatever that
# response holds, every other row and every parameter draws the same, to the
# last bit. A fit reads it in its own fitted value alone, which the rounding of
# the BART component's residuals reaches there and nowhere else.

set.seed(46)
n <- 80L
df <- data.frame(x = rnorm(n), u = runif(n), v = runif(n), g = factor(rep_len(1:8, n)))
eta <- 0.8 * df$x + sin(3 * df$u) + rnorm(8L, 0, 0.5)[df$g]
df$y <- 5 + eta + rnorm(n, 0, 0.3)
df$yb <- as.numeric(eta + rnorm(n) > median(eta))
# a third of the rows out, spread over the levels; the others at unlike weights
# in a continuous fit and at 1 in a binary one
out <- seq_len(n) %% 3L == 0L
df$w <- ifelse(out, 0, runif(n, 0.5, 2))
df$a <- as.numeric(!out)

fixed <- quote(bart(u + v) + x)
terms <- list(none = fixed, group = bquote(.(fixed) + (1 | g)), slope = bquote(.(fixed) + (1 + x | g)))

# the fit of 'formula' with 'held' as the response of the rows of weight 0,
# under the weights in column 'weights' and the further arguments 'args'
fit_with <- function(formula, weights, held, args = list()) {
  data <- df
  data[[as.character(formula[[2L]])]][out] <- held
  call <- quote(stan4bart(formula, data, chains = 2L, cores = 1L, warmup = 15L, iter = 30L, seed = 46L,
                          verbose = -1L, bart_args = list(n.trees = 5L)))
  eval(as.call(c(as.list(call), list(weights = as.name(weights)), args)))
}
expect_same_draws <- function(fit, reference, info) {
  expect_identical(fit$parametric, reference$parametric, info = info)
  expect_identical(fit$bart_train[!out, , ], reference$bart_train[!out, , ], info = info)
  expect_equal(fit$bart_train[out, , ], reference$bart_train[out, , ], tolerance = 1e-6, info = info)
}

# The default priors take their scales from the response. Under a flat prior on
# the coefficients and a stated one on the residual standard deviation none
# does, but the units the coefficients are sampled in still do.
priors <- list(default = list(), flat = list(prior = NULL, prior_aux = quote(exponential(1, autoscale = FALSE))),
               `flat residual` = list(prior_aux = NULL),
               `the response's own range` = list(bart_range = "response"))
for (term in names(terms)) for (prior in names(priors)) {
  if (term != "group" && prior != "default") next
  formula <- eval(bquote(y ~ .(terms[[term]])))
  fit_held <- function(held) fit_with(formula, "w", held, priors[[prior]])
  reference <- fit_held(df$y[out])
  for (held in c(999, -999, 1e6))
    expect_same_draws(fit_held(held), reference, info = sprintf("continuous, %s, %s, %g", term, prior, held))
}

# The scale itself: the sd of the responses of positive weight, each counted
# once whatever its weight, as the default priors hand it to the sampler. Two
# distinct responses are enough to take it from those rows.
local({
  handed_over <- function(data) {
    captured <- NULL
    invisible(suppressMessages(trace("stan4bart_fit_chains", where = asNamespace("stan4bart"), print = FALSE,
                                     tracer = function() captured <<- get("data.stan", parent.frame()))))
    on.exit(invisible(suppressMessages(untrace("stan4bart_fit_chains", where = asNamespace("stan4bart")))))
    stan4bart(y ~ bart(u + v) + x, data, weights = w, chains = 1L, cores = 1L, warmup = 1L, iter = 2L,
              seed = 46L, verbose = -1L, bart_args = list(n.trees = 5L))
    captured
  }
  two <- df
  two$y[!out] <- rep_len(c(4, 7), sum(!out))
  for (data in list(df, two)) {
    data$y[out] <- 999
    spread <- sd(data$y[!out])
    handed <- handed_over(data)
    expect_equal(c(handed$prior_scale_for_aux), spread, tolerance = 1e-12)
    expect_equal(c(handed$prior_scale), 2.5 * spread / sd(data$x), tolerance = 1e-12)
    expect_equal(c(handed$coef_coordinate_scale), 2.5 * spread / sd(data$x), tolerance = 1e-12)
  }
})

# A binary fit takes any number there, and with no family named a response of 0
# and 1 on the other rows is binary.
for (family in list("probit", "logistic", NULL)) for (term in c("none", "group")) {
  formula <- eval(bquote(yb ~ .(terms[[term]])))
  fit_held <- function(held) fit_with(formula, "a", held, list(family = family))
  reference <- fit_held(df$yb[out])
  expect_identical(reference$family$family, "binomial")
  for (held in list(1 - df$yb[out], 0, 1, 999)) {
    fit <- fit_held(held)
    expect_identical(fit$family$link, reference$family$link)
    expect_same_draws(fit, reference, info = paste("binary", family, term, held[1L]))
  }
}
# the other rows take 0 and 1 alone
expect_error(stan4bart(replace(yb, 1L, 999) ~ bart(u + v) + x, df, weights = a, family = "probit"),
             "needs a response of 0 and 1", fixed = TRUE)

# weights other than 0 and 1 are refused; a caller who named no family is told
# how to have the continuous fit, where the response can have one
binary_weights <- "the weights of a binary fit must be 0 or 1, which keep a row or hold it out"
refusal <- function(response, ...)
  tryCatch(stan4bart(response ~ bart(u + v) + x, df, weights = 1.5 * a, ...), error = conditionMessage)
expect_identical(refusal(ifelse(out, 999, df$yb)),
                 paste0(binary_weights, "; for a continuous fit, give family = \"gaussian\""))
expect_identical(refusal(df$yb, family = "probit"), binary_weights)
expect_identical(refusal(factor(df$yb)), binary_weights)

# a bart() predictor that varies in the rows of weight 0 alone has no split
df$c <- ifelse(out, df$u, 1)
expect_error(stan4bart(y ~ bart(c) + x, df, weights = w),
             "holds one value on the rows of positive weight ('c')", fixed = TRUE)
# read on the rows kept, one before the last dropped for a missing predictor
df$x[n - 1L] <- NA
expect_error(stan4bart(y ~ bart(c) + x, df, weights = w, na.action = na.omit),
             "holds one value on the rows of positive weight ('c')", fixed = TRUE)
df$c[n] <- 2
expect_inherits(stan4bart(y ~ bart(c) + x, df, weights = w, na.action = na.omit, chains = 1L, cores = 1L,
                          warmup = 1L, iter = 2L, verbose = -1L, bart_args = list(n.trees = 5L)), "stan4bartFit")
