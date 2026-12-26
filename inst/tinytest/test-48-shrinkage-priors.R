# The shrinkage coefficient priors, hs, hs_plus, laplace, lasso and
# product_normal, through stan4bart(): each family fits every response and
# link, its latents show nowhere but in the raw rows, from which the
# coefficients are rebuilt here, and an argument that does not fit its prior is
# refused. test-17 holds the densities.

set.seed(48)
n <- 60L
df <- data.frame(x1 = rnorm(n), x2 = rnorm(n), xb = runif(n), g = gl(6L, 1L, n))
df$y <- 1 + df$x1 + sin(6 * df$xb) + rnorm(6L, 0, 0.5)[df$g] + rnorm(n, 0, 0.5)
df$yb <- as.integer(df$y > median(df$y))
df$w <- rep_len(c(1, 2, 0, 0.5), n)

fit_call <- function(formula = y ~ x1 + x2 + (1 | g) + bart(xb), ..., cores = 1L, verbose = -1L)
  stan4bart(formula, df, ..., cores = cores, chains = 2L, warmup = 10L, iter = 20L, seed = 1L,
            verbose = verbose, bart_args = list(n.trees = 3L, keepTrees = TRUE))

# the warnings and messages of an expression, but the one of a missing lme4
said <- function(expr) {
  words <- character()
  keep <- function(restart) function(condition) {
    if (!startsWith(conditionMessage(condition), "lme4 is not installed"))
      words <<- c(words, conditionMessage(condition))
    invokeRestart(restart)
  }
  withCallingHandlers(expr, warning = keep("muffleWarning"), message = keep("muffleMessage"))
  words
}

# an argument of each kind that differs between the coefficients
priors <- list(
  hs = quote(hs(df = c(1, 3), global_df = 2, global_scale = 0.1, slab_df = 5, slab_scale = 1.5)),
  hs_plus = quote(hs_plus(df1 = c(1, 3), df2 = c(4, 2), global_scale = 0.1, slab_scale = 1.5)),
  laplace = quote(laplace(c(0, 0.5), c(0.5, 20))),
  lasso = quote(lasso(3, c(0, 0.5), c(0.5, 20))),
  product_normal = quote(product_normal(df = c(2, 3), location = c(0, 0.5), scale = c(0.8, 1.2))))
fit_prior <- function(name, ...) eval(bquote(fit_call(..., prior = .(priors[[name]]))))

responses <- list(
  continuous = function(...) fit_prior(..., weights = df$w),
  probit = function(...) fit_prior(..., formula = yb ~ x1 + x2 + (1 | g) + bart(xb), family = binomial("probit")),
  logit = function(...) fit_prior(..., formula = yb ~ x1 + x2 + (1 | g) + bart(xb), family = binomial("logit")))

# The coefficients of the stored rows of one fit, a coefficient by draw matrix
# for each chain, from the raw rows and the prior's own arguments.
rebuild_beta <- function(rows, prior, sigma) {
  row <- function(...) rows[paste(..., sep = "."), , ]
  z <- function(j) row("z_beta", j)
  switch(prior$dist,
    hs = , hs_plus = lapply(1:2, function(k) {
      local <- row("local", 1L, k) * sqrt(row("local", 2L, k))
      if (prior$dist == "hs_plus") local <- local * row("local", 3L, k) * sqrt(row("local", 4L, k))
      wide <- row("global", 1L) * sqrt(row("global", 2L)) * prior$global_scale * sigma * local
      slab <- prior$slab_scale * sqrt(row("caux", 1L))
      z(k) / sqrt(1 / wide^2 + 1 / slab^2)
    }),
    laplace = , lasso = lapply(1:2, function(k)
      prior$location[k] + prior$scale[k] * sqrt(2 * row("mix", 1L, k)) * z(k) *
        (if (prior$dist == "lasso") row("one_over_lambda", 1L) else 1)),
    product_normal = list(0 + 0.8^2 * z(1L) * z(2L), 0.5 + 1.2^3 * z(3L) * z(4L) * z(5L)))
}

latent <- "^(z_beta|global|local|caux|mix|one_over_lambda)\\."

for (name in names(priors)) for (response in names(responses)) {
  info <- paste(name, response)
  fit <- NULL
  expect_identical(said(fit <- responses[[response]](name)), character(), info = info)

  fixef <- extract(fit, "fixef")
  expect_identical(dimnames(fixef)[[1L]], c("x1", "x2"), info = info)
  expect_true(all(is.finite(fixef)) && length(unique(fixef["x1", ])) > 1L, info = info)
  expect_false(any(grepl(latent, rownames(fit$stan))), info = info)
  expect_false(any(grepl("local|caux|mix\\.|lambda", capture.output(print(summary(fit))))), info = info)
  expect_identical(fit$prior$dist, name, info = info)

  new_rows <- data.frame(x1 = c(-1, 1), x2 = 0, xb = 0.5, g = factor(1:2, levels = levels(df$g)))
  predicted <- predict(fit, new_rows)
  expect_true(all(is.finite(predicted)) && nrow(predicted) == 2L, info = info)
  saved <- tempfile(fileext = ".rds")
  saveRDS(fit, saved)
  expect_identical(predict(readRDS(saved), new_rows), predicted, info = info)
  unlink(saved)

  # the option adds the raw rows and moves no draw, nor do two threads
  op <- options(stan4bart.save_raw_parameters = TRUE)
  raw <- responses[[response]](name, cores = 2L)
  options(op)
  expect_identical(raw$stan[rownames(fit$stan), , ], fit$stan[, , ], info = info)
  expect_identical(raw$bart_train, fit$bart_train, info = info)
  sigma <- if (response == "continuous") raw$stan["aux.1", , ] else 1
  rebuilt <- rebuild_beta(raw$stan, raw$prior, sigma)
  for (k in 1:2)
    expect_equal(rebuilt[[k]], raw$stan[paste0("beta.", k), , ], tolerance = 1e-10, info = info)
  expect_false(any(grepl(latent, raw$par_names$tpar)), info = info)
}

for (name in names(priors)) {
  # the constructor's defaults, with one coefficient, with none, which is the
  # model without a prior on them, and with QR
  default_fit <- function(...) eval(bquote(fit_call(..., prior = .(as.name(name))())))
  one <- default_fit(y ~ x1 + (1 | g) + bart(xb))
  expect_true(all(is.finite(extract(one, "fixef"))), info = name)
  none <- default_fit(y ~ (1 | g) + bart(xb))
  expect_identical(none$stan, fit_call(y ~ (1 | g) + bart(xb))$stan, info = name)
  rotated <- NULL
  expect_identical(said(rotated <- default_fit(QR = TRUE)), character(), info = name)
  expect_identical(dimnames(extract(rotated, "fixef"))[[1L]], c("x1", "x2"), info = name)

  # what a fit keeps, and what a callback is given
  plain <- default_fit()
  expect_equal(extract(default_fit(store = "trees"), "ev"), extract(plain, "ev"), tolerance = 1e-6, info = name)
  expect_identical(rownames(default_fit(keep_fits = FALSE)$variance_pars), c("aux.1", "theta_L.1"), info = name)
  given <- default_fit(callback = function(draw) draw$parameters)
  expect_false(any(grepl(latent, dimnames(given$callback)[[1L]])), info = name)
  expect_identical(c(given$callback["beta.1", , ]), c(extract(plain, "fixef")["x1", ]), info = name)

  # many steps are not remarked on
  plain$adaptation$mean_leapfrog[] <- 63
  expect_identical(said(capture.output(print(plain), print(summary(plain)))), character(), info = name)
}

# a list made by hand, as rstanarm's constructors make it, is the same prior
expect_identical(
  fit_call(prior = list(dist = "hs", df = 1, location = 0, scale = 1, global_df = 1,
                        global_scale = 0.01, slab_df = 4, slab_scale = 2.5))$stan,
  fit_call(prior = hs())$stan)

# autoscale puts the scale in units of the response per unit of each predictor
by_hand <- sd(df$y) * 1.5 / c(sd(df$x1), sd(df$x2))
expect_equal(fit_call(prior = laplace(0, 1.5, autoscale = TRUE))$stan, fit_call(prior = laplace(0, by_hand))$stan,
             tolerance = 1e-10)
expect_equal(fit_call(prior = lasso(1, 0, 1.5, autoscale = TRUE))$stan, fit_call(prior = lasso(1, 0, by_hand))$stan,
             tolerance = 1e-10)

# arguments that do not fit, one row of each kind. A list by hand meets the
# same words.
refused <- function(call, message) expect_error(eval(call), message, fixed = TRUE, info = deparse(call)[1L])
refused(quote(fit_call(prior = hs(slab_df = c(1, 2)))), "hs() needs slab_df to be one positive number")
refused(quote(fit_call(prior = hs(global_scale = NULL))), "hs() needs global_scale to be one positive number")
refused(quote(fit_call(prior = hs(df = NULL))), "hs() needs a positive df")
refused(quote(fit_call(prior = hs(slab_scale = Inf))), "hs() needs a finite slab_scale")
refused(quote(fit_call(prior = hs(df = NA_real_))), "df should be positive")
refused(quote(fit_call(prior = hs_plus(global_df = 1:2))), "hs_plus() needs global_df to be one positive number")
refused(quote(fit_call(prior = hs_plus(df2 = NULL))), "hs_plus() needs a positive df2")
refused(quote(fit_call(prior = list(dist = "hs", df = 1))), "hs() needs global_df to be one positive number")
refused(quote(fit_call(prior = laplace(0, -1))), "laplace() needs a positive scale")
refused(quote(fit_call(prior = laplace(0, Inf))), "laplace() needs a finite scale")
refused(quote(fit_call(prior = laplace("0"))), "laplace() needs a numeric location")
refused(quote(fit_call(prior = laplace(Inf))), "laplace() needs a finite location")
refused(quote(fit_call(prior = product_normal(Inf))), "product_normal() needs a finite df")
refused(quote(fit_call(prior = lasso(df = -1))), "lasso() needs df to be one positive number")
refused(quote(fit_call(prior = lasso(df = 1:2))), "lasso() needs df to be one positive number")
refused(quote(fit_call(prior = lasso(scale = c(1, 0)))), "lasso() needs a positive scale")
refused(quote(fit_call(prior = product_normal(df = 1))), "product_normal() needs whole-number df of at least 2")
refused(quote(fit_call(prior = product_normal(df = 2.5))), "product_normal() needs whole-number df of at least 2")
# before the data are read
refused(quote(stan4bart(y ~ x1 + bart(xb), df, iter = 0, prior = laplace(0, -1))), "laplace() needs a positive scale")

# a number of values that is not the number of coefficients, for any prior
refused(quote(fit_call(prior = hs(df = 1:3))), "hs() has 3 values of df for 2 coefficients; give 1 or 2")
refused(quote(fit_call(prior = hs_plus(df1 = 1:3))), "hs_plus() has 3 values of df1 for 2 coefficients; give 1 or 2")
refused(quote(fit_call(prior = hs_plus(df2 = 1:3))), "hs_plus() has 3 values of df2 for 2 coefficients; give 1 or 2")
refused(quote(fit_call(y ~ x1 + (1 | g) + bart(xb), prior = laplace(0, 1:2))),
        "laplace() has 2 values of scale for 1 coefficient; give 1")
refused(quote(fit_call(prior = normal(1:3))), "normal() has 3 values of location for 2 coefficients; give 1 or 2")
refused(quote(fit_call(prior = cauchy(0, 1:3))), "cauchy() has 3 values of scale for 2 coefficients; give 1 or 2")
