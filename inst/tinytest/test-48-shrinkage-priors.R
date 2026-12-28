# The shrinkage coefficient priors, hs, hs_plus, laplace, lasso and
# product_normal, through stan4bart(): each family fits every response and
# link, its latents show nowhere but in the raw rows, from which the
# coefficients are rebuilt here, and an argument that does not fit its prior is
# refused. Also what every prior on the coefficients or on sigma shares: a scale
# that is not written follows the data, and a fit shows the prior it used.
# test-17 holds the densities.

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

# an argument of each kind that differs between the coefficients, with the
# scales as written and from the data
priors <- list(
  hs = quote(hs(df = c(1, 3), global_df = 2, global_scale = 0.1, slab_df = 5, slab_scale = 1.5)),
  hs_plus = quote(hs_plus(df1 = c(1, 3), df2 = c(4, 2), global_scale = 0.1)),
  laplace = quote(laplace(c(0, 0.5), c(0.5, 20))),
  lasso = quote(lasso(3, c(0, 0.5), c(0.5, 20), autoscale = TRUE)),
  product_normal = quote(product_normal(df = c(2, 3), location = c(0, 0.5))))
fit_prior <- function(name, ...) eval(bquote(fit_call(..., prior = .(priors[[name]]))))

responses <- list(
  continuous = function(...) fit_prior(..., weights = df$w),
  probit = function(...) fit_prior(..., formula = yb ~ x1 + x2 + (1 | g) + bart(xb), family = binomial("probit")),
  logit = function(...) fit_prior(..., formula = yb ~ x1 + x2 + (1 | g) + bart(xb), family = binomial("logit")))

# The scale by coefficient that a fit's prior says it used.
used_scale <- function(prior, field = "scale") {
  adjusted <- prior[[paste0("adjusted_", field)]]
  unname(rep_len(if (is.null(adjusted)) prior[[field]] else adjusted, 2L))
}

# The coefficients of the stored rows of one fit, a coefficient by draw matrix
# for each chain, from the raw rows and the prior the fit shows.
rebuild_beta <- function(rows, prior, sigma) {
  row <- function(...) rows[paste(..., sep = "."), , ]
  z <- function(j) row("z_beta", j)
  switch(prior$dist,
    hs = , hs_plus = lapply(1:2, function(k) {
      local <- row("local", 1L, k) * sqrt(row("local", 2L, k))
      if (prior$dist == "hs_plus") local <- local * row("local", 3L, k) * sqrt(row("local", 4L, k))
      wide <- row("global", 1L) * sqrt(row("global", 2L)) * used_scale(prior, "global_scale")[k] * sigma * local
      slab <- used_scale(prior, "slab_scale")[k] * sqrt(row("caux", 1L))
      z(k) / sqrt(1 / wide^2 + 1 / slab^2)
    }),
    laplace = , lasso = lapply(1:2, function(k)
      prior$location[k] + used_scale(prior)[k] * z(k) * (if (prior$dist == "lasso") row("one_over_lambda", 1L) else 1)),
    product_normal = list(0 + used_scale(prior)[1L]^2 * z(1L) * z(2L),
                          0.5 + used_scale(prior)[2L]^3 * z(3L) * z(4L) * z(5L)))
}

latent <- "^(z_beta|global|local|caux|one_over_lambda)\\."

for (name in names(priors)) for (response in names(responses)) {
  info <- paste(name, response)
  fit <- NULL
  expect_identical(said(fit <- responses[[response]](name)), character(), info = info)

  fixef <- extract(fit, "fixef")
  expect_identical(dimnames(fixef)[[1L]], c("x1", "x2"), info = info)
  expect_true(all(is.finite(fixef)) && length(unique(fixef["x1", ])) > 1L, info = info)
  expect_false(any(grepl(latent, rownames(fit$parametric))), info = info)
  expect_false(any(grepl("local|caux|lambda", capture.output(print(summary(fit))))), info = info)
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
  expect_identical(raw$parametric[rownames(fit$parametric), , ], fit$parametric[, , ], info = info)
  expect_identical(raw$bart_train, fit$bart_train, info = info)
  sigma <- if (response == "continuous") raw$parametric["aux.1", , ] else 1
  rebuilt <- rebuild_beta(raw$parametric, raw$prior, sigma)
  for (k in 1:2)
    expect_equal(rebuilt[[k]], raw$parametric[paste0("beta.", k), , ], tolerance = 1e-10, info = info)
  expect_false(any(grepl(latent, raw$par_names$tpar)), info = info)
}

for (name in names(priors)) {
  # the constructor's defaults, with one coefficient, with none, which is the
  # model without a prior on them, and with QR
  default_fit <- function(...) eval(bquote(fit_call(..., prior = .(as.name(name))())))
  one <- default_fit(y ~ x1 + (1 | g) + bart(xb))
  expect_true(all(is.finite(extract(one, "fixef"))), info = name)
  none <- default_fit(y ~ (1 | g) + bart(xb))
  expect_identical(none$parametric, fit_call(y ~ (1 | g) + bart(xb))$parametric, info = name)
  rotated <- NULL
  expect_identical(said(rotated <- default_fit(QR = TRUE)), character(), info = name)
  expect_identical(dimnames(extract(rotated, "fixef"))[[1L]], c("x1", "x2"), info = name)

  # what a fit keeps, and what a callback is given
  plain <- default_fit()
  expect_equal(extract(default_fit(store = "trees"), "ev"), extract(plain, "ev"), tolerance = 1e-6, info = name)
  expect_identical(rownames(default_fit(keep_fits = FALSE)$kept_pars),
                   c("aux.1", "beta.1", "beta.2", "theta_L.1"), info = name)
  given <- default_fit(callback = function(draw) draw$parameters)
  expect_false(any(grepl(latent, dimnames(given$callback)[[1L]])), info = name)
  expect_identical(c(given$callback["beta.1", , ]), c(extract(plain, "fixef")["x1", ]), info = name)

  # many steps are remarked on under laplace alone, which takes a normal
  # prior's
  plain$adaptation$mean_leapfrog[] <- 63
  remarks <- said(capture.output(print(plain), print(summary(plain))))
  expect_true(all(startsWith(remarks, "The parametric sampler took many steps per draw")), info = name)
  expect_identical(length(remarks) > 0L, name == "laplace", info = name)
}

# a list made by hand, as rstanarm's constructors make it, is the same prior
expect_identical(
  fit_call(prior = list(dist = "hs", df = 1, location = 0, scale = 1, global_df = 1,
                        global_scale = 0.01, slab_df = 4, slab_scale = 2.5))$parametric,
  fit_call(prior = hs(autoscale = FALSE))$parametric)

# ---- the scale from the data ----------------------------------------------
# Two calls whose data or scales differ by a rounding draw differently after a
# few sweeps, so what is compared here is the posterior the parametric sampler
# is given and not the draws.

# the sampler's data under a call, from a chain of two draws; lme4, whose fit
# starts the chain, warns of a predictor in large units
target_of <- function(data, ..., formula = y ~ x1 + x2 + (1 | g) + bart(xb)) {
  captured <- NULL
  invisible(suppressMessages(trace("stan4bart_fit_chains", where = asNamespace("stan4bart"), print = FALSE,
                                   tracer = function() captured <<- parent.frame()$data.stan)))
  tryCatch(suppressWarnings(eval(bquote(
             stan4bart(.(formula), data, ..., cores = 1L, chains = 1L, warmup = 1L, iter = 2L, seed = 1L,
                       verbose = -1L, bart_args = list(n.trees = 3L))))),
           finally = invisible(suppressMessages(untrace("stan4bart_fit_chains", where = asNamespace("stan4bart")))))
  captured
}

# The log density's gradient at three points, by column, and its values there
# less the first. The coordinates have no units: a coefficient's is its value
# over its scale, or the prior's own normals and latents, and sigma's the log of
# its value over its scale. So the data in other units have the same gradient
# at a point, and a log density off by a constant. A point's coordinates are
# within 4 of 0, where neither the slab nor the global scale is out of play.
at_points <- function(target) {
  evaluated <- lapply(1:3, function(seed)
    .Call(stan4bart:::C_stan4bart_logdensity_grad, target,
          .Call(stan4bart:::C_stan4bart_initial_position, target, seed, 4)))
  value <- vapply(evaluated, `[[`, 0, 1L)
  list(gradient = sapply(evaluated, `[[`, 2L), value = value - value[1L])
}
expect_same_target <- function(target, other, info)
  expect_equal(at_points(target), at_points(other), tolerance = 1e-9, info = info)

# A scale that is not written, or one with autoscale = TRUE, is a multiple of
# the response's sd over the predictor's: the same prior as with the products
# written by hand.
sd_x <- c(sd(df$x1), sd(df$x2))
unit <- sd(df$y) / sd_x
default_by_hand <- 2.5 * unit
for (case in list(
  alist(normal(), normal(0, default_by_hand)),
  alist(student_t(3), student_t(3, 0, default_by_hand)),
  alist(cauchy(1), cauchy(1, default_by_hand)),
  alist(laplace(), laplace(0, default_by_hand)),
  alist(laplace(0, 1.5, autoscale = TRUE), laplace(0, 1.5 * unit)),
  alist(lasso(2, scale = c(1, 3), autoscale = TRUE), lasso(2, 0, c(1, 3) * unit)),
  # a product of df normals has the whole factor, each a root of it
  alist(product_normal(c(2, 3)), product_normal(c(2, 3), 0, unit^(1 / c(2, 3)))),
  alist(product_normal(1), product_normal(1, 0, unit)))) {
  info <- deparse(case[[1L]])
  expect_equal(eval(bquote(target_of(df, prior = .(case[[1L]])))), eval(bquote(target_of(df, prior = .(case[[2L]])))),
               tolerance = 1e-12, info = info)
}
expect_equal(fit_call()$prior$adjusted_scale, setNames(default_by_hand, c("x1", "x2")))
# with a binary response the predictors' sds alone
binary <- function(prior) eval(bquote(fit_call(yb ~ x1 + x2 + (1 | g) + bart(xb), family = binomial("logit"),
                                               prior = .(prior))))
expect_equal(c(target_of(df, formula = yb ~ x1 + x2 + (1 | g) + bart(xb), family = binomial("logit"),
                         prior = laplace())$prior_scale), 2.5 / sd_x, tolerance = 1e-12)

# hs and hs_plus are the prior on the coefficients of the predictors divided by
# their sds, whose slab alone is in units of the response
divided <- df
divided[c("x1", "x2")] <- Map(`/`, df[c("x1", "x2")], sd_x)
for (prior in alist(hs(), hs_plus())) {
  info <- deparse(prior)
  target <- eval(bquote(target_of(df, prior = .(prior))))
  expect_equal(c(target$prior_scale), 1 / sd_x, tolerance = 1e-12, info = info)
  expect_equal(target$slab_scale, 2.5 * sd(df$y), tolerance = 1e-12, info = info)
  expect_equal(target$global_prior_scale, 0.01, info = info)
  prior$slab_scale <- 2.5 * sd(df$y)
  expect_same_target(target, eval(bquote(target_of(divided, prior = .(prior)))), info)
}

# An infinite slab is none: the posterior is that of a slab too wide to matter,
# and the global scale still follows the predictors, one of small sd among them.
small <- df
small$x2 <- df$x2 * 1e-4
for (prior in alist(hs(), hs_plus())) for (family in list(gaussian(), binomial("logit"))) {
  slab <- function(slab_scale) {
    prior$slab_scale <- slab_scale
    if (is.finite(slab_scale)) prior$autoscale <- TRUE
    eval(bquote(target_of(small, prior = .(prior), family = family,
                          formula = .(if (family$family == "gaussian") y ~ x1 + x2 + (1 | g) + bart(xb)
                                      else yb ~ x1 + x2 + (1 | g) + bart(xb)))))
  }
  info <- paste(deparse(prior), family$family)
  expect_equal(slab(Inf)$slab_scale, Inf, info = info)
  expect_equal(c(slab(Inf)$prior_scale), 1 / c(sd_x[1L], sd(small$x2)), tolerance = 1e-12, info = info)
  expect_same_target(slab(Inf), slab(1e20), info)
  # one with a name or a dimension is the same
  expect_same_target(slab(Inf), slab(c(slab = Inf)), info)
  expect_same_target(slab(Inf), slab(matrix(Inf)), info)
}

# each df of hs_plus reaches the sampler, a value for each coefficient
target <- target_of(df, prior = hs_plus(c(1, 3), c(4, 2)))
expect_equal(c(target$prior_df), c(1, 3))
expect_equal(c(target$prior_df2), c(4, 2))

# So the units of the data do not matter: with the response times 10000, or a
# predictor times 1000, the posterior is the same in those units, under each
# prior, with or without QR. Under rstanarm's reading of the same call it is
# another.
in_units <- function(response = 1, x2 = 1) {
  df$y <- df$y * response
  df$x2 <- df$x2 * x2
  df
}
differs <- function(target, other)
  max(abs(at_points(target)$gradient - at_points(other)$gradient)) > 0.01
for (prior in alist(normal(), student_t(3), cauchy(), hs(), hs_plus(), laplace(), lasso(), product_normal(),
                    product_normal(3))) {
  info <- deparse(prior)
  target <- function(data, ...) eval(bquote(target_of(data, prior = .(prior), ...)))
  logit <- function(data) target(data, formula = yb ~ x1 + x2 + (1 | g) + bart(xb), family = binomial("logit"))
  own <- target(df)
  expect_same_target(target(in_units(response = 10000)), own, info)
  expect_same_target(target(in_units(x2 = 1000)), own, info)
  expect_same_target(target(in_units(10000, 1000), QR = TRUE), target(df, QR = TRUE), info)
  expect_same_target(logit(in_units(x2 = 1000)), logit(df), info)
  prior$autoscale <- FALSE
  raw <- target(df)
  expect_true(differs(target(in_units(response = 10000)), raw), info = info)
  expect_true(differs(target(in_units(x2 = 1000)), raw), info = info)
}

# The prior on sigma follows the same rule.
for (case in list(alist(exponential(), exponential(1 / sd(df$y))), alist(normal(), normal(0, sd(df$y))),
                  alist(student_t(3), student_t(3, 0, sd(df$y))), alist(cauchy(), cauchy(0, sd(df$y))))) {
  info <- deparse(case[[1L]])
  target <- function(data, prior_aux) eval(bquote(target_of(data, prior_aux = .(prior_aux))))
  own <- target(df, case[[1L]])
  expect_equal(c(own$prior_scale_for_aux), sd(df$y), tolerance = 1e-12, info = info)
  expect_same_target(target(in_units(response = 10000), case[[1L]]), own, info)
  expect_equal(target(df, case[[2L]]), own, tolerance = 1e-12, info = info)
  case[[1L]]$autoscale <- FALSE
  expect_true(differs(target(in_units(response = 10000), case[[1L]]), target(df, case[[1L]])), info = info)
}
# With autoscale = TRUE the number written takes the place of the default's, and
# the scaling stays, under every prior; hs's other scale leaves it on.
for (prior in alist(normal(0, 3, TRUE), student_t(4, 0, 3, TRUE), cauchy(0, 3, TRUE), laplace(0, 3, TRUE),
                    lasso(1, 0, 3, TRUE), product_normal(1, 0, 3, TRUE)))
  expect_equal(c(eval(bquote(target_of(df, prior = .(prior))))$prior_scale), 3 * unit, tolerance = 1e-12,
               info = deparse(prior))
expect_equal(c(target_of(df, prior = product_normal(2, 0, 3, TRUE))$prior_scale), 3 * sqrt(unit), tolerance = 1e-12)
for (prior in alist(hs(slab_scale = 3, autoscale = TRUE), hs_plus(slab_scale = 3, autoscale = TRUE),
                    hs(global_scale = 0.1), hs_plus(global_scale = 0.1))) {
  info <- deparse(prior)
  target <- eval(bquote(target_of(df, prior = .(prior))))
  expect_equal(c(target$prior_scale), 1 / sd_x, tolerance = 1e-12, info = info)
  expect_equal(target$slab_scale, (if (is.null(prior$slab_scale)) 2.5 else 3) * sd(df$y), tolerance = 1e-12,
               info = info)
  expect_equal(target$global_prior_scale, if (is.null(prior$global_scale)) 0.01 else 0.1, info = info)
}
for (prior in alist(exponential(1 / 3, TRUE), normal(0, 3, TRUE), student_t(4, 0, 3, TRUE), cauchy(0, 3, TRUE)))
  expect_equal(c(eval(bquote(target_of(df, prior_aux = .(prior))))$prior_scale_for_aux), 3 * sd(df$y),
               tolerance = 1e-12, info = deparse(prior))
# A scale or rate that is written is in the units of the data, whatever they
# are, for the coefficients and for sigma.
for (response in c(1, 10000)) {
  target <- target_of(in_units(response, 1000), prior = normal(0, 5000), prior_aux = exponential(1 / 5000))
  expect_identical(c(target$prior_scale), c(5000, 5000), info = response)
  expect_equal(c(target$prior_scale_for_aux), 5000, tolerance = 1e-15, info = response)
}
# the note on stan_args comes once a session
assign("stan_args", NULL, envir = stan4bart:::.message_env)
expect_warning(legacy <- fit_call(stan_args = list(prior = normal(), prior_aux = normal())), "deprecated")
expect_true(legacy$prior$autoscale)
expect_true(legacy$prior_aux$autoscale)

# ---- the prior a fit shows -------------------------------------------------
# of the coefficients and of sigma; a group term's is test-49's
shown <- function(fit) {
  lines <- "^prior on (coefficients|sigma)|^  [a-z_]*(scale|rate) used: "
  of_print <- grep(lines, capture.output(print(fit)), value = TRUE)
  of_summary <- grep(lines, capture.output(print(summary(fit))), value = TRUE)
  expect_identical(of_print, of_summary)
  of_print
}
number <- function(x) format(x, digits = 3L)
sd_y <- number(sd(df$y))
used <- function(x) paste0("x1 ", number(x[1L]), ", x2 ", number(x[2L]))
expect_identical(shown(fit_call()), c(
  "prior on coefficients: normal(location = 0, scale = 2.5, autoscale = TRUE)",
  paste0("  scale used: ", used(default_by_hand), " (scale * sd(y) / sd(x), sd(y) = ", sd_y, ")"),
  "prior on sigma: exponential(rate = 1, autoscale = TRUE)",
  paste0("  rate used: ", number(1 / sd(df$y)), " (rate / sd(y), sd(y) = ", sd_y, ")")))
expect_identical(shown(fit_call(prior = hs(c(1, 3)), prior_aux = exponential(2))), c(
  paste0("prior on coefficients: hs(df = c(1, 3), global_df = 1, global_scale = 0.01, slab_df = 4, ",
         "slab_scale = 2.5, autoscale = TRUE)"),
  paste0("  global_scale used: ", used(0.01 / sd_x), " (global_scale / sd(x))"),
  paste0("  slab_scale used: ", used(default_by_hand), " (slab_scale * sd(y) / sd(x), sd(y) = ", sd_y, ")"),
  "prior on sigma: exponential(rate = 2)"))
expect_identical(shown(fit_call(prior = product_normal(3), prior_aux = NULL)), c(
  "prior on coefficients: product_normal(df = 3, location = 0, scale = 1, autoscale = TRUE)",
  paste0("  scale used: ", used(unit^(1 / 3)), " (scale * (sd(y) / sd(x))^(1 / df), sd(y) = ", sd_y, ")"),
  "prior on sigma: flat"))
expect_identical(shown(fit_call(prior = normal(), QR = TRUE))[1:2], c(
  "prior on coefficients of the rotated predictors (QR): normal(location = 0, scale = 2.5, autoscale = TRUE)",
  paste0("  scale used: ", number(2.5 * sd(df$y)), " (scale * sd(y), sd(y) = ", sd_y, ")")))
expect_identical(shown(fit_call(prior = NULL, QR = TRUE))[1L],
                 "prior on coefficients of the rotated predictors (QR): flat")
expect_identical(shown(fit_call(prior_aux = student_t(3)))[3:4], c(
  "prior on sigma: half-student_t(df = 3, scale = 1, autoscale = TRUE)",
  paste0("  scale used: ", sd_y, " (scale * sd(y), sd(y) = ", sd_y, ")")))
expect_identical(shown(fit_call(prior_aux = exponential(2, autoscale = TRUE)))[3:4], c(
  "prior on sigma: exponential(rate = 2, autoscale = TRUE)",
  paste0("  rate used: ", number(2 / sd(df$y)), " (rate / sd(y), sd(y) = ", sd_y, ")")))
expect_identical(shown(fit_call(prior = hs(slab_scale = Inf)))[1:2], c(
  paste0("prior on coefficients: hs(df = 1, global_df = 1, global_scale = 0.01, slab_df = 4, slab_scale = Inf, ",
         "autoscale = TRUE)"),
  paste0("  global_scale used: ", used(0.01 / sd_x), " (global_scale / sd(x))")))
# as written
expect_identical(shown(fit_call(prior = hs_plus(2, 3, slab_scale = 1), prior_aux = cauchy(0, 2))), c(
  "prior on coefficients: hs_plus(df1 = 2, df2 = 3, global_df = 1, global_scale = 0.01, slab_df = 4, slab_scale = 1)",
  "prior on sigma: half-cauchy(scale = 2)"))

# The line on sigma says how each prior is cut off at 0, print() and summary()
# alike; the same prior on coefficients is whole
for (case in list(
  list(quote(normal(0, 1)), "half-normal(scale = 1)"),
  list(quote(normal(5, 1)), "normal(location = 5, scale = 1), cut off below 0"),
  list(quote(normal(-1, 2)), "normal(location = -1, scale = 2), cut off below 0"),
  list(quote(student_t(4, 0, 2)), "half-student_t(df = 4, scale = 2)"),
  list(quote(student_t(4, 1, 2)), "student_t(df = 4, location = 1, scale = 2), cut off below 0"),
  list(quote(cauchy(3, 2)), "cauchy(location = 3, scale = 2), cut off below 0"))) {
  lines <- shown(eval(bquote(fit_call(prior = normal(0, 1), prior_aux = .(case[[1L]])))))
  expect_identical(lines, c("prior on coefficients: normal(location = 0, scale = 1)",
                            paste0("prior on sigma: ", case[[2L]])), info = case[[2L]])
}
expect_identical(shown(fit_call(prior = NULL))[1L], "prior on coefficients: flat")
expect_identical(shown(fit_call(prior = NULL, prior_aux = NULL)),
                 c("prior on coefficients: flat", "prior on sigma: flat"))
# as is an empty list
expect_identical(shown(fit_call(prior = list(), prior_aux = list())),
                 c("prior on coefficients: flat", "prior on sigma: flat"))
# a binary response has no sigma, and a model without coefficients no prior on
# them
expect_identical(shown(binary(quote(laplace()))), c(
  "prior on coefficients: laplace(location = 0, scale = 2.5, autoscale = TRUE)",
  paste0("  scale used: ", used(2.5 / sd_x), " (scale / sd(x))")))
without <- fit_call(y ~ (1 | g) + bart(xb), prior_aux = exponential(1))
expect_identical(shown(without), "prior on sigma: exponential(rate = 1)")
# where 'prior' is an entry, which $ does not complete to 'prior_aux'
expect_true("prior" %in% names(without))
expect_null(without$prior)
# with no prior to show, no line is printed for one
neither <- fit_call(yb ~ (1 | g) + bart(xb), family = binomial("logit"))
expect_identical(shown(neither), character())
expect_false("" %in% capture.output(print(neither)))
expect_identical(sum(capture.output(print(summary(neither))) == ""),
                 sum(capture.output(print(summary(without))) == ""))
# five of many coefficients, and nothing for a fit saved before there was a record
many <- fit_call(y ~ poly(x1, 7) + bart(xb), prior = laplace(1:7 / 10))
expect_identical(shown(many)[1L],
                 paste0("prior on coefficients: laplace(location = c(0.1, 0.2, 0.3, 0.4, 0.5, ...), scale = 2.5, ",
                        "autoscale = TRUE)"))
expect_equal(length(many$prior$adjusted_scale), 7L)
many$prior$adjusted_scale[] <- 1:7
expect_true(grepl("poly(x1, 7)5 5, and 2 more (scale * sd(y) / sd(x)", shown(many)[2L], fixed = TRUE))
many[c("prior", "prior_aux")] <- NULL
expect_identical(shown(many), character())

# the response's sd is that of the rows in the likelihood
expect_equal(fit_call(weights = df$w, prior = hs())$prior$sd_y, sd(df$y[df$w > 0]))

# arguments that do not fit, one row of each kind. A list by hand meets the
# same words.
refused <- function(call, message) expect_error(eval(call), message, fixed = TRUE, info = deparse(call)[1L])
refused(quote(fit_call(prior = hs(slab_df = c(1, 2)))), "hs() needs slab_df to be one positive number")
refused(quote(fit_call(prior = hs(global_scale = NULL))), "hs() needs global_scale to be one positive number")
refused(quote(fit_call(prior = hs(df = NULL))), "hs() needs a positive df")
refused(quote(fit_call(prior = hs(global_scale = Inf))), "hs() needs a finite global_scale")
refused(quote(fit_call(prior = hs_plus(df2 = Inf))), "hs_plus() needs a finite df2")
refused(quote(fit_call(prior = hs(df = NA_real_))), "df should be positive")
refused(quote(fit_call(prior = hs_plus(global_df = 1:2))), "hs_plus() needs global_df to be one positive number")
refused(quote(fit_call(prior = hs_plus(df2 = NULL))), "hs_plus() needs a positive df2")
refused(quote(fit_call(prior = list(dist = "hs", df = 1))), "hs() needs global_df to be one positive number")
refused(quote(fit_call(prior = laplace(0, -1))), "laplace() needs a positive scale")
refused(quote(fit_call(prior = laplace(0, Inf))), "laplace() needs a finite scale; for a flat prior use prior = NULL")
refused(quote(fit_call(prior = normal(0, c(1, Inf)))),
        "normal() needs a finite scale; for a flat prior use prior = NULL")
refused(quote(fit_call(prior = student_t(3, Inf))), "student_t() needs a finite location")
refused(quote(fit_call(prior_aux = cauchy(0, Inf))),
        "cauchy() needs a finite scale; for a flat prior use prior_aux = NULL")
refused(quote(fit_call(prior_aux = student_t(Inf))), "student_t() needs a finite df")
refused(quote(fit_call(prior_aux = exponential(Inf))), "exponential() needs a finite rate")
refused(quote(fit_call(prior_aux = exponential(c(rate = Inf)))), "exponential() needs a finite rate")
refused(quote(fit_call(prior = laplace("0"))), "laplace() needs a numeric location")
refused(quote(fit_call(prior = laplace(Inf))), "laplace() needs a finite location")
refused(quote(fit_call(prior = product_normal(Inf))), "product_normal() needs a finite df")
refused(quote(fit_call(prior = lasso(df = -1))), "lasso() needs df to be one positive number")
refused(quote(fit_call(prior = lasso(df = 1:2))), "lasso() needs df to be one positive number")
refused(quote(fit_call(prior = lasso(scale = c(1, 0)))), "lasso() needs a positive scale")
refused(quote(fit_call(prior = product_normal(df = 2.5))), "product_normal() needs whole-number df of at least 1")
refused(quote(fit_call(prior_aux = exponential(c(1, 2)))), "rate should be one number")
refused(quote(fit_call(prior = product_normal(autoscale = NA))), "autoscale should be TRUE or FALSE")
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

# Under laplace()'s default scale, far wider than the posterior, successive
# draws of every coefficient are nearly independent, as under normal(). With the
# prior written as a normal whose variance is drawn beside the coefficient, a
# chain whose variance fell low could keep the coefficient's sign for hundreds of
# draws, and the worst coefficient's lag-one correlation was 0.38 to 0.61 over 12
# seeds, against 0.09 at most. The forest is fixed, so that only the prior is in play.
local({
  set.seed(48)
  n <- 1000L
  X <- matrix(rnorm(n * 10L), n, dimnames = list(NULL, paste0("x", 1:10)))
  data <- data.frame(X, z = runif(n), g = gl(20L, 1L, n))
  data$y <- 1 + data$x1 + 0.5 * data$x2 + rnorm(20L, 0, 0.4)[data$g] + rnorm(n)
  fit <- stan4bart(y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10 + (1 | g) + bart(z), data,
                   offset = rep(1, n), offset_type = "bart", prior = laplace(), chains = 4L, cores = 1L,
                   warmup = 500L, iter = 1000L, seed = 1L, verbose = -1L, bart_args = list(n.trees = 1L))
  draws <- extract(fit, "fixef", combine_chains = FALSE)
  lag_one <- rowMeans(apply(draws, c(1L, 3L), function(x) cor(x[-1L], x[-length(x)])))
  expect_true(max(lag_one) < 0.2, info = sprintf("worst lag-one correlation %.2f", max(lag_one)))
})
