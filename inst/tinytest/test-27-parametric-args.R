# The parametric part's arguments (prior, prior_aux, prior_covariance, QR,
# adapt_delta, max_energy_error, init_r) and the deprecated stan_args that routes to them.

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(60, TRUE, FALSE, FALSE)
rm(generateFriedmanData)

df <- with(testData, data.frame(x, g.1, g.2, y))
rm(testData)

fit_call <- function(...) {
  withCallingHandlers(
    stan4bart(y ~ bart(. - g.1 - g.2 - X4 - X5) + X4 + X5 + (1 + X4 | g.1) + (1 | g.2), df,
              cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6, seed = 7L,
              bart_args = list(n.trees = 3), ...),
    warning = function(w)
      if (startsWith(conditionMessage(w), "lme4 is not installed")) invokeRestart("muffleWarning"))
}
# the fit and the warnings it raised
catch <- function(expr) {
  msgs <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    msgs <<- c(msgs, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = msgs)
}
reset_session <- function() assign("stan_args", NULL, envir = stan4bart:::.message_env)

# the new formals follow the old ones, so no positional call changes
local({
  nms <- names(formals(stan4bart))
  expect_identical(tail(nms, 8L),
                   c("bart_range", "prior", "prior_aux", "prior_covariance", "QR",
                     "adapt_delta", "max_energy_error", "init_r"))
  expect_identical(nms[match("bart_range", nms) - 1L], "bart_args")
  expect_true("stan_args" %in% nms)
})

# a prior constructor resolves inside its argument with nothing attached; a
# caller's own value of another constructor's name is untouched
local({
  expect_false("normal" %in% getNamespaceExports("stan4bart"))
  expect_inherits(fit_call(prior = normal(0, 1)), "stan4bartFit")
  expect_inherits(fit_call(prior = student_t(3, 0, 1), prior_aux = cauchy(0, 2),
                           prior_covariance = decov(2, 1, 1, 1)), "stan4bartFit")
  # a caller's value named for a constructor that is not called is its own
  wrapper <- function(p, ...)
    withCallingHandlers(
      stan4bart(y ~ bart(. - g.1 - g.2 - X4 - X5) + X4 + X5 + (1 | g.2), df,
                cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
                bart_args = list(n.trees = 3), prior = p, ...),
      warning = function(w)
        if (startsWith(conditionMessage(w), "lme4 is not installed")) invokeRestart("muffleWarning"))
  # a prior held in a variable, as a wrapper passes it on
  expect_inherits(wrapper(stan4bart:::normal(0, 1)), "stan4bartFit")
  own_value <- function() {
    hs <- 5
    withCallingHandlers(
      stan4bart(y ~ bart(. - g.1 - g.2 - X4 - X5) + X4 + X5 + (1 | g.2), df,
                cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
                bart_args = list(n.trees = 3), prior = normal(0, scale = hs)),
      warning = function(w)
        if (startsWith(conditionMessage(w), "lme4 is not installed")) invokeRestart("muffleWarning"))
  }
  expect_inherits(own_value(), "stan4bartFit")
  # an argument resolves its own set: exponential is no coefficient prior
  expect_error(fit_call(prior = exponential()), "product_normal() or NULL; exponential() was given", fixed = TRUE)
})

# a wrapper forwarding its dots: the prior arguments are read where the
# wrapper's caller wrote them, with the constructors bound, so a local of that
# caller is found, and the plain arguments are values, so are its locals, one
# named for a function included; the fit is the one the literals fit
local({
  wrap1 <- function(...) fit_call(...)
  wrap2 <- function(...) wrap1(...)
  literal <- fit_call(prior = normal(0, 1.5), prior_aux = exponential(rate = 2),
                      prior_covariance = decov(2, 1, 1, 1), QR = TRUE,
                      adapt_delta = 0.9, max_energy_error = 0.2, init_r = 1)
  expect_false(identical(literal$parametric, fit_call()$parametric))
  with_locals <- function(call_it) {
    s <- 1.5; rate <- 2; reg <- 2; ad <- 0.9; me <- 0.2; ir <- 1
    qr <- TRUE
    call_it(prior = normal(0, s), prior_aux = exponential(rate = rate),
            prior_covariance = decov(reg, 1, 1, 1), QR = qr,
            adapt_delta = ad, max_energy_error = me, init_r = ir)
  }
  for (layers in list(fit_call, wrap1, wrap2))
    expect_identical(with_locals(layers)$parametric, literal$parametric)
  # a prior held in a local of the caller, by name
  literal_prior <- fit_call(prior = normal(0, 1.5))
  with_named <- function(call_it) {
    p <- stan4bart:::normal(0, 1.5)
    call_it(prior = p)
  }
  for (layers in list(fit_call, wrap2))
    expect_identical(with_named(layers)$parametric, literal_prior$parametric)
  # stan_args forwarded the same way
  with_stan_args <- function(call_it) {
    s <- 1.5
    call_it(stan_args = list(prior = normal(0, s)))
  }
  for (layers in list(fit_call, wrap2)) {
    reset_session()
    seen <- catch(with_stan_args(layers))
    expect_identical(seen$value$parametric, literal_prior$parametric)
  }
})

# the defaults are the ones stan_args took: naming them is the same fit
local({
  fit_unset <- fit_call()
  fit_named <- fit_call(prior = normal(0, 2.5, autoscale = TRUE),
                        prior_aux = exponential(autoscale = TRUE),
                        prior_covariance = decov(1, 1, 1, 1), QR = FALSE,
                        adapt_delta = 0.8, max_energy_error = 1, init_r = 2)
  expect_identical(fit_named$parametric, fit_unset$parametric)
  expect_identical(fit_named$bart_train, fit_unset$bart_train)
  expect_identical(fit_call(prior = normal(), prior_aux = exponential())$parametric, fit_unset$parametric)
  expect_identical(fit_call(prior_aux = exponential(1, autoscale = TRUE))$parametric, fit_unset$parametric)
})

# max_energy_error reaches the sampler, through a wrapper and update() as well,
# and where the offset leaves BART alone, with sigma or, in a binary fit, with
# nothing for the parametric sampler to draw; 1, whole or not, is the default.
# The fits are long enough that a step passes a bound of 0.05 on any platform.
local({
  df$yb <- as.integer(df$y > median(df$y))
  own_fit <- function(formula, ...)
    stan4bart(formula, df, cores = 1, verbose = -1L, chains = 1, warmup = 50, iter = 100, seed = 7L,
              bart_args = list(n.trees = 3), ...)
  mixed <- function(...) own_fit(y ~ bart(X1 + X2) + X4 + X5, ...)
  wrap <- function(...) mixed(...)
  no_effects <- function(formula, ...)
    own_fit(formula, offset = rep(0, nrow(df)), offset_type = "parametric", ...)
  bart_only <- function(...) no_effects(y ~ bart(X1 + X2) + X4, ...)
  for (call_it in list(mixed, wrap, bart_only)) {
    unset <- call_it()
    expect_identical(call_it(max_energy_error = 1L)$parametric, unset$parametric)
    expect_false(identical(call_it(max_energy_error = 0.05)$parametric, unset$parametric))
  }
  binary <- yb ~ bart(X1 + X2) + X4
  expect_identical(no_effects(binary, max_energy_error = 0.05)$bart_train, no_effects(binary)$bart_train)

  fit <- stan4bart(y ~ bart(X1 + X2) + X4 + X5, df, cores = 1, verbose = -1L, chains = 1, warmup = 50, iter = 100,
                   seed = 7L, bart_args = list(n.trees = 3))
  low <- update(fit, max_energy_error = 0.05)
  expect_identical(low$call$max_energy_error, 0.05)
  expect_identical(low$parametric, mixed(max_energy_error = 0.05)$parametric)
  # a later update() keeps it
  expect_identical(update(low, seed = 8L)$parametric,
                   update(fit, seed = 8L, max_energy_error = 0.05)$parametric)
  # never one of stan_args'
  expect_error(fit_call(stan_args = list(max_energy_error = 1)), "unrecognized name: 'max_energy_error'")
})

# The bound holds in warmup and in sampling, in every chain: asked for alone,
# each phase moves each chain's draws. The group term has the sampler rebuilt
# after each move of its sd, which must keep the bound.
local({
  set.seed(1)
  g <- rep(1:5, 20)
  x <- rnorm(100)
  z <- runif(100)
  d <- data.frame(y = x + rnorm(5)[g] + z + rnorm(100), x, z, g)
  fit <- function(bound, ...)
    stan4bart(y ~ bart(z) + x + (1 | g), d, cores = 1, chains = 2, iter = 60, verbose = -1, seed = 7,
              bart_args = list(n.trees = 3), max_energy_error = bound, ...)
  phases <- list(warmup = function(bound) fit(bound, warmup = 50, save_warmup = TRUE)$warmup$parametric,
                 sampling = function(bound) fit(bound, warmup = 0)$parametric)
  for (phase in names(phases)) {
    default <- phases[[phase]](1)
    low <- phases[[phase]](0.05)
    for (chain in 1:2)
      expect_false(identical(low[, , chain], default[, , chain]), info = paste0(phase, ", chain ", chain))
  }
})

# The sampler's three numbers are checked alike, as arguments and in stan_args:
# a whole number is read as the number it is, NULL is the default, and what is
# not one number in range stops with a sentence that says what is.
local({
  parametric <- function(...) fit_call(...)$parametric
  unset <- parametric()
  expect_identical(parametric(init_r = 2L), unset)
  expect_identical(parametric(adapt_delta = NULL, max_energy_error = NULL, init_r = NULL), unset)
  for (r in 0:1) {
    whole <- parametric(init_r = r)
    expect_identical(whole, parametric(init_r = as.double(r)), info = r)
    expect_false(identical(whole, unset), info = r)
  }
  expect_identical(suppressWarnings(parametric(stan_args = list(init_r = 1L))), parametric(init_r = 1))

  must_be <- c(adapt_delta = "a number above 0 and below 1", max_energy_error = "a positive, finite number",
               init_r = "a finite number, 0 or more")
  never <- list(-1, Inf, -Inf, NaN, NA, NA_real_, "a", "0.5", TRUE, c(0.9, 0.5), numeric(0), list(0.5), factor(1))
  out_of_range <- list(adapt_delta = list(0, 1, 1L, 1.5), max_energy_error = list(0, 0L), init_r = list(-1L))
  for (name in names(must_be)) for (bad in c(never, out_of_range[[name]])) {
    message <- paste0("'", name, "' must be ", must_be[[name]])
    given <- structure(list(bad), names = name)
    expect_error(do.call(fit_call, given), message, fixed = TRUE, info = deparse(bad))
    if (name != "max_energy_error")
      expect_error(suppressWarnings(fit_call(stan_args = given)), message, fixed = TRUE, info = deparse(bad))
  }
})

# QR, as rstanarm has it, and the flat prior a NULL names
local({
  expect_inherits(fit_call(QR = TRUE), "stan4bartFit")
  expect_inherits(fit_call(prior = NULL), "stan4bartFit")
  expect_inherits(fit_call(prior_aux = NULL), "stan4bartFit")
  # the covariance prior has no flat spelling
  expect_error(fit_call(prior_covariance = NULL), "'prior_covariance' can't be NULL")
})

# the covariance prior is decov(); a prior of another kind is refused by name,
# from the package's constructors, rstanarm's, a list and the legacy route
local({
  msg <- function(what) paste0("'prior_covariance' must be decov(), the prior of the random effects' covariance; ",
                               what, " was given")
  expect_error(fit_call(prior_covariance = student_t(0.5)), msg("student_t()"), fixed = TRUE)
  expect_error(fit_call(prior_covariance = student_t(3)), msg("student_t()"), fixed = TRUE)
  expect_error(fit_call(prior_covariance = cauchy()), msg("cauchy()"), fixed = TRUE)
  expect_error(fit_call(prior_covariance = normal(0, 1)), msg("normal()"), fixed = TRUE)
  expect_error(fit_call(prior_covariance = stan4bart:::lkj(1)), msg("lkj()"), fixed = TRUE)
  expect_error(fit_call(prior_covariance = exponential()), msg("exponential()"), fixed = TRUE)
  expect_error(fit_call(prior_covariance = 1), msg("a value that is not a prior"), fixed = TRUE)
  expect_error(fit_call(prior_covariance = list(dist = "other")), msg("a 'other' prior"), fixed = TRUE)
  expect_error(fit_call(stan_args = list(prior_covariance = stan4bart:::student_t(0.5))),
               msg("student_t()"), fixed = TRUE)
  if (requireNamespace("rstanarm", quietly = TRUE)) {
    expect_error(fit_call(prior_covariance = rstanarm::student_t(0.5)), msg("student_t()"), fixed = TRUE)
    expect_error(fit_call(prior_covariance = rstanarm::cauchy()), msg("cauchy()"), fixed = TRUE)
    expect_inherits(fit_call(prior_covariance = rstanarm::decov(2, 2)), "stan4bartFit")
  }
})

# a predictor named 'b' is taken like any other name
local({
  db <- df
  db$b <- db$X1
  fit_b <- withCallingHandlers(
    stan4bart(y ~ bart(b + X2 + X3) + X4 + X5 + (1 | g.2), db, cores = 1, verbose = -1L, chains = 1,
              warmup = 3, iter = 6, seed = 7L, bart_args = list(n.trees = 3)),
    warning = function(w)
      if (startsWith(conditionMessage(w), "lme4 is not installed")) invokeRestart("muffleWarning"))
  expect_inherits(fit_b, "stan4bartFit")
  expect_identical(dimnames(fit_b$bart_varcount)$predictor, c("b", "X2", "X3"))
  expect_identical(dim(extract(fit_b, "ev")), c(60L, 3L))
})

# each stan_args entry routes to its argument, and the fit is the same one
local({
  routes <- list(
    prior = list(prior = stan4bart:::student_t(4, 0, 1)),
    prior_aux = list(prior_aux = stan4bart:::normal(0, 3)),
    prior_covariance = list(prior_covariance = stan4bart:::decov(2, 1, 1, 1)),
    QR = list(QR = TRUE),
    adapt_delta = list(adapt_delta = 0.9),
    init_r = list(init_r = 1))
  for (name in names(routes)) {
    reset_session()
    seen <- catch(do.call(fit_call, list(stan_args = routes[[name]])))
    old <- seen$value
    expect_identical(length(seen$warnings), 1L, info = name)
    expect_true(grepl(paste0("'stan_args' is deprecated.*'", name, "'"), seen$warnings), info = name)
    new <- do.call(fit_call, routes[[name]])
    expect_identical(old$parametric, new$parametric, info = name)
    expect_identical(old$bart_train, new$bart_train, info = name)
  }

  # one warning a session, naming every home the call used
  reset_session()
  expect_warning(
    fit_call(stan_args = list(prior = stan4bart:::normal(0, 1), QR = TRUE)),
    "'prior', 'QR'")
  expect_silent(fit_call(stan_args = list(QR = TRUE)))

  # a legacy constructor needs nothing attached, as 0.0-13 did not manage
  reset_session()
  expect_warning(fit_call(stan_args = list(prior = normal(0, 1))), "deprecated")

  # NULL stan_args and an empty list are silent
  expect_silent(fit_call(stan_args = NULL))
  expect_silent(fit_call(stan_args = list()))
})

# a thing named in both places is an error
local({
  expect_error(fit_call(QR = TRUE, stan_args = list(QR = TRUE)),
               "'QR' is given both as an argument of stan4bart\\(\\) and in stan_args")
  expect_error(fit_call(adapt_delta = 0.9, stan_args = list(adapt_delta = 0.9, init_r = 1)),
               "'adapt_delta' is given both")
  expect_error(fit_call(prior = normal(), stan_args = list(prior = stan4bart:::normal())),
               "'prior' is given both")
})

# a bart_args entry without a name gives no argument and is refused, not dropped
local({
  bart_call <- function(bart_args)
    stan4bart(y ~ bart(. - g.1 - g.2 - X4 - X5) + X4 + X5 + (1 + X4 | g.1) + (1 | g.2), df,
              cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6, seed = 7L,
              bart_args = bart_args)
  expect_error(bart_call(list(5)),
               "every element of 'bart_args' must be named", fixed = TRUE)
  expect_error(bart_call(list(n.trees = 5, 5)),
               "every element of 'bart_args' must be named", fixed = TRUE)
})

# unknown names are refused, naming the accepted ones; the two that never
# shipped are not accepted
local({
  expect_error(fit_call(stan_args = list(adapt_deta = 0.9)),
               "unrecognized name: 'adapt_deta'.*'prior', 'prior_aux'.*'adapt_delta'")
  expect_error(fit_call(stan_args = list(ridge_move = FALSE)), "unrecognized name: 'ridge_move'")
  expect_error(fit_call(stan_args = list(save_raw_parameters = TRUE)),
               "unrecognized name: 'save_raw_parameters'")
  expect_error(fit_call(stan_args = list(a = 1, b = 2)), "unrecognized names: 'a', 'b'")
  # the message says of each group what is true of it: six are arguments now,
  # ten are ignored
  msg <- tryCatch(fit_call(stan_args = list(adapt_deta = 0.9)), error = conditionMessage)
  expect_identical(msg, paste0(
    "stan_args has unrecognized name: 'adapt_deta'; it accepts 'prior', 'prior_aux', ",
    "'prior_covariance', 'QR', 'adapt_delta', 'init_r', which are now arguments of stan4bart(), and ",
    "'prior_intercept', 'adapt_gamma', 'adapt_kappa', 'adapt_t0', 'adapt_init_buffer', ",
    "'adapt_term_buffer', 'adapt_window', 'stepsize', 'stepsize_jitter', 'max_treedepth', ",
    "which are ignored"))
  expect_error(fit_call(stan_args = 3), "must be a named list")
  expect_error(fit_call(stan_args = list(1)),
               "every element of 'stan_args' must be named", fixed = TRUE)
})

# a prior that is not a list is refused naming the argument written
local({
  expect_error(fit_call(prior = "junk"), "or NULL; a value that is not a prior was given", fixed = TRUE)
  expect_error(fit_call(prior_aux = "junk"), "or NULL; a value that is not a prior was given", fixed = TRUE)
})

# the dead names keep their warning; prior_intercept keeps its own
local({
  expect_warning(fit_call(stan_args = list(adapt_kappa = 0.75)),
                 "'adapt_kappa' is ignored by the gradient-based sampler")
  expect_warning(fit_call(stan_args = list(prior_intercept = stan4bart:::normal())),
                 "redundantly parameterized")
})

# the internal switches are unexported options, not arguments
local({
  expect_false(any(c("ridge_move", "save_raw_parameters") %in% names(formals(stan4bart))))
  op <- options(stan4bart.save_raw_parameters = TRUE)
  on.exit(options(op))
  fit_raw <- fit_call()
  expect_true(any(startsWith(dimnames(fit_raw$parametric)$parameters, "z_beta.")))
})

# skip names the BART and the parametric element; a misspelled name is refused,
# as stan_args refuses one, where it was dropped and the element took its default
local({
  expect_error(fit_call(skip = c(bart = 1, stam = 8)),
               "'skip' has unrecognized name: 'stam'; it accepts 'bart' and 'parametric'")
  expect_error(fit_call(skip = c(a = 1, b = 2)), "'skip' has unrecognized names: 'a', 'b'")
  # one name for two elements does not say what the other is for
  for (skip in list(c(bart = 1, 3), c(3, bart = 2), c(parametric = 2, 1)))
    expect_error(fit_call(skip = skip),
                 paste("'skip' names one of its two elements; name both, as in skip = c(bart = 1, parametric = 3),",
                       "or neither, as in skip = c(1, 3)"), fixed = TRUE)
  expect_inherits(fit_call(skip = c(bart = 1, parametric = 2)), "stan4bartFit")
  expect_inherits(fit_call(skip = c(parametric = 2)), "stan4bartFit")
  expect_inherits(fit_call(skip = c(1, 2)), "stan4bartFit")
  expect_inherits(fit_call(skip = 2), "stan4bartFit")
})

# A value a prior cannot take stops in one sentence that names the constructor
# and the argument; a list made by hand with dist "cauchy" is cauchy()'s
local({
  set.seed(1)
  d <- data.frame(x1 = rnorm(30), x2 = rnorm(30), xb = runif(30), y = rnorm(30))
  fit <- function(...)
    stan4bart(y ~ x1 + x2 + bart(xb), d, chains = 1L, cores = 1L, iter = 6L, warmup = 3L, seed = 1L,
              verbose = -1L, bart_args = list(n.trees = 3L), ...)
  said <- function(expr, message) expect_error(expr, message, fixed = TRUE, info = message)
  said(fit(prior = normal("a")), "normal() needs a numeric location")
  said(fit(prior = cauchy("a")), "cauchy() needs a numeric location")
  said(fit(prior = student_t(3, location = "a")), "student_t() needs a numeric location")
  said(fit(prior = list(dist = "normal", scale = "a")), "normal() needs a positive scale")
  said(fit(prior = list(dist = "normal", scale = -1)), "normal() needs a positive scale")
  said(fit(prior = normal(scale = numeric(0))), "normal() needs a positive scale")
  said(fit(prior = list(dist = "t", df = "a")), "student_t() needs a numeric df")
  said(fit(prior = list(dist = "normal", autoscale = "a")), "'autoscale' of normal() must be TRUE or FALSE")
  said(fit(prior_aux = normal("a")), "normal() needs a numeric location")
  said(fit(prior = list(dist = "foo")),
       "'prior' must be normal(), student_t(), cauchy(), hs(), hs_plus(), laplace(), lasso(), product_normal() or NULL; a list with dist = \"foo\" was given")
  for (bad in list(list(scale = 1), list(dist = 1), list(dist = NA_character_), list(dist = c("normal", "t"))))
    said(fit(prior = bad), "or NULL; a list with no 'dist', the name of the prior, was given")
  said(fit(prior = 3), "or NULL; a value that is not a prior was given")
  said(fit(prior = "normal"), "or NULL; a value that is not a prior was given")
  said(fit(prior = decov()), "or NULL; decov() was given")
  for (bad in list(list(dist = "t"), list(dist = "t", df = 0), list(dist = "t", df = -1, scale = 1)))
    said(fit(prior_aux = bad), "student_t() needs a positive df")
  said(fit(prior_aux = normal(0, c(1, 2))), "normal() has 2 values of scale; 'prior_aux' takes 1")
  said(fit(prior_aux = normal(c(0, 1))), "normal() has 2 values of location; 'prior_aux' takes 1")
  said(fit(prior_aux = list(dist = "foo")),
       "'prior_aux' must be normal(), student_t(), cauchy(), exponential() or NULL; a list with dist = \"foo\" was given")
  said(fit(prior_aux = hs()), "; hs() was given")
  said(fit(prior = list(dist = "cauchy", df = 3)), "cauchy() has no df; for another df use student_t()")
  for (argument in c("prior", "prior_aux")) {
    by_hand <- do.call(fit, structure(list(list(dist = "cauchy", scale = 1)), names = argument))
    built <- do.call(fit, structure(list(quote(cauchy(scale = 1))), names = argument))
    expect_identical(by_hand$parametric, built$parametric, info = argument)
  }
})
