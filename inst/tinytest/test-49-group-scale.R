# The columns of a group term as the covariance prior reads them: a numeric
# predictor from its mean, beside an intercept, and over its standard
# deviation, unless decov(autoscale = FALSE) says to read them as written.
#   (1) the rule, column by column;
#   (2) a fit does not depend on the unit or the zero of a group slope's
#       predictor, and every reader gives its draws in the user's units;
#   (3) terms of intercepts, 0/1 columns and factors read alike either way,
#       and one term can be read as written beside another that is not;
#   (4) lme4's first fit reads the same columns: a calendar year does not end
#       its optimizer at a wrong optimum;
#   (5) the argument's checks, and the warning for a unit a prior reads as
#       written unasked;
#   (6) the prior a fit shows and holds;
#   (7) the warnings and checks of a prior that reads predictors as written;
#   (8) each group term's draws follow the values shown for it.
# That autoscale = FALSE gives the draws from before the rule is pinned in
# test-reproducibility.R, and the engine's half is tested in test-17.

set.seed(49)
n <- 240L
df <- data.frame(g = factor(rep(1:12, each = 20)), h = factor(sample(5L, n, TRUE)),
                 w1 = runif(n), w2 = runif(n), x = rnorm(n), tr = rep_len(c(0, 1, 1), n),
                 f = factor(sample(c("a", "b", "c"), n, TRUE)))
b <- matrix(rnorm(36L), 12L)
df$y <- with(df, sin(3 * w1) + 0.5 * x + 0.5 * b[g, 1L] + 0.4 * b[g, 2L] * x + 0.3 * b[g, 3L] * tr +
                   rnorm(n, sd = 0.5))
df$yb <- as.integer(df$y > median(df$y))

parsed <- function(terms, data = df)
  suppressWarnings(stan4bart(as.formula(paste("y ~ bart(w1 + w2) +", terms)), data, iter = 0L,
                             verbose = -1L))
fit_it <- function(formula, data = df, ...)
  suppressWarnings(stan4bart(formula, data, seed = 3L, cores = 1L, verbose = -1L, chains = 2L, iter = 60L,
                             warmup = 30L, bart_args = list(n.trees = 10L, keepTrees = TRUE), ...))

# (1) the rule --------------------------------------------------------------

# each term's design as its prior reads it
as_read <- function(terms, data = df, autoscale = TRUE) {
  reTrms <- parsed(terms, data)$reTrms
  Map(function(design, reading) unname(design %*% reading$map), stan4bart:::group_term_designs(reTrms),
      stan4bart:::group_term_readings(reTrms, autoscale))
}

local({
  d <- df
  d$year <- 2020 + 5 * d$x
  d$two <- d$tr + 1
  d$half <- d$tr - 0.5
  d$k <- 3
  d$nearly <- 3 + rep_len(c(0, 1, -1), n) * 4e-16
  d$time <- rep(0:4, length.out = n)
  d$grouped <- (1:12)[d$g]
  d$`a b` <- 7 + 2 * d$x
  d$o <- factor(d$f, ordered = TRUE)
  d$s <- d$f
  contrasts(d$s) <- contr.sum(3)
  d$logical <- d$tr == 1
  d$character <- as.character(d$f)
  one <- rep(1, n)
  z <- function(x) as.vector(scale(x))
  over_sd <- function(x) x / sd(x)
  is <- sapply(levels(d$f), function(level) (d$f == level) + 0)
  expected <- list(
    "(1 | g)" = cbind(one),
    # a number beside an intercept
    "(1 + x | g)" = cbind(one, z(d$x)),
    "(1 + year | g)" = cbind(one, z(d$x)),
    "(1 + time | g)" = cbind(one, z(d$time)),
    "(1 + grouped | g)" = cbind(one, z(d$grouped)),
    "(1 + `a b` | g)" = cbind(one, z(d$x)),
    "(1 + exp(x) | g)" = cbind(one, z(exp(d$x))),
    "(1 + poly(x, 2) | g)" = cbind(one, apply(poly(d$x, 2), 2L, z)),
    # with no intercept it is divided alone
    "(0 + year | g)" = cbind(over_sd(d$year)),
    # a factor's indicators add up to the constant an intercept is
    "(0 + f + year | g)" = cbind(is, z(d$x)),
    # two values are read as 0 and 1, and one as 1
    "(1 + tr | g)" = cbind(one, d$tr),
    "(1 + two | g)" = cbind(one, d$tr),
    "(1 + half | g)" = cbind(one, d$tr),
    "(0 + two | g)" = cbind(d$two),
    "(0 + k | g)" = cbind(one),
    "(0 + k + x | g)" = cbind(one, z(d$x)),
    "(0 + nearly | g)" = cbind(d$nearly / max(d$nearly)),
    # a factor's columns stay as they are under any coding
    "(1 + f | g)" = cbind(one, is[, -1L]),
    "(0 + f | g)" = is,
    "(1 + o | g)" = cbind(one, contr.poly(3)[d$f, ]),
    "(1 + s | g)" = cbind(one, contr.sum(3)[d$f, ]),
    "(1 + logical | g)" = cbind(one, d$tr),
    "(1 + character | g)" = cbind(one, is[, -1L]),
    # an interaction with a number is a number, each column by itself
    "(1 + year * tr | g)" = cbind(one, z(d$x), d$tr, z(d$year * d$tr)),
    "(1 + f:x | g)" = cbind(one, apply(is * d$x, 2L, z)),
    "(1 + f:tr | g)" = cbind(one, is * d$tr))
  for (terms in names(expected))
    expect_equal(as_read(terms, d)[[1L]], unname(expected[[terms]]), tolerance = 1e-10, info = terms)
  # || is two terms, and each is read by itself
  expect_equal(as_read("(year || g)", d)[order(lengths(parsed("(year || g)", d)$reTrms$cnms))],
               as_read("(1 | g) + (0 + year | g)", d), tolerance = 1e-10)
  # as written, and only where it is asked
  expect_equal(as_read("(1 + year | g) + (1 + x | h)", d, FALSE),
               list(cbind(1, d$year), cbind(1, d$x)))
  expect_equal(as_read("(1 + year | g) + (1 + x | h)", d, c(TRUE, FALSE)),
               list(cbind(1, z(d$x)), cbind(1, d$x)), tolerance = 1e-10)

  # the direction the level move is given takes the design as read to 1 on
  # every row, where it is not that of the design as written too
  d$a <- d$w1
  d$b <- 1 - d$w1
  for (terms in c("(0 + a + b | g)", "(0 + k | g)")) {
    reTrms <- parsed(terms, d)$reTrms
    data <- stan4bart:::random_effect_data(reTrms, stan4bart:::group_term_readings(reTrms, TRUE), stan4bart:::decov(), n)
    expect_identical(data$has_level_direction, 1L, info = terms)
    design <- stan4bart:::group_term_designs(reTrms)[[1L]]
    map <- matrix(data$effect_map, ncol(design))
    expect_equal(c(design %*% map %*% data$level_direction), one, tolerance = 1e-12, info = terms)
    # PRECONDITION: as written it is another direction
    expect_true(max(abs(design %*% data$level_direction - 1)) > 0.1, info = terms)
  }
})

# (2) units -----------------------------------------------------------------

# Everything a fit reports of the group effects, with those of x put back to its
# own unit and zero from 'from' + 'unit' * x.
readings <- function(fit, data, from = 0, unit = 1) {
  # effects of (1, from + unit * x) to effects of (1, x)
  back <- rbind(c(1, from), c(0, unit))
  effects <- extract(fit, "ranef")$g
  Sigma <- extract(fit, "Sigma")$g
  list(fitted = extract(fit), linear = extract(fit, "indiv.ranef"),
       effects = apply(effects, 3L, function(b) back %*% b),
       Sigma = apply(Sigma, 3L, function(S) back %*% S %*% t(back)),
       warmup = apply(extract(fit, "ranef", include_warmup = "only")$g, 3L, function(b) back %*% b),
       callback = apply(fit$callback, 2:3, function(b) back %*% matrix(b, 2L)),
       fixef = extract(fit, "fixef") * unit, sigma = fit$parametric["aux.1", , ])
}
gap <- function(a, b) max(mapply(function(a, b) max(abs(a - b)) / max(1, abs(b)), a, b))

form <- y ~ bart(w1 + w2) + x + (1 + x | g)
group_effects <- function(draw) draw$parameters[grepl("^b\\.", names(draw$parameters))]
local({
  units <- function(from, unit, ...) {
    d <- df
    d$x <- from + unit * df$x
    fit <- fit_it(form, d, save_warmup = TRUE, callback = group_effects, ...)
    readings(fit, d, from, unit)
  }
  # dollars, a rate and a year, to rounding where the range is given; under the
  # default, lme4's optimizer stops within its tolerance and not at one point,
  # and the chains carry that on
  own <- units(0, 1, bart_range = range(df$y))
  own_default <- units(0, 1)
  for (to in list(c(0, 1000), c(0.02, 0.01), c(2020, 5))) {
    info <- paste(to, collapse = " + x * ")
    expect_true(gap(units(to[1L], to[2L], bart_range = range(df$y)), own) < 1e-7, info = info)
    expect_true(gap(units(to[1L], to[2L]), own_default) < 1e-3, info = info)
  }
  # PRECONDITION: as written, the two are different fits
  expect_true(gap(units(2020, 5, prior_covariance = decov(autoscale = FALSE)),
                  units(0, 1, prior_covariance = decov(autoscale = FALSE))) > 0.05)

  # new rows: the fit's own give what the fit has, and groups it never held
  # take effects of the covariance it reports, in the year's own units
  d <- df
  d$x <- 2020 + 5 * df$x
  fit <- fit_it(form, d)
  expect_equal(predict(fit, d[1:20, ], type = "indiv.ranef"), extract(fit, "indiv.ranef")[1:20, ], tolerance = 1e-10)
  new_rows <- data.frame(d[rep(1L, 400L), c("w1", "w2")], x = 2025, g = factor(paste0("new", 1:400)))
  set.seed(1)
  drawn <- predict(fit, new_rows, type = "indiv.ranef")
  at <- c(1, 2025)
  expect_equal(mean(drawn^2), mean(apply(extract(fit, "Sigma")$g, 3L, function(S) at %*% S %*% at)), tolerance = 0.05)
})

# A power of two changes no digit, so a binary fit, whose start from lme4 is
# iterated to a tolerance, is the same draws.
local({
  d <- df
  d$x <- 1024 * df$x
  for (link in c("probit", "logit")) {
    a <- fit_it(yb ~ bart(w1 + w2) + x + (1 + x | g), family = binomial(link))
    b <- fit_it(yb ~ bart(w1 + w2) + x + (1 + x | g), d, family = binomial(link))
    expect_identical(b$bart_train, a$bart_train, info = link)
    slopes <- extract(a, "ranef")$g["x", , ]
    expect_identical(extract(b, "ranef")$g["x", , ] * 1024, slopes, info = link)
    expect_equal(extract(b, "ranef")$g["(Intercept)", , ], extract(a, "ranef")$g["(Intercept)", , ], tolerance = 1e-12)
  }
})

# the stored forms besides: variance parameters alone, the thinned warmup, QR
local({
  d <- df
  d$x <- 2020 + 5 * df$x
  pair <- range(df$y)
  whole <- fit_it(form, d, bart_range = pair)
  brief <- suppressWarnings(stan4bart(form, d, seed = 3L, cores = 1L, verbose = -1L, chains = 2L, iter = 60L,
                                      warmup = 30L, bart_args = list(n.trees = 10L), bart_range = pair,
                                      keep_fits = FALSE))
  expect_equal(extract(brief, "Sigma"), extract(whole, "Sigma"), tolerance = 1e-12)
  own <- fit_it(form, bart_range = pair)
  rows <- startsWith(dimnames(own$parametric)[[1L]], "b.")
  back <- function(b) rbind(c(1, 2020), c(0, 5)) %*% matrix(b, 2L)
  expect_true(gap(list(back(whole$adaptation$snapshot[rows, ]), back(whole$adaptation$trace$parametric[rows, , ])),
                  list(matrix(own$adaptation$snapshot[rows, ], 2L), matrix(own$adaptation$trace$parametric[rows, , ], 2L))) < 1e-7)
  qr_form <- y ~ bart(w1 + w2) + x + tr + (1 + x | g)
  rotated <- function(data) list(extract(fit_it(qr_form, data, QR = TRUE, bart_range = pair)))
  expect_true(gap(rotated(d), rotated(df)) < 1e-7)
})

# (3) as written ------------------------------------------------------------

draws <- c("parametric", "bart_train", "range.bart", "range.info", "adaptation")
local({
  for (terms in c("(1 | g)", "tr + (1 + tr | g)", "f + (1 + f | g)", "(0 + f | g)", "(1 | f/g)"))
    for (response in c("y", "yb")) {
      form <- as.formula(paste(response, "~ bart(w1 + w2) +", terms))
      expect_identical(fit_it(form)[draws], fit_it(form, prior_covariance = decov(autoscale = FALSE))[draws],
                       info = paste(response, terms))
    }
  # one term as written: the fit changes with the unit of its predictor, and
  # not with that of the other term's
  fitted_in <- function(unit_x, unit_u) {
    d <- df
    d$x <- unit_x * df$x
    d$u <- unit_u * (df$w1 - df$w2)
    list(extract(fit_it(y ~ bart(w1 + w2) + (1 + x | g) + (1 + u | h), d,
                        prior_covariance = decov(autoscale = c(TRUE, FALSE)))))
  }
  own <- fitted_in(1, 1)
  expect_true(gap(fitted_in(100, 1), own) < 1e-3)
  expect_true(gap(fitted_in(1, 100), own) > 0.05)
})

# (4) lme4's first fit ------------------------------------------------------

if (requireNamespace("lme4", quietly = TRUE)) local({
  # data on which lme4 on the raw year ends at a wrong optimum
  set.seed(3)
  n <- 300L
  g <- rep(1:12, each = 25)
  x <- rnorm(n)
  effects <- cbind(0.5 * rnorm(12), 0.3 * rnorm(12))
  d <- data.frame(y = 1 + 0.5 * x + effects[g, 1L] + effects[g, 2L] * x + rnorm(n), w = runif(n), g = factor(g), x)
  d$yb <- as.integer(d$y > 1)
  d$year <- 2020 + 5 * x
  start <- function(object, autoscale) {
    object$reTrms <- stan4bart:::standard_reTrms(object$reTrms, autoscale)
    if (object$family$family == "binomial") stan4bart:::binary_start(object)
    else stan4bart:::bart_range_route(object, "mixed")$own
  }
  for (response in c("y", "yb")) {
    parse_in <- function(name)
      suppressWarnings(stan4bart(as.formula(sprintf("%s ~ bart(w) + %s + (1 + %s | g)", response, name, name)), d,
                                 iter = 0L, verbose = -1L))
    own <- start(parse_in("x"), TRUE)
    # to where the optimizer stops, .008 apart under lme4 1.1
    expect_true(max(abs(start(parse_in("year"), TRUE) - own)) < 0.02, info = response)
    # PRECONDITION: on the year as written it ends elsewhere
    expect_true(max(abs(suppressWarnings(start(parse_in("year"), FALSE)) - own)) > 0.02, info = response)
  }
  # terms read as written are left as they are, bit for bit
  reTrms <- parse_in("year")$reTrms
  expect_identical(stan4bart:::standard_reTrms(reTrms, FALSE), reTrms)
})

# (5) the argument ----------------------------------------------------------

local({
  form <- y ~ bart(w1 + w2) + (1 + x | g) + (1 | h)
  for (bad in list(NA, "yes", 1, logical(0)))
    expect_error(fit_it(form, prior_covariance = decov(autoscale = bad)), "'autoscale' of decov() must be TRUE or FALSE",
                 fixed = TRUE)
  for (field in c("shape", "scale", "autoscale")) {
    prior <- stan4bart:::decov()
    prior[[field]] <- rep(prior[[field]], 3L)
    expect_error(fit_it(form, prior_covariance = prior),
                 paste("decov() has 3 values of", field, "for 2 group terms (1 + x | g, 1 | h); give 1 or 2"),
                 fixed = TRUE)
  }
  expect_error(fit_it(y ~ bart(w1 + w2) + (1 | g), prior_covariance = decov(scale = 1:2)),
               "decov() has 2 values of scale for 1 group term (1 | g); give 1", fixed = TRUE)
  # of the terms with correlated columns, a regularization for each and a
  # concentration for each column
  slopes <- y ~ bart(w1 + w2) + (1 + f | g) + (1 | h)
  expect_error(fit_it(slopes, prior_covariance = decov(regularization = 1:2)),
               "decov() has 2 values of regularization for 1 group term with correlated columns (1 + f | g); give 1", fixed = TRUE)
  for (count in c(2L, 4L))
    expect_error(fit_it(slopes, prior_covariance = decov(concentration = seq_len(count))),
                 paste("decov() has", count, "values of concentration for 3 columns (3 in 1 + f | g); give 1 or 3"),
                 fixed = TRUE)
  expect_error(fit_it(y ~ bart(w1 + w2) + (1 + f | g) + (1 + x | h), prior_covariance = decov(concentration = 1:3)),
               "decov() has 3 values of concentration for 5 columns (3 in 1 + f | g, 2 in 1 + x | h); give 1 or 5",
               fixed = TRUE)
  expect_error(fit_it(y ~ bart(w1 + w2) + (1 | g), prior_covariance = decov(concentration = 1:2)),
               "decov() has 2 values of concentration, which only a group term with correlated columns reads; give 1", fixed = TRUE)
  expect_error(fit_it(slopes, prior_covariance = decov(shape = NULL)),
               "decov() has 0 values of shape for 2 group terms (1 + f | g, 1 | h); give 1 or 2", fixed = TRUE)
  # a model without group terms reads none of them
  ungrouped <- y ~ x + bart(w1 + w2)
  expect_identical(fit_it(ungrouped, prior_covariance = decov(scale = 1:2))[draws], fit_it(ungrouped)[draws])
  # a list with no 'autoscale', as rstanarm's decov() makes, is read as written
  prior <- stan4bart:::decov()
  prior$autoscale <- NULL
  expect_identical(fit_it(form, prior_covariance = prior)[draws],
                   fit_it(form, prior_covariance = decov(autoscale = FALSE))[draws])
  if (requireNamespace("rstanarm", quietly = TRUE))
    expect_identical(fit_it(form, prior_covariance = rstanarm::decov())[draws],
                     fit_it(form, prior_covariance = prior)[draws])
})

local({
  warned <- function(formula, ...) {
    seen <- character()
    withCallingHandlers(
      stan4bart(formula, d, seed = 3L, cores = 1L, verbose = -1L, chains = 1L, iter = 2L, warmup = 1L,
                bart_args = list(n.trees = 3L), ...),
      warning = function(w) {
        if (grepl("in (its|their) own units", conditionMessage(w))) seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    seen
  }
  d <- df
  d$income <- 15000 * as.vector(scale(df$w2))
  d$rate <- df$w1 / 1e5
  slope <- y ~ bart(w1 + w2) + (1 + income | g) + (1 + rate + tr | h)
  fixed <- y ~ bart(w1 + w2) + income + x + (1 | g)
  # nothing to say where the priors are scaled, flat or read a QR basis
  expect_identical(warned(slope), character())
  expect_identical(warned(fixed), character())
  expect_identical(warned(fixed, prior = NULL), character())
  expect_identical(warned(fixed, prior = normal(0, 1), QR = TRUE), character())
  # decov(autoscale = FALSE) asks for the units, so nothing is said of them
  expect_identical(warned(slope, prior_covariance = decov(scale = 1e-4, autoscale = FALSE)), character())
  # a list that says nothing of scaling does not, and names what it reads
  prior <- stan4bart:::decov()
  prior$autoscale <- NULL
  seen <- warned(slope, prior_covariance = prior)
  expect_true(length(seen) == 1L &&
                startsWith(seen, "'prior_covariance' reads income, rate in their own units, and their standard deviations are 15000, ") &&
                endsWith(seen, paste(", so the group effects may be wrong; rescale them, or write prior_covariance = decov() in the call,",
                                     "since rstanarm's decov() takes no autoscale")))
  # a coefficient prior with a scale and no 'autoscale' names the predictors of
  # small sd, whose coefficients it pulls to 0, and not those of large sd
  expect_identical(warned(fixed, prior = normal(0, 1)), character())
  small <- y ~ bart(w1 + w2) + income + x + rate + (1 | g)
  for (prior in alist(normal(0, 1), student_t(3, 0, 1), cauchy(0, 1), laplace(0, 1), lasso(1, 0, 1), product_normal(2, 0, 1),
                      hs(slab_scale = 1), hs_plus(slab_scale = 1))) {
    info <- deparse(prior)
    seen <- eval(bquote(warned(small, prior = .(prior))))
    expect_true(length(seen) == 1L &&
                  startsWith(seen, "'prior' reads rate in its own units, and its standard deviation is ") &&
                  endsWith(seen, paste(", so its coefficient may be pulled to 0; rescale it, or set autoscale = TRUE",
                                       "in the prior, or autoscale = FALSE to keep it as written")),
                info = info)
    # 'autoscale' written, either way, says what is wanted
    for (value in c(TRUE, FALSE)) {
      prior$autoscale <- value
      expect_identical(eval(bquote(warned(small, prior = .(prior)))), character(), info = paste(info, value))
    }
  }
})

# (6) the prior a fit shows and holds ----------------------------------------

local({
  shown <- function(fit) {
    lines <- lapply(list(fit, summary(fit)), function(x) {
      out <- capture.output(print(x))
      out[cumsum(grepl("^prior on \\(", out)) > 0L & grepl("^prior on \\(|^  predictors used: ", out)]
    })
    expect_identical(lines[[1L]], lines[[2L]])
    lines[[1L]]
  }
  number <- function(x) format(x, digits = 3L)
  d <- df
  d$year <- 2020 + 5 * d$x
  d$low <- d$x - 10
  d$dose <- 5 + 5 * d$tr
  fit <- function(formula, ...)
    suppressWarnings(stan4bart(formula, d, seed = 3L, cores = 1L, verbose = -1L, chains = 1L, iter = 4L, warmup = 2L,
                               bart_args = list(n.trees = 3L), ...))

  one <- fit(y ~ bart(w1 + w2) + (1 + year + low + tr + dose | g) + (0 + year | h))
  expect_identical(shown(one), c(
    paste0("prior on (1 + year + low + tr + dose | g): decov(regularization = 1, concentration = 1, shape = 1, ",
           "scale = 1, autoscale = TRUE)"),
    paste0("  predictors used: (year - ", number(mean(d$year)), ") / ", number(sd(d$year)), ", (low + ",
           number(-mean(d$low)), ") / ", number(sd(d$low)), ", (dose - 5) / 5"),
    "prior on (0 + year | h): decov(shape = 1, scale = 1, autoscale = TRUE)",
    paste0("  predictors used: year / ", number(sd(d$year)))))
  kept <- one$prior_covariance
  expect_identical(names(kept$predictor_center), c("1 + year + low + tr + dose | g", "0 + year | h"))
  expect_identical(names(kept$predictor_scale), names(kept$predictor_center))
  expect_equal(kept$predictor_center[[1L]],
               c("(Intercept)" = 0, year = mean(d$year), low = mean(d$low), tr = 0, dose = 5), tolerance = 1e-12)
  expect_equal(kept$predictor_scale[[1L]],
               c("(Intercept)" = 1, year = sd(d$year), low = sd(d$low), tr = 1, dose = 5), tolerance = 1e-12)
  expect_equal(kept$predictor_center[[2L]], c(year = 0))
  expect_equal(kept$predictor_scale[[2L]], c(year = sd(d$year)), tolerance = 1e-12)
  expect_true(kept$autoscale)

  # each term shows its own values, and an intercept alone those it reads
  expect_identical(
    shown(fit(y ~ bart(w1 + w2) + (1 | g) + (1 + x | h),
              prior_covariance = decov(2, c(3, 4), c(1, 1.5), c(0.5, 2), autoscale = c(TRUE, FALSE)))),
    c("prior on (1 | g): decov(shape = 1, scale = 0.5)",
      "prior on (1 + x | h): decov(regularization = 2, concentration = c(3, 4), shape = 1.5, scale = 2, autoscale = FALSE)"))
  expect_identical(
    shown(fit(y ~ bart(w1 + w2) + (1 + tr | g) + (1 + x | h),
              prior_covariance = decov(c(2, 5), c(3, 4, 6, 7), autoscale = FALSE))),
    c("prior on (1 + tr | g): decov(regularization = 2, concentration = c(3, 4), shape = 1, scale = 1, autoscale = FALSE)",
      "prior on (1 + x | h): decov(regularization = 5, concentration = c(6, 7), shape = 1, scale = 1, autoscale = FALSE)"))
  # five predictors of more, and one already from its mean and over its sd
  d[paste0("v", 1:6)] <- lapply(1:6, function(i) i * (d$tr + 1))
  expect_identical(shown(fit(y ~ bart(w1 + w2) + (0 + v1 + v2 + v3 + v4 + v5 + v6 | g)))[2L],
                   "  predictors used: v2 / 2, v3 / 3, v4 / 4, v5 / 5, v6 / 6")
  expect_identical(shown(fit(y ~ bart(w1 + w2) + (1 + v1 + v2 + v3 + v4 + v5 + v6 | g)))[2L],
                   paste("  predictors used: (v1 - 1), (v2 - 2) / 2, (v3 - 3) / 3, (v4 - 4) / 4, (v5 - 5) / 5,",
                         "and 1 more"))
  d$z <- as.vector(scale(d$x))
  # PRECONDITION: its mean is not 0 to the bit
  expect_true(mean(d$z) != 0)
  expect_identical(length(shown(fit(y ~ bart(w1 + w2) + (1 + z | g)))), 1L)
  # one with no 'autoscale', as rstanarm's decov() makes, shows as it was read
  prior <- stan4bart:::decov()
  prior$autoscale <- NULL
  raw <- fit(y ~ bart(w1 + w2) + (1 + x | g), prior_covariance = prior)
  expect_identical(shown(raw),
                   "prior on (1 + x | g): decov(regularization = 1, concentration = 1, shape = 1, scale = 1, autoscale = FALSE)")
  expect_identical(raw$prior_covariance$predictor_scale[[1L]], c("(Intercept)" = 1, x = 1))
  # no group terms, none to show or hold
  none <- fit(y ~ x + bart(w1 + w2))
  expect_identical(shown(none), character())
  expect_false("prior_covariance" %in% names(none))
})

# (7) the warnings and checks of a prior that reads predictors as written ----

local({
  seen <- function(formula, ...) {
    words <- character()
    withCallingHandlers(
      stan4bart(formula, d, seed = 3L, cores = 1L, verbose = -1L, chains = 1L, iter = 2L, warmup = 1L,
                bart_args = list(n.trees = 3L), ...),
      warning = function(w) {
        words <<- c(words, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    grep("^'(prior|prior_covariance)' ", words, value = TRUE)
  }
  d <- df
  d$year <- 2020 + 5 * d$x
  d$negyear <- -d$year
  d$near <- d$x - min(d$x) + 1
  d$rate <- df$w1 / 1e5
  as_written <- stan4bart:::decov()
  as_written$autoscale <- NULL
  zero_far <- function(names, verb = "is")
    paste("'prior_covariance' puts its prior on the groups' intercepts where", names, verb,
          "0, far outside the data, so the group effects may be wrong; write prior_covariance = decov() in the call")
  expect_identical(seen(y ~ bart(w1 + w2) + (1 + year | g), prior_covariance = as_written), zero_far("year"))
  expect_identical(seen(y ~ bart(w1 + w2) + (1 + year | g) + (1 + negyear | h), prior_covariance = as_written),
                   zero_far("year and negyear", "are"))
  # nothing where the user wrote 'autoscale', where 0 is near the data, or
  # where the term has no intercept
  expect_identical(seen(y ~ bart(w1 + w2) + (1 + year | g), prior_covariance = decov(autoscale = FALSE)),
                   character())
  expect_identical(seen(y ~ bart(w1 + w2) + (1 + near | g), prior_covariance = as_written), character())
  expect_identical(seen(y ~ bart(w1 + w2) + (0 + year | g), prior_covariance = as_written), character())
  # one warning where both reasons hold
  both <- seen(y ~ bart(w1 + w2) + (1 + year | g) + (1 + rate | h), prior_covariance = as_written)
  expect_true(length(both) == 1L &&
                startsWith(both, "'prior_covariance' reads rate in its own units, and its standard deviation is ") &&
                grepl(", and puts its prior on the groups' intercepts where year is 0,", both, fixed = TRUE))
  # a 'prior' stan4bart's constructors did not make is pointed to them
  by_hand <- seen(y ~ bart(w1 + w2) + rate + (1 | g), prior = list(dist = "normal", location = 0, scale = 1))
  expect_true(length(by_hand) == 1L &&
                endsWith(by_hand, paste("or write the prior in the call with stan4bart's own normal():",
                                        "prior = normal(..., autoscale = TRUE) scales it, and autoscale = FALSE",
                                        "keeps it as written")))

  # a covariance prior's numbers are checked as the other priors' are
  for (field in c("shape", "scale", "regularization", "concentration")) {
    prior <- stan4bart:::decov()
    prior[[field]] <- -1
    expect_error(seen(y ~ bart(w1 + w2) + (1 + x | g), prior_covariance = prior),
                 paste("decov() needs a positive", field), fixed = TRUE)
    prior[[field]] <- Inf
    expect_error(seen(y ~ bart(w1 + w2) + (1 + x | g), prior_covariance = prior),
                 paste("decov() needs a finite", field), fixed = TRUE)
  }
})

# (8) each term's own values --------------------------------------------------

# the sampler is given the values as they are written, in the terms' order
local({
  reTrms <- parsed("(1 + x | g) + (0 + tr | g) + (1 + x | h)")$reTrms
  expect_identical(unname(lengths(reTrms$cnms)), c(2L, 1L, 2L))
  values <- list(shape = c(1, 2, 4), scale = c(3, 1, 2), regularization = c(1, 6), concentration = c(2, 8, 9, 3))
  data <- stan4bart:::random_effect_data(reTrms, stan4bart:::group_term_readings(reTrms, TRUE),
                                         do.call(stan4bart:::decov, values), n)
  for (field in names(values)) expect_identical(as.vector(data[[field]]), values[[field]], info = field)
})

# With 0 in every group column wherever the weight is positive, the data say
# nothing of the group effects, and their covariances are draws from the prior:
# the first column's share of a pair's variance is a beta of the pair's two
# concentrations. The bounds are far wider than the error of the draws.
local({
  set.seed(8)
  n <- 60L
  d <- data.frame(y = rnorm(n), w = rep(c(1, 0), each = n / 2), w1 = runif(n), g = gl(3L, 20L), h = gl(3L, 1L, n),
                  k = gl(5L, 1L, n))
  for (name in c("u", "v")) d[[name]] <- ifelse(d$w > 0, 0, rnorm(n))
  expect_follows <- function(terms, concentration, by_term) {
    fit <- stan4bart(as.formula(paste("y ~ bart(w1) +", terms)), d, weights = w, seed = 8L, cores = 1L, chains = 2L,
                     iter = 2000L, warmup = 500L, verbose = -1L, bart_args = list(n.trees = 1L), bart_range = "response",
                     prior_covariance = decov(concentration = concentration, autoscale = FALSE))
    Sigma <- extract(fit, "Sigma")
    printed <- capture.output(print(fit))
    for (name in names(by_term)) {
      a <- by_term[[name]]
      share <- Sigma[[name]][1L, 1L, ] / (Sigma[[name]][1L, 1L, ] + Sigma[[name]][2L, 2L, ])
      info <- paste0(terms, ", ", name, ": mean ", signif(mean(share), 3L), ", sd ", signif(sd(share), 3L))
      expect_true(abs(mean(share) - a[1L] / sum(a)) < 0.05, info = info)
      expect_true(abs(sd(share) / sqrt(prod(a) / sum(a)^2 / (sum(a) + 1)) - 1) < 0.2, info = info)
      shown <- if (a[1L] == a[2L]) a[1L] else paste0("c(", a[1L], ", ", a[2L], ")")
      expect_true(any(startsWith(printed, paste0("prior on (0 + u + v | ", name, "): ")) &
                        grepl(paste0("concentration = ", shown, ","), printed, fixed = TRUE)), info = info)
    }
  }
  pairs <- "(0 + u + v | g) + (0 + u + v | h)"
  expect_follows(pairs, c(1, 1, 50, 50), list(g = c(1, 1), h = c(50, 50)))
  expect_follows(pairs, c(50, 50, 1, 1), list(g = c(50, 50), h = c(1, 1)))
  # a term of one column takes none, and the term with the most groups is first,
  # wherever it is written
  expect_follows("(0 + u + v | g) + (0 + u | h) + (0 + u + v | k)", c(2, 8, 9, 3), list(k = c(2, 8), g = c(9, 3)))
})
