# the initial fit: for a continuous response the range of the BART component,
# one pair fixed before sampling from a fit that holds the forest's columns
# and shared by every chain, with the values the first sweep starts from; for
# a binary response those values alone

# predictions take their threads from the session when they run, at most 2 here
options(mc.cores = 2L)

has_lme4 <- requireNamespace("lme4", quietly = TRUE)

# the value of an expression, the warnings it raised and the lines it printed
observe <- function(expr) {
  warned <- character()
  printed <- capture.output(value <- withCallingHandlers(expr, warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  }))
  list(value = value, warned = warned, printed = printed)
}
# the paths that run without lme4, on a machine that has it
without_lme4 <- function(expr) {
  old <- options(stan4bart.lme4 = FALSE)
  on.exit(options(old))
  expr
}
# of the model that is sampled, which is without what an offset replaces
route_of <- function(object, ...) stan4bart:::bart_range_route(stan4bart:::sampled_model(object), ...)
# a short fit that keeps its trees, the call evaluated where it is written so
# that 'weights' and 'offset' name columns of the data
fit_short <- function(...) {
  call <- match.call()
  call[[1L]] <- quote(stan4bart)
  defaults <- list(cores = 1L, verbose = -1L, chains = 2L, warmup = 10L, iter = 20L, seed = 5L,
                   bart_args = quote(list(n.trees = 5L, keepTrees = TRUE)))
  for (name in setdiff(names(defaults), names(call))) call[[name]] <- defaults[[name]]
  eval(call, parent.frame())
}
state_pairs <- function(fit)
  vapply(fit$state.bart$state, function(state) state$fit.scale, double(2L))

set.seed(21L)
n <- 200L
d <- data.frame(g = factor(sample(16L, n, TRUE)), h = factor(sample(5L, n, TRUE)),
                x = rnorm(n), s = runif(n), u = runif(n), v = runif(n),
                f = factor(sample(c("a", "b", "c"), n, TRUE)), o = rnorm(n))
d$w <- runif(n, 0.5, 2)
d$w[seq(3L, n, 7L)] <- 0
# a grouping level with no row of positive weight
d$w[d$g == "4"] <- 0
effects <- matrix(rnorm(32L), 16L) %*% chol(matrix(c(4, 1, 1, 1), 2L))
d$y <- 50 + 4 * d$x + 8 * sin(pi * d$u * d$v) + c(0, 1, -1)[d$f] + effects[d$g, 1L] +
  d$s * effects[d$g, 2L] + rnorm(5L)[d$h] + d$o + rnorm(n)
# rows of weight zero hold the extremes of the response less the offset
d$y[3L] <- d$y[3L] + 40
d$y[10L] <- d$y[10L] - 40
d$xcopy <- d$x
rows_in <- d$w > 0
own_range <- range((d$y - d$o)[rows_in])

mixed <- y ~ x + (1 + s | g) + (1 | h) + bart(u + v + f + xcopy)
plain <- y ~ x + bart(u + v + f + xcopy)
mixed0 <- stan4bart(mixed, d, weights = w, offset = o, iter = 0L)
plain0 <- stan4bart(plain, d, weights = w, offset = o, iter = 0L)
# what the initial fit is given: the group terms' columns as their prior reads
# them, which changes the unit and zero of the estimates and not the fit
mixed_read <- mixed0
mixed_read$reTrms <- stan4bart:::standard_reTrms(mixed0$reTrms, TRUE)

# what "lm" is defined as, computed here: the weighted fit of the response
# less the offset on the model's own column and the forest's, over the rows in
lm_block <- cbind(1, d$x, d$u, d$v, d$f == "b", d$f == "c")
lm_fit <- lm.wfit(lm_block[rows_in, ], (d$y - d$o)[rows_in], d$w[rows_in])
lm_own <- (d$x - mean(d$x)) * lm_fit$coefficients[[2L]]
lm_range <- range((d$y - d$o - lm_own)[rows_in])

# the definition ----------------------------------------------------------

# "mixed" is lmer on the written-out formula over the rows of positive weight
if (has_lme4) local({
  control <- lme4::lmerControl(check.conv.grad = "ignore", check.conv.singular = "ignore",
                               check.conv.hess = "ignore")
  oracle <- lme4::lmer(y ~ x + u + v + f + (1 + s | g) + (1 | h), d[rows_in, ], weights = w,
                       offset = o, control = control)
  effects <- lme4::ranef(oracle)
  # the level with no row of positive weight has no effect in the oracle, and
  # starts at zero
  expect_true(any(d$g == "4") && !("4" %in% rownames(effects$g)))
  effects_g <- as.matrix(effects$g)[match(as.character(d$g), rownames(effects$g)), ]
  effects_g[is.na(effects_g)] <- 0
  own <- (d$x - mean(d$x)) * lme4::fixef(oracle)[["x"]] + effects_g[, 1L] + d$s * effects_g[, 2L] +
    effects$h[as.character(d$h), 1L]
  pair <- range((d$y - d$o - own)[rows_in])
  width <- diff(pair)

  route <- route_of(mixed_read, "mixed")
  expect_true(all(abs(route$range - pair) < 1e-6 * width))
  # the oracle's optimizer reads s in its own units and stops elsewhere within
  # its tolerance, so a row's own part can differ by more than the range does
  expect_true(max(abs(route$own - own)) < 1e-5 * width)
  expect_true(max(abs(route$coefficients - lme4::fixef(oracle))) < 1e-6 * width)
  expect_identical(route$info[c("n", "p", "fit", "dropped", "left.out")],
                   list(n = sum(rows_in), p = 6L, fit = "lme4", dropped = "xcopy",
                        left.out = character()))
  expect_equal(route$sigma, sd((d$y - d$o - own)[rows_in]), tolerance = 1e-6)
  # lme4 is given copies of what it writes into: the parsed structure is as
  # it was, and a second estimate is the first
  expect_identical(mixed_read$reTrms$theta, c(1, 0, 1, 1))
  expect_identical(route_of(mixed_read, "mixed")[c("range", "own")], route[c("range", "own")])

  # the fit records what the route gave
  fit <- fit_short(mixed, d, weights = w, offset = o)
  expect_identical(fit$range.bart, route$range)
  expect_identical(fit$range.route, "mixed")
  expect_null(fit$range.fallback)
  expect_identical(fit$range.info, route$info)
  expect_identical(grep("^BART", suppressMessages(capture.output(print(summary(fit)))), value = TRUE),
                   paste0("BART response range: ", format(route$range[1L], digits = 6L), " to ",
                          format(route$range[2L], digits = 6L), " (mixed)"))
})

# what stan4bart() hands the chains is the route's range and starting values
local({
  route <- route_of(plain0, "lm")
  direct <- stan4bart:::stan4bart_fit(plain0, plain0$family, route$own, route$sigma, route$range,
                                      -1L, 20L, 10L, 1L, 2L, 1L, 2L, 5L, TRUE, FALSE, NULL, NULL,
                                      NULL, list(n.trees = 5L), environment())
  fit <- stan4bart(plain, d, weights = w, offset = o, bart_range = "lm", cores = 1L,
                   verbose = -1L, chains = 2L, warmup = 10L, iter = 20L, seed = 5L,
                   bart_args = list(n.trees = 5L))
  for (i in 1:2) {
    expect_identical(unname(fit$parametric[, , i]), unname(direct[[i]]$sample$parametric))
    expect_identical(unname(fit$bart_train[, , i]), unname(direct[[i]]$sample$bart$train))
  }
})

# the columns -------------------------------------------------------------

local({
  set.seed(22L)
  n <- 120L
  d <- data.frame(g = factor(sample(12L, n, TRUE)), x = rnorm(n), u = runif(n), v = runif(n))
  d$y <- d$x + 3 * d$u + rnorm(12L)[d$g] + rnorm(n)
  d$lg <- d$v > 0.4
  d$od <- factor(sample(c("lo", "mid", "hi"), n, TRUE), levels = c("lo", "mid", "hi"),
                 ordered = TRUE)
  d$one <- 1
  d$su <- d$u + d$v
  d$xcopy <- d$x
  d$f <- factor(sample(c("a", "b", "c", "d"), n, TRUE))
  # finer than the grouping factor, and coarser than it
  d$fine <- factor(paste(d$g, sample(2L, n, TRUE)))
  d$coarse <- factor(as.integer(d$g) %% 3L)
  fit0 <- suppressWarnings(stan4bart(
    y ~ x + (1 | g) + bart(u + v + lg + od + log(u + 1) + one + su + xcopy + f + g + fine + coarse),
    d, iter = 0L))
  columns <- stan4bart:::range_fixed_block(fit0, seq_len(n), rep_len(1, n))

  # a constant, a sum of two columns and a copy of the model's own column are
  # dropped, the model's own kept
  expect_identical(columns$dropped, c("one", "su", "xcopy"))
  expect_identical(colnames(columns$X)[columns$own], "x")
  expect_identical(columns$own_cols, 1L)
  expect_identical(unname(columns$X[, 2L]), d$x)
  # the grouping factor and a factor finer than it are left out and named; an
  # unordered factor is indicators of its levels less the first, a coarser one
  # among them
  expect_identical(columns$left.out, c("g", "fine"))
  expect_identical(columns$added, c("u", "v", "lg", "od", "log(u + 1)", "fb", "fc", "fd",
                                    "coarse1", "coarse2"))
  expect_identical(colnames(columns$X), c("(Intercept)", "x", columns$added))
  # a logical, an ordered factor and a transformed term enter as the value the
  # forest splits on
  expect_identical(unname(columns$X[, "lg"]), as.double(d$lg))
  expect_identical(unname(columns$X[, "od"]), as.double(as.integer(d$od) - 1L))
  expect_identical(unname(columns$X[, "log(u + 1)"]), log(d$u + 1))
  for (level in c("b", "c", "d"))
    expect_identical(unname(columns$X[, paste0("f", level)]), as.double(d$f == level))
  expect_identical(unname(columns$X[, "coarse2"]), as.double(d$coarse == "2"))

  # a level present on no row in has no indicator, kept or dropped
  rows <- which(d$f != "d")
  columns <- stan4bart:::range_fixed_block(fit0, rows, rep_len(1, length(rows)))
  expect_identical(grep("^f", columns$added, value = TRUE), c("fb", "fc"))
  expect_identical(columns$dropped, c("one", "su", "xcopy"))
  expect_identical(nrow(columns$X), length(rows))

  # the names are of the levels the column holds: a character column's, those
  # of a factor made in the formula, and of one that declares a level no row
  # holds
  named <- d
  named$ch <- c("w", "u", "v")[rep_len(1:3, n)]
  named$declared <- factor(named$ch, levels = c("none", "w", "v", "u"))
  fit0 <- suppressWarnings(stan4bart(
    y ~ x + bart(u + ch + declared + factor(ch, levels = c("v", "u", "w"))), named, iter = 0L))
  columns <- stan4bart:::range_fixed_block(fit0, seq_len(n), rep_len(1, n))
  made <- "factor(ch, levels = c(\"v\", \"u\", \"w\"))"
  expect_identical(columns$added, c("u", "chv", "chw"))
  expect_identical(columns$dropped, paste0(rep(c("declared", made), each = 2L), c("v", "u", "u", "w")))
  expect_identical(unname(columns$X[, "chw"]), as.double(named$ch == "w"))
})

# a forest holding only the model's own column: the fit is the model's own,
# and a verbose line says so
local({
  alone0 <- stan4bart(y ~ x + bart(xcopy), d, weights = w, offset = o, iter = 0L)
  seen <- observe(route_of(alone0, "mixed", verbose = 1L))
  expect_identical(seen$printed, c(
    paste("estimating the BART response range by a linear model on", sum(rows_in),
          "rows and 2 fixed columns; see 'bart_range'"),
    "no BART predictor enters the initial fit, so the range is that of the model's own terms; see 'bart_range'"))
  expect_identical(seen$warned, character())
  fit <- lm.wfit(cbind(1, d$x)[rows_in, ], (d$y - d$o)[rows_in], d$w[rows_in])
  pair <- range((d$y - d$o - (d$x - mean(d$x)) * fit$coefficients[[2L]])[rows_in])
  expect_true(all(abs(seen$value$range - pair) < 1e-10 * diff(pair)))
  expect_identical(seen$value$info[c("added", "dropped")],
                   list(added = character(), dropped = "xcopy"))
  expect_identical(observe(route_of(alone0, "mixed", verbose = 0L))$printed, character())
})
if (has_lme4) local({
  alone0 <- stan4bart(y ~ x + (1 | g) + bart(xcopy), d, weights = w, offset = o, iter = 0L)
  seen <- observe(route_of(alone0, "mixed", verbose = 1L))
  expect_identical(seen$printed[2L], paste0("no BART predictor enters the initial fit, so the ",
                                            "range is that of the model's own terms; see 'bart_range'"))
  oracle <- lme4::lmer(y ~ x + (1 | g), d[rows_in, ], weights = w, offset = o,
                       control = lme4::lmerControl(check.conv.grad = "ignore",
                                                   check.conv.singular = "ignore",
                                                   check.conv.hess = "ignore"))
  effects <- lme4::ranef(oracle)$g
  effects <- effects[match(as.character(d$g), rownames(effects)), 1L]
  effects[is.na(effects)] <- 0
  pair <- range((d$y - d$o - (d$x - mean(d$x)) * lme4::fixef(oracle)[["x"]] - effects)[rows_in])
  expect_true(all(abs(seen$value$range - pair) < 1e-6 * diff(pair)))
  expect_null(seen$value$fallback)
})

# the routes --------------------------------------------------------------

local({
  # "lm" is the linear fit's range, also on a model with random terms
  for (fit0 in list(plain0, mixed0)) {
    route <- route_of(fit0, "lm")
    expect_true(all(abs(route$range - lm_range) < 1e-10 * diff(lm_range)))
    expect_true(max(abs(route$own - lm_own)) < 1e-10 * diff(lm_range))
    expect_identical(route[c("route", "fallback")], list(route = "lm", fallback = NULL))
    expect_identical(route$info$fit, "linear")
    expect_equal(route$sigma, sd((d$y - d$o - lm_own)[rows_in]), tolerance = 1e-10)
  }
  # the range read no row of weight zero, and is narrower than the response's
  expect_true(diff(lm_range) < diff(own_range) &&
              diff(own_range) + 50 < diff(range(d$y - d$o)))

  # a model with no random term asked for "mixed" is the linear fit
  route <- route_of(plain0, "mixed")
  expect_identical(route$range, route_of(plain0, "lm")$range)
  expect_identical(route[c("route", "fallback")], list(route = "mixed", fallback = NULL))
  expect_identical(route$info$fit, "linear")

  # "response" fits nothing
  route <- route_of(mixed0, "response", fitter = function(...) stop("fitted"))
  expect_identical(route$range, own_range)
  expect_identical(route[c("route", "fallback")], list(route = "response", fallback = NULL))
  expect_identical(route$own, numeric(n))
  expect_identical(route$sigma, sd((d$y - d$o)[rows_in]))
  expect_identical(route$info$fit, "none")

  # a pair is used as it is, far wider than the response's own or inside it,
  # fits nothing and starts as "response" does
  for (pair in list(c(-150.5, 300.25), c(49, 51))) {
    route <- route_of(mixed0, pair, fitter = function(...) stop("fitted"))
    expect_identical(route$range, pair)
    expect_identical(route[c("route", "fallback")], list(route = "supplied", fallback = NULL))
    expect_identical(route$own, numeric(n))
    expect_identical(route$sigma, sd((d$y - d$o)[rows_in]))
    expect_identical(route$info$fit, "none")
  }
})

# lme4's builder of the criterion is called once under "mixed" on a model with
# random terms, and by nothing else
if (has_lme4) local({
  calls <- 0L
  invisible(suppressMessages(trace("mkLmerDevfun", where = asNamespace("lme4"), print = FALSE,
                                   tracer = function() calls <<- calls + 1L)))
  on.exit(invisible(suppressMessages(untrace("mkLmerDevfun", where = asNamespace("lme4")))))
  route_of(mixed0, "mixed")
  expect_identical(calls, 1L)
  for (bart_range in list("lm", "response", c(0, 100))) route_of(mixed0, bart_range)
  route_of(plain0, "mixed")
  expect_identical(calls, 1L)
})

# neither a pair nor "response" builds the initial fit's columns
local({
  calls <- 0L
  invisible(suppressMessages(trace("range_fixed_block", where = asNamespace("stan4bart"),
                                   print = FALSE, tracer = function() calls <<- calls + 1L)))
  on.exit(invisible(suppressMessages(untrace("range_fixed_block",
                                             where = asNamespace("stan4bart")))))
  for (bart_range in list("response", c(0, 100))) route_of(mixed0, bart_range)
  expect_identical(calls, 0L)
  route_of(plain0, "lm")
  expect_identical(calls, 1L)
})

# a model with random terms alone: the linear fit has no column of the model's
local({
  alone0 <- stan4bart(y ~ (1 | g) + bart(u + v), d, weights = w, offset = o, iter = 0L)
  route <- route_of(alone0, "lm")
  expect_identical(route$info[c("p", "fit", "added")], list(p = 3L, fit = "linear", added = c("u", "v")))
  expect_identical(route$own, numeric(n))
  expect_identical(route$range, own_range)
  expect_null(route$fallback)
})

# when the range is the response's own though another was asked -----------------

# lme4 not installed: a warning, for a model with random terms under "mixed"
# and for nothing else
local({
  seen <- without_lme4(observe(route_of(mixed0, "mixed", verbose = 1L)))
  expect_identical(seen$value$range, own_range)
  expect_identical(seen$value[c("route", "fallback")], list(route = "mixed", fallback = "lme4"))
  expect_identical(seen$warned, paste0(
    "lme4 is not installed, so the BART response range is the response's own, not the mixed ",
    "model's; install lme4, or set 'bart_range'"))
  expect_identical(seen$printed, character())
  expect_identical(seen$value$own, numeric(n))
  expect_identical(seen$value$sigma, sd((d$y - d$o)[rows_in]))

  for (bart_range in list("lm", "response", c(0, 100))) {
    seen <- without_lme4(observe(route_of(mixed0, bart_range)))
    expect_identical(seen$warned, character())
    expect_null(seen$value$fallback)
  }
  seen <- without_lme4(observe(route_of(plain0, "mixed")))
  expect_identical(seen$warned, character())
  expect_null(seen$value$fallback)
  expect_true(all(abs(seen$value$range - lm_range) < 1e-10 * diff(lm_range)))

  # the fit records it, and its chains hold the response's own range
  seen <- without_lme4(observe(fit_short(mixed, d, weights = w, offset = o)))
  expect_identical(length(seen$warned), 1L)
  expect_identical(seen$value$range.bart, own_range)
  expect_identical(seen$value$range.fallback, "lme4")
  expect_identical(state_pairs(seen$value), matrix(own_range, 2L, 2L))
  expect_identical(grep("^BART", suppressMessages(capture.output(print(summary(seen$value)))), value = TRUE),
                   paste0("BART response range: ", format(own_range[1L], digits = 6L), " to ",
                          format(own_range[2L], digits = 6L), " (mixed; the response's own: lme4)"))
})

# the fit is not defined: a verbose line and no warning
local({
  undefined_line <- function(pair, n)
    paste0("the BART response range is the response's own, ", format(pair[1L], digits = 6L),
           " to ", format(pair[2L], digits = 6L), ": the initial fit is not defined on ", n,
           " rows; see 'bart_range'")

  # 30 rows and 40 forest columns
  set.seed(23L)
  wide <- data.frame(y = rnorm(30L), x = rnorm(30L), matrix(rnorm(30L * 40L), 30L))
  wide0 <- stan4bart(y ~ x + bart(. - x), wide, iter = 0L)
  for (bart_range in c("mixed", "lm")) {
    seen <- observe(route_of(wide0, bart_range, verbose = 1L))
    expect_identical(seen$value$range, range(wide$y))
    expect_identical(seen$value[c("route", "fallback")],
                     list(route = bart_range, fallback = "undefined"))
    expect_identical(seen$value$info[c("n", "p", "fit")], list(n = 30L, p = 30L, fit = "none"))
    expect_identical(seen$warned, character())
    expect_identical(seen$printed, undefined_line(range(wide$y), 30L))
    expect_identical(observe(route_of(wide0, bart_range, verbose = 0L))$printed, character())
  }

  # one random effect per row, which lmer refuses and lme4's builder does not
  if (has_lme4) {
    d$id <- factor(seq_len(n))
    each0 <- stan4bart(y ~ x + (1 | id) + bart(u + v), d, weights = w, offset = o, iter = 0L)
    seen <- observe(route_of(each0, "mixed", verbose = 1L,
                             fitter = function(...) stop("fitted")))
    expect_identical(seen$value$range, own_range)
    expect_identical(seen$value[c("route", "fallback")],
                     list(route = "mixed", fallback = "undefined"))
    expect_identical(seen$warned, character())
    expect_identical(seen$printed, undefined_line(own_range, sum(rows_in)))
    # one effect fewer than rows in is defined
    d$id[which(rows_in)[1:2]] <- d$id[which(rows_in)[1L]]
    each0 <- stan4bart(y ~ x + (1 | id) + bart(u + v), d, weights = w, offset = o, iter = 0L)
    expect_null(route_of(each0, "mixed", fitter = function(z, w, X, reTrms)
      list(beta = numeric(ncol(X)), b = numeric(nrow(reTrms$Zt))))$fallback)
  }

  # a fitted range of no width
  flat <- data.frame(x = rep(c(-1, 1), 10L), u = runif(20L))
  flat$y <- 3 + 2 * flat$x
  flat0 <- stan4bart(y ~ x + bart(u), flat, iter = 0L)
  seen <- observe(route_of(flat0, "lm", verbose = 1L, fitter = function(z, w, X)
    list(beta = c(3, 2, 0), sigma = 0)))
  expect_identical(seen$value$range, c(1, 5))
  expect_identical(seen$value$fallback, "undefined")
  expect_identical(seen$value$own, numeric(20L))
  expect_identical(seen$warned, character())
  # the fit ran, so the line does not say it is not defined
  expect_identical(seen$printed[2L], paste0("the BART response range is the response's own, 1 to 5: ",
                                            "the fitted range has no width; see 'bart_range'"))
  expect_identical(observe(route_of(flat0, "lm", verbose = 0L, fitter = function(z, w, X)
    list(beta = c(3, 2, 0), sigma = 0)))$printed, character())

  # a random slope beside its intercept doubles the term's effects: with half
  # as many levels as rows in, the term has as many effects as rows
  if (has_lme4) {
    n_in <- sum(rows_in)
    for (n_levels in (n_in + 1L) %/% 2L - 0:1) {
      d$half <- factor(1L + seq_len(n) %% n_levels)
      d$half[rows_in] <- factor(1L + seq_len(n_in) %% n_levels, levels = levels(d$half))
      half0 <- stan4bart(y ~ x + (1 + s | half) + bart(u + v), d, weights = w, offset = o, iter = 0L)
      seen <- observe(route_of(half0, "mixed", verbose = 1L, fitter = function(z, w, X, reTrms) {
        if (2L * n_levels >= n_in) stop("fitted")
        list(beta = numeric(ncol(X)), b = numeric(nrow(reTrms$Zt)))
      }))
      expect_identical(seen$value$fallback, if (2L * n_levels >= n_in) "undefined", info = n_levels)
      expect_identical(seen$warned, character(), info = n_levels)
      if (2L * n_levels >= n_in)
        expect_identical(seen$printed, undefined_line(own_range, n_in), info = n_levels)
    }
  }
})

# the fit fails: a warning
local({
  for (fitter in list(function(...) stop("no optimum"),
                      function(z, w, X, reTrms = NULL) list(beta = rep_len(NA_real_, ncol(X))))) {
    seen <- observe(route_of(plain0, "mixed", verbose = 1L, fitter = fitter))
    expect_identical(seen$value$range, own_range)
    expect_identical(seen$value[c("route", "fallback")], list(route = "mixed", fallback = "failed"))
    expect_identical(length(seen$warned), 1L)
    expect_identical(seen$value$own, numeric(n))
    expect_identical(length(seen$printed), 1L)
  }
  seen <- observe(route_of(plain0, "lm", fitter = function(...) stop("no optimum")))
  expect_identical(seen$warned, paste0("the initial fit for the BART response range failed ",
                                       "(no optimum); the response's own range is used; ",
                                       "see 'bart_range'"))
  # estimates that are not one for every column are a failed fit, never a start
  for (fitter in list(function(z, w, X, reTrms = NULL) list(beta = numeric()),
                      function(z, w, X, reTrms = NULL) list(beta = numeric(ncol(X) - 1L)),
                      function(z, w, X, reTrms = NULL) list(beta = numeric(ncol(X)), b = 0))) {
    seen <- observe(tryCatch(route_of(plain0, "lm", fitter = fitter), error = function(e) NULL))
    expect_false(is.null(seen$value))
    expect_identical(seen$value$range, own_range)
    expect_identical(seen$value$fallback, "failed")
    expect_identical(seen$value$own, numeric(n))
    expect_identical(seen$warned, paste0("the initial fit for the BART response range failed ",
                                         "(its estimates are not of the model's size); the ",
                                         "response's own range is used; see 'bart_range'"))
  }
  # a pair calls no fit, so one that would fail says nothing
  seen <- observe(route_of(plain0, c(0, 100), fitter = function(...) stop("no optimum")))
  expect_identical(seen$value$range, c(0, 100))
  expect_identical(seen$value$own, numeric(n))
  expect_identical(seen$warned, character())
  expect_null(seen$value$fallback)
})

# the fitted range is wider than the response's own: a forest column 0.99995
# correlated with the model's own
local({
  set.seed(24L)
  n <- 300L
  near <- data.frame(x = rnorm(n), u = runif(n), v = runif(n))
  near$xnear <- near$x + 0.01 * rnorm(n)
  near$y <- 2 * near$x + 10 * sin(pi * near$u * near$v) + rnorm(n)
  near0 <- stan4bart(y ~ x + bart(xnear + u + v), near, iter = 0L)
  fit <- lm.wfit(cbind(1, near$x, near$xnear, near$u, near$v), near$y, rep_len(1, n))
  fitted_range <- range(near$y - (near$x - mean(near$x)) * fit$coefficients[[2L]])
  # PRECONDITION: the fit's own range is the wider of the two
  expect_true(diff(fitted_range) > diff(range(near$y)))

  for (bart_range in c("mixed", "lm")) {
    seen <- observe(route_of(near0, bart_range, verbose = 1L))
    expect_identical(seen$value$range, range(near$y))
    expect_identical(seen$value[c("route", "fallback")],
                     list(route = bart_range, fallback = "wider"))
    expect_identical(seen$value$info$fit, "linear")
    expect_identical(seen$value$own, numeric(n))
    expect_identical(seen$value$sigma, sd(near$y))
    expect_identical(seen$warned, character())
    expect_identical(seen$printed[2L], paste0(
      "the BART response range is the response's own, ", format(min(near$y), digits = 6L),
      " to ", format(max(near$y), digits = 6L), ": the fitted range was wider; see 'bart_range'"))
    expect_identical(observe(route_of(near0, bart_range, verbose = 0L))$printed, character())
  }
  # a pair is not bounded, and where its start's range is wider starts at zero
  route <- route_of(near0, c(-100, 100))
  expect_identical(route$range, c(-100, 100))
  expect_identical(route$own, numeric(n))
  expect_null(route$fallback)
})

# a singular fit is used as it comes
if (has_lme4) local({
  set.seed(25L)
  n <- 80L
  flat <- data.frame(g = factor(rep(1:20, 4L)), x = rnorm(n), u = runif(n))
  flat$y <- flat$x + rep(c(-1, 1, 1, -1), each = 20L) * 0.5 + rnorm(n, 0, 0.1)
  flat0 <- stan4bart(y ~ x + (1 | g) + bart(u), flat, iter = 0L)
  seen <- observe(route_of(flat0, "mixed", verbose = 1L))
  # PRECONDITION: the group variance is estimated at zero
  expect_identical(seen$value$info$theta, 0)
  expect_identical(seen$value[c("route", "fallback")], list(route = "mixed", fallback = NULL))
  expect_identical(seen$value$info$fit, "lme4")
  expect_identical(seen$warned, character())
  expect_identical(length(seen$printed), 1L)
  expect_true(diff(seen$value$range) < diff(range(flat$y)))
})

# the argument ------------------------------------------------------------

local({
  words <- "'bart_range' must be c(lower, upper), lower below upper, with a finite width"
  for (iter in c(0L, 20L)) {
    fit_with <- function(bart_range)
      stan4bart(plain, d, weights = w, offset = o, bart_range = bart_range, iter = iter,
                cores = 1L, verbose = -1L, chains = 1L, bart_args = list(n.trees = 5L))
    expect_error(fit_with("splines"), "should be one of", fixed = TRUE)
    for (bart_range in list(function(x) x, c(1, 2, 3), NA, c(NA, 1), c(2, 1), c(1, 1),
                            c(-1e308, 1e308), c(0, Inf), list(0, 1)))
      expect_error(fit_with(bart_range), words, fixed = TRUE)
  }
  # the names abbreviate, as those of 'offset_type' and 'store' do
  expect_identical(tryCatch(stan4bart:::resolve_bart_range("resp"), error = conditionMessage),
                   "response")
  expect_identical(stan4bart:::resolve_bart_range(NULL), "mixed")
  expect_identical(stan4bart:::resolve_bart_range(c(2L, 5L)), c(2, 5))
  seen <- observe(fit_short(plain, d, weights = w, offset = o, bart_range = "resp"))
  expect_identical(seen$value$range.route, "response")
  expect_identical(seen$value$range.bart, own_range)
  expect_identical(seen$warned, character())

  # 'bart' no longer abbreviates 'bart_args'
  expect_error(stan4bart(plain, d, iter = 0L, bart = list(n.trees = 5L)),
               "matches multiple formal arguments", fixed = TRUE)

  # a pair that misses the data wholly is used, with one warning
  seen <- observe(fit_short(plain, d, weights = w, offset = o, bart_range = c(1000, 1001)))
  expect_identical(length(seen$warned), 1L)
  expect_true(grepl("'bart_range' (1000, 1001) lies wholly outside the values BART is fitted to (",
                    seen$warned, fixed = TRUE))
  expect_identical(seen$value$range.bart, c(1000, 1001))
  expect_identical(seen$value$range.route, "supplied")
  expect_identical(state_pairs(seen$value), matrix(c(1000, 1001), 2L, 2L))
  # one that touches them, the response less the offset, is not warned of
  touching <- c(own_range[2L], own_range[2L] + 1)
  expect_identical(observe(route_of(plain0, touching))$warned, character())

  # rows of positive weight with one distinct value: dbarts's creation warning
  # says the scale and center come from every row, which is false under a pair
  # the user gave, for it is installed; it still stands without one. Under a
  # pair the priors scaled by the response still read every row, and one
  # warning says so, given only where a prior in the model does
  flat <- d
  flat$w <- 0
  flat$w[1:10] <- 1
  flat$y[1:10] <- 2
  seen <- observe(fit_short(plain, flat, weights = w, bart_range = c(-100, 100)))
  expect_identical(seen$value$range.route, "supplied")
  from_all <- paste0("fewer than two distinct values of the response are on rows of positive weight (10 of ",
                     n, " rows), so the priors scaled by the response take their scale from all ", n, " rows")
  expect_identical(seen$warned, from_all)
  seen <- observe(fit_short(plain, flat, weights = w, bart_range = c(-100, 100), prior = NULL))
  expect_identical(seen$warned, from_all)
  seen <- observe(fit_short(plain, flat, weights = w, bart_range = c(-100, 100), prior_aux = NULL))
  expect_identical(seen$warned, from_all)
  seen <- observe(fit_short(y ~ (1 | h) + bart(u + v), flat, weights = w, bart_range = c(-100, 100),
                            prior_aux = NULL))
  expect_identical(seen$warned, character())
  seen <- observe(fit_short(plain, flat, weights = w, bart_range = c(-100, 100), prior = NULL,
                            prior_aux = exponential(1, autoscale = FALSE)))
  expect_identical(seen$warned, character())
  # without a pair dbarts' warning is the one
  seen <- observe(fit_short(plain, flat, weights = w))
  expect_identical(sum(grepl("fewer than two distinct values of the response", seen$warned, fixed = TRUE)), 1L)

  # a binary response has no range
  d$yb <- as.double(d$y > median(d$y))
  seen <- observe(stan4bart(yb ~ x + s + bart(u + v), d, bart_range = "lm", cores = 1L,
                            verbose = -1L, chains = 2L, warmup = 10L, iter = 20L,
                            bart_args = list(n.trees = 5L, keepTrees = TRUE)))
  expect_identical(seen$warned, "'bart_range' is not used for a binary response")
  expect_null(seen$value$range.bart)
  expect_null(seen$value$range.route)
  expect_false(any(grepl("range", suppressMessages(capture.output(print(summary(seen$value)))))))
  seen <- observe(stan4bart(yb ~ x + s + bart(u + v), d, bart_range = "mixed", cores = 1L,
                            verbose = -1L, chains = 1L, warmup = 10L, iter = 20L,
                            bart_args = list(n.trees = 5L)))
  expect_identical(seen$warned, character())
})

# offset_type -------------------------------------------------------------

# an offset that replaces a part leaves the initial fit of the model without it
if (has_lme4) local({
  control <- lme4::lmerControl(check.conv.grad = "ignore", check.conv.singular = "ignore",
                               check.conv.hess = "ignore")
  parts_of <- function(oracle) {
    effects <- lme4::ranef(oracle)$g
    effects <- effects[match(as.character(d$g), rownames(effects)), 1L]
    effects[is.na(effects)] <- 0
    list(fixed = (d$x - mean(d$x)) * lme4::fixef(oracle)[["x"]], random = effects)
  }
  whole <- parts_of(lme4::lmer(y ~ x + u + v + (1 | g), d[rows_in, ], weights = w, offset = o,
                               control = control))
  random <- lme4::ranef(lme4::lmer(y ~ u + v + (1 | g), d[rows_in, ], weights = w, offset = o,
                                   control = control))$g
  random <- random[match(as.character(d$g), rownames(random)), 1L]
  random[is.na(random)] <- 0
  fixed <- (d$x - mean(d$x)) * coef(lm(y ~ x + u + v, d[rows_in, ], weights = w, offset = o))[["x"]]
  expected <- list(default = d$y - d$o - whole$fixed - whole$random,
                   fixef = d$y - d$o - random,
                   ranef = d$y - d$o - fixed)
  for (offset_type in names(expected)) {
    fit0 <- stan4bart(y ~ x + (1 | g) + bart(u + v), d, weights = w, offset = o,
                      offset_type = offset_type, iter = 0L)
    route <- route_of(fit0, "mixed")
    pair <- range(expected[[offset_type]][rows_in])
    expect_true(all(abs(route$range - pair) < 1e-6 * diff(pair)), info = offset_type)
    expect_equal(route$sigma, sd(expected[[offset_type]][rows_in]), tolerance = 1e-6,
                 info = offset_type)
    expect_null(route$fallback, info = offset_type)
  }
  # PRECONDITION: the three ranges differ
  expect_identical(anyDuplicated(vapply(expected, function(v) diff(range(v[rows_in])), 0)), 0L)
})
local({
  # "parametric": the offset stands for the whole parametric part, and nothing
  # is fitted
  fit0 <- stan4bart(mixed, d, weights = w, offset = o, offset_type = "parametric", iter = 0L)
  seen <- observe(route_of(fit0, "mixed", verbose = 1L, fitter = function(...) stop("fitted")))
  expect_identical(seen$value$range, own_range)
  expect_identical(seen$value[c("route", "fallback")], list(route = "mixed", fallback = NULL))
  expect_identical(seen$value$info$fit, "none")
  expect_identical(c(seen$warned, seen$printed), character())
  # nor where it stands for the forest, whose range is then the response's own
  fit0 <- stan4bart(mixed, d, weights = w, offset = o, offset_type = "bart", iter = 0L)
  seen <- observe(route_of(fit0, "mixed", verbose = 1L, fitter = function(...) stop("fitted")))
  expect_identical(seen$value$range, range(d$y[rows_in]))
  expect_identical(c(seen$warned, seen$printed), character())
  # with no offset the type does nothing
  fit0 <- stan4bart(plain, d, weights = w, offset_type = "parametric", iter = 0L)
  expect_identical(route_of(fit0, "lm")$info$fit, "linear")
})

# installing the range ----------------------------------------------------

# the made-up response holds the lower end once, on the first row of positive
# weight, and a sampler given it lands on the pair exactly
local({
  n <- 40L
  pair <- c(-3.25, 17.5)
  set.seed(26L)
  x <- matrix(runif(n * 2L), n)
  y <- 10 * x[, 1L] + rnorm(n)
  weights <- list(even = rep_len(c(1, 0), n), odd = rep_len(c(0, 1), n),
                  two = replace(numeric(n), c(17L, 31L), 2), absent = NULL)
  for (name in names(weights)) {
    w <- weights[[name]]
    first <- if (is.null(w)) 1L else which(w > 0)[1L]
    made <- stan4bart:::bart_range_vector(pair, w, n)
    expect_identical(which(made == pair[1L]), first, info = name)
    expect_identical(made[-first], rep_len(pair[2L], n - 1L), info = name)

    # the data object warns of rows held out by a weight of 0, which is the case here
    data <- suppressWarnings(if (is.null(w)) dbarts::dbartsData(y ~ x) else dbarts::dbartsData(y ~ x, weights = w))
    control <- dbarts::dbartsControl(n.chains = 1L, n.samples = 1L, n.burn = 0L, n.thin = 1L,
                                     n.threads = 1L, updateState = FALSE)
    spec <- dbarts::dbartsSpec(data = data, control = control, family = gaussian(sigma = fixed(1)))
    sampler <- new("dbartsSampler", spec$control, spec$model, spec$data)
    stan4bart:::install_bart_range(sampler, pair)
    leaf_prior <- sampler$getLeafPrior()
    expect_identical(leaf_prior$response.scale, pair[2L] - pair[1L], info = name)
    expect_identical(leaf_prior$response.shift, mean(pair), info = name)
    expect_identical(unname(model.response(model.frame(sampler$data))), y, info = name)
  }
})

# fewer than two rows of positive weight: the install holds the range with the
# weights unchanged afterwards and raises no warning
local({
  n <- 40L
  pair <- c(-3.25, 17.5)
  set.seed(27L)
  x <- matrix(runif(n * 2L), n)
  y <- 10 * x[, 1L] + rnorm(n)
  for (positive in list(9L, integer())) {
    w <- replace(numeric(n), positive, 2)
    data <- suppressWarnings(dbarts::dbartsData(y ~ x, weights = w))
    control <- dbarts::dbartsControl(n.chains = 1L, n.samples = 1L, n.burn = 0L, n.thin = 1L,
                                     n.threads = 1L, updateState = FALSE)
    # creation itself warns on the slice's dbarts of rows in holding one value
    spec <- suppressWarnings(dbarts::dbartsSpec(data = data, control = control,
                                                family = gaussian(sigma = fixed(1))))
    sampler <- suppressWarnings(new("dbartsSampler", spec$control, spec$model, spec$data))
    warned <- 0L
    withCallingHandlers(stan4bart:::install_bart_range(sampler, pair),
                        warning = function(w) { warned <<- warned + 1L; invokeRestart("muffleWarning") })
    leaf_prior <- sampler$getLeafPrior()
    expect_identical(leaf_prior$response.scale, pair[2L] - pair[1L], info = length(positive))
    expect_true(abs(leaf_prior$response.shift - mean(pair)) <= 4 * .Machine$double.eps * 17.5,
                info = length(positive))
    expect_identical(model.weights(model.frame(sampler$data)), w, info = length(positive))
    expect_identical(unname(model.response(model.frame(sampler$data))), y, info = length(positive))
    expect_identical(warned, 0L, info = length(positive))
  }
  # and a whole fit with a supplied pair
  set.seed(28L)
  fd <- data.frame(x = rnorm(n), u = runif(n), v = runif(n), y = rnorm(n))
  fw <- replace(numeric(n), 5L, 1)
  fit <- suppressWarnings(fit_short(y ~ x + bart(u + v), fd, weights = fw, bart_range = pair))
  expect_identical(fit$range.bart, pair)
})

# every chain is put on the one range and holds it through warmup
local({
  held <- function(fit, pair, chains = 2L) {
    expect_identical(fit$range.bart, pair)
    expect_identical(state_pairs(fit), matrix(pair, 2L, chains))
    leaf_prior <- stan4bart:::getBartSampler(fit)$getLeafPrior()
    expect_identical(leaf_prior$response.scale, pair[2L] - pair[1L])
    expect_true(abs(leaf_prior$response.shift - mean(pair)) <= 1e-12)
  }
  # a pair far from the data's own, on weights with zeros and an offset
  pair <- c(-150.5, 300.25)
  held(fit_short(mixed, d, weights = w, offset = o, bart_range = pair), pair)
  # and an estimated one
  held(fit_short(mixed, d, weights = w, offset = o, bart_range = "lm"), route_of(mixed0, "lm")$range)
  if (has_lme4)
    held(fit_short(mixed, d, weights = w, offset = o), route_of(mixed_read, "mixed")$range)
  # on two workers each worker's sampler is put on the pair
  held(fit_short(mixed, d, weights = w, offset = o, bart_range = pair, cores = 2L), pair)
  if (at_home()) {
    held(fit_short(mixed, d, weights = w, offset = o, bart_range = pair, chains = 3L, cores = 2L),
         pair, 3L)
    if (has_lme4)
      held(fit_short(mixed, d, weights = w, offset = o, chains = 3L, cores = 2L),
           route_of(mixed_read, "mixed")$range, 3L)
  }
})

# a response in the tens of thousands whose range spans more than a factor of
# two: the difference of the pair's ends is then not exact, and the middle
# dbarts forms from it sits a unit in the last place from (lower + upper) / 2
local({
  set.seed(664L)
  n <- 80L
  big <- data.frame(g = factor(sample(8L, n, TRUE)), x = rnorm(n), u = runif(n), v = runif(n))
  big$y <- 40000 + 3000 * (4 * big$x + 8 * sin(pi * big$u * big$v) + rnorm(8L)[big$g] + rnorm(n))
  expect_true(min(big$y) > 1e4 && max(big$y) > 2 * min(big$y))
  big0 <- stan4bart(y ~ x + (1 | g) + bart(u + v), big, iter = 0L)
  reload <- function(fit) {
    file <- tempfile(fileext = ".rds")
    on.exit(unlink(file))
    saveRDS(fit, file)
    readRDS(file)
  }
  rounded <- logical()
  for (bart_range in c(if (has_lme4) "mixed", "lm", "response")) {
    pair <- route_of(big0, bart_range)$range
    expect_true(pair[1L] > 1e4 && pair[2L] > 2 * pair[1L], info = bart_range)
    fit <- tryCatch(fit_short(y ~ x + (1 | g) + bart(u + v), big, bart_range = bart_range),
                    error = conditionMessage)
    expect_inherits(fit, "stan4bartFit", info = bart_range)
    if (!inherits(fit, "stan4bartFit")) next
    expect_identical(fit$range.bart, pair, info = bart_range)
    expect_identical(state_pairs(fit), matrix(pair, 2L, 2L), info = bart_range)
    stored <- extract(fit, "indiv.bart", combine_chains = FALSE)
    # the restore of the saved fit
    saved <- reload(fit)
    leaf_prior <- stan4bart:::getBartSampler(saved)$getLeafPrior()
    expect_identical(leaf_prior$response.scale, pair[2L] - pair[1L], info = bart_range)
    # the sampler's middle is within rounding of the pair's
    rounded <- c(rounded, abs(leaf_prior$response.shift - mean(pair)) > 1e-12)
    expect_true(abs(leaf_prior$response.shift - mean(pair)) <=
                  2 * .Machine$double.eps * pair[2L], info = bart_range)
    expect_equal(predict(saved, big, type = "indiv.bart", combine_chains = FALSE), stored,
                 tolerance = 1e-10, check.attributes = FALSE, info = bart_range)
  }
  # PRECONDITION: on some range the sampler's middle is not within 1e-12 of
  # the pair's, so a restore reads it relative to the pair's size; which range
  # rounds depends on the platform's arithmetic
  expect_true(any(rounded))
})

# the read-back refuses a sampler that is not on the pair: its width not the
# pair's exactly, or its middle further off than rounding puts it
local({
  n <- 40L
  set.seed(26L)
  x <- matrix(runif(n * 2L), n)
  y <- 10 * x[, 1L] + rnorm(n)
  data <- dbarts::dbartsData(y ~ x)
  control <- dbarts::dbartsControl(n.chains = 1L, n.samples = 1L, n.burn = 0L, n.thin = 1L,
                                   n.threads = 1L, updateState = FALSE)
  spec <- dbarts::dbartsSpec(data = data, control = control, family = gaussian(sigma = fixed(1)))
  real <- new("dbartsSampler", spec$control, spec$model, spec$data)
  # a stand-in that takes the calls and reports what it is told to
  stand_in <- function(scale, shift)
    list(data = real$data, setResponse = function(...) invisible(NULL),
         getLeafPrior = function() list(response.scale = scale, response.shift = shift))
  pair <- c(12345.678, 98765.4321)
  width <- pair[2L] - pair[1L]
  ulp <- 2^(floor(log2(mean(pair))) - 52)
  words <- "internal error: the BART response range was not installed"
  expect_silent(stan4bart:::install_bart_range(stand_in(width, mean(pair)), pair))
  expect_silent(stan4bart:::install_bart_range(stand_in(width, mean(pair) + ulp), pair))
  expect_silent(stan4bart:::install_bart_range(stand_in(width, mean(pair) - ulp), pair))
  expect_error(stan4bart:::install_bart_range(stand_in(width, mean(pair) + 16 * ulp), pair), words,
               fixed = TRUE)
  expect_error(stan4bart:::install_bart_range(stand_in(width, mean(pair) - 16 * ulp), pair), words,
               fixed = TRUE)
  expect_error(stan4bart:::install_bart_range(stand_in(width * (1 + 2^-52), mean(pair)), pair),
               words, fixed = TRUE)
  expect_error(stan4bart:::install_bart_range(stand_in(width, NA_real_), pair), words, fixed = TRUE)
  # and a real sampler left where its creation put it is refused
  expect_error(stan4bart:::install_bart_range(
    stand_in(real$getLeafPrior()$response.scale, real$getLeafPrior()$response.shift), pair),
    words, fixed = TRUE)

  # the room for rounding is that of the pair's larger end: a pair with one
  # end near zero has its middle, a unit in the last place off, accepted
  pair <- c(1e-6, 54321.5)
  width <- pair[2L] - pair[1L]
  ulp <- 2^(floor(log2(mean(pair))) - 52)
  expect_silent(stan4bart:::install_bart_range(stand_in(width, mean(pair) + ulp), pair))
  expect_silent(stan4bart:::install_bart_range(stand_in(width, mean(pair) - ulp), pair))
  expect_error(stan4bart:::install_bart_range(stand_in(width, mean(pair) + 16 * ulp), pair), words,
               fixed = TRUE)
  # a pair whose ends sum past the largest double is read back as any other
  pair <- c(1e308, 1.5e308)
  width <- pair[2L] - pair[1L]
  expect_false(is.finite(pair[1L] + pair[2L]))
  expect_silent(stan4bart:::install_bart_range(stand_in(width, width * 0.5 + pair[1L]), pair))
  expect_error(stan4bart:::install_bart_range(stand_in(width, pair[1L]), pair), words, fixed = TRUE)
})

# the binary start --------------------------------------------------------

start_of <- function(object, ...) stan4bart:::binary_start(stan4bart:::sampled_model(object), ...)
set.seed(27L)
d$yb <- as.double(2 * d$x - 0.5 * d$s + effects[d$g, 1L] / 2 + d$o + rnorm(n) > 0)
# 0/1 weights name the rows in
d$a <- as.double(seq_len(n) %% 5L != 0L)
d$a[d$g == "4"] <- 0
rows_b <- d$a > 0
binary <- yb ~ x + s + (1 | g) + bart(u + v)
binary0 <- stan4bart(binary, d, weights = a, offset = o, iter = 0L)
binary_plain0 <- stan4bart(yb ~ x + s + bart(u + v), d, weights = a, offset = o, iter = 0L)
lme4_words <- paste0("lme4 is not installed, so the binary fit starts from a probit regression ",
                     "on the fixed effects alone; install lme4 to start from the mixed model")

# with lme4 the start is the model's own part of glmer's fit over the rows in,
# on the scale of the linear predictor
if (has_lme4) local({
  control <- lme4::glmerControl(check.conv.grad = "ignore", check.conv.singular = "ignore",
                                check.conv.hess = "ignore")
  oracle <- lme4::glmer(yb ~ x + s + (1 | g), d[rows_b, ], family = binomial("probit"),
                        offset = o, control = control)
  fixed <- lme4::fixef(oracle)
  effects <- lme4::ranef(oracle)$g
  effects <- effects[match(as.character(d$g), rownames(effects)), 1L]
  expect_true(anyNA(effects))
  effects[is.na(effects)] <- 0
  own <- (d$x - mean(d$x)) * fixed[["x"]] + (d$s - mean(d$s)) * fixed[["s"]] + effects

  seen <- observe(start_of(binary0, verbose = 1L))
  # both run lme4's two stages on the same pieces; they agree to the
  # optimizer's tolerance (its second stage stops at an absolute change of
  # 1e-5), not to the bit, since a BLAS whose rounding depends on the call
  # moves where each stops; here and below a wrong start is 0.07 or more away
  expect_true(max(abs(seen$value - own)) < 1e-4)
  expect_identical(c(seen$warned, seen$printed), character())
  # glmer's linear predictor less the offset and the intercept terms
  intercept <- fixed[[1L]] + mean(d$x) * fixed[["x"]] + mean(d$s) * fixed[["s"]]
  expect_true(max(abs(seen$value[rows_b] -
                      (predict(oracle, type = "link") - d$o[rows_b] - intercept))) < 1e-4)
  # PRECONDITION: no start on the scale of a probability reaches these
  expect_true(min(seen$value) < -0.5 && max(seen$value) > 1.5)
  # lme4 is given copies of what it writes into
  expect_identical(binary0$reTrms$theta, 1)
  expect_identical(start_of(binary0), seen$value)

  # a mixed model that fails: a warning, and a start of zero
  seen <- observe(start_of(binary0, fitter = function(...) stop("no optimum")))
  expect_identical(seen$value, numeric(n))
  expect_identical(seen$warned, paste0("the initial fit for the binary response failed ",
                                       "(no optimum); the fit starts from zero"))
})

# without lme4 it is the probit regression on the fixed columns, with a
# warning where the model has random terms
local({
  fit <- suppressWarnings(glm.fit(cbind(1, d$x, d$s)[rows_b, ], d$yb[rows_b],
                                  offset = d$o[rows_b], family = binomial("probit")))
  own <- (d$x - mean(d$x)) * fit$coefficients[[2L]] + (d$s - mean(d$s)) * fit$coefficients[[3L]]
  # PRECONDITION: the regression is one to start from
  expect_true(fit$converged && max(abs(fit$coefficients)) < 5)

  seen <- without_lme4(observe(start_of(binary0, verbose = 1L)))
  expect_true(max(abs(seen$value - own)) < 1e-10)
  expect_identical(seen$warned, lme4_words)
  expect_identical(seen$printed, character())
  expect_true(min(seen$value) < -0.5 && max(seen$value) > 1.5)

  # a model with no random term never uses lme4
  for (expr in list(quote(start_of(binary_plain0)), quote(without_lme4(start_of(binary_plain0))))) {
    seen <- observe(eval(expr))
    expect_true(max(abs(seen$value - own)) < 1e-10)
    expect_identical(seen$warned, character())
  }

  # the rows the weights leave out are not read
  flipped <- binary_plain0
  flipped$y[!rows_b] <- 1 - flipped$y[!rows_b]
  expect_identical(start_of(flipped), start_of(binary_plain0))

  # random terms alone: the regression has the intercept alone, which is not
  # part of the start
  alone0 <- stan4bart(yb ~ (1 | g) + bart(u + v), d, weights = a, offset = o, iter = 0L)
  seen <- without_lme4(observe(start_of(alone0)))
  expect_identical(seen$value, numeric(n))
  expect_identical(seen$warned, lme4_words)

  # an offset that stands for the whole parametric part: nothing is fitted
  parametric0 <- stan4bart(binary, d, weights = a, offset = o, offset_type = "parametric",
                           iter = 0L)
  seen <- observe(start_of(parametric0, fitter = function(...) stop("fitted")))
  expect_identical(seen$value, numeric(n))
  expect_identical(seen$warned, character())
})

# a separated response: glm.fit reports fitted probabilities of 0 or 1, and
# the start is zero
local({
  separated <- d
  separated$yb <- as.double(separated$x > 0)
  separated0 <- stan4bart(yb ~ x + s + bart(u + v), separated, iter = 0L)
  fit <- suppressWarnings(glm.fit(cbind(1, separated$x, separated$s), separated$yb,
                                  family = binomial("probit")))
  # PRECONDITION: the regression's own coefficients are not a start
  expect_true(abs(fit$coefficients[[2L]]) > 20)
  seen <- observe(start_of(separated0, verbose = 1L))
  expect_identical(seen$value, numeric(n))
  expect_identical(seen$warned, character())
  expect_identical(seen$printed, paste0("the initial probit regression did not converge or fits a ",
                                        "probability of 0 or 1, so the fit starts from zero"))
  expect_identical(observe(start_of(separated0, verbose = 0L))$printed, character())
})

# a logit fit starts from the same fits with the logit link
binary_logit0 <- stan4bart(binary, d, family = binomial, weights = a, offset = o, iter = 0L)
binary_logit_plain0 <- stan4bart(yb ~ x + s + bart(u + v), d, family = binomial, weights = a, offset = o,
                                 iter = 0L)
if (has_lme4) local({
  control <- lme4::glmerControl(check.conv.grad = "ignore", check.conv.singular = "ignore",
                                check.conv.hess = "ignore")
  oracle <- lme4::glmer(yb ~ x + s + (1 | g), d[rows_b, ], family = binomial, offset = o,
                        control = control)
  intercept <- lme4::fixef(oracle)[[1L]] + mean(d$x) * lme4::fixef(oracle)[["x"]] +
    mean(d$s) * lme4::fixef(oracle)[["s"]]
  seen <- observe(start_of(binary_logit0, verbose = 1L))
  expect_true(max(abs(seen$value[rows_b] -
                      (predict(oracle, type = "link") - d$o[rows_b] - intercept))) < 1e-4)
  expect_identical(c(seen$warned, seen$printed), character())
  # PRECONDITION: the probit start is far from it
  expect_true(max(abs(seen$value - start_of(binary0))) > 0.3)
})
local({
  fit <- suppressWarnings(glm.fit(cbind(1, d$x, d$s)[rows_b, ], d$yb[rows_b],
                                  offset = d$o[rows_b], family = binomial()))
  own <- (d$x - mean(d$x)) * fit$coefficients[[2L]] + (d$s - mean(d$s)) * fit$coefficients[[3L]]
  expect_true(fit$converged && max(abs(fit$coefficients)) < 5)
  seen <- observe(start_of(binary_logit_plain0))
  expect_true(max(abs(seen$value - own)) < 1e-10)
  seen <- without_lme4(observe(start_of(binary_logit0)))
  expect_true(max(abs(seen$value - own)) < 1e-10)
  expect_identical(seen$warned, sub("probit", "logistic", lme4_words))
  # PRECONDITION: the probit regression's start is far from it
  expect_true(max(abs(own - start_of(binary_plain0))) > 0.3)

  separated <- d
  separated$yb <- as.double(separated$x > 0)
  separated0 <- stan4bart(yb ~ x + s + bart(u + v), separated, family = binomial, iter = 0L)
  seen <- observe(start_of(separated0, verbose = 1L))
  expect_identical(seen$value, numeric(n))
  expect_identical(seen$printed, paste0("the initial logistic regression did not converge or fits a ",
                                        "probability of 0 or 1, so the fit starts from zero"))
})

# what stan4bart() hands the chains is that start
local({
  start <- start_of(binary_plain0)
  direct <- stan4bart:::stan4bart_fit(binary_plain0, binary_plain0$family, start, 1, NULL,
                                      -1L, 20L, 10L, 1L, 2L, 1L, 2L, 5L, TRUE, FALSE, NULL, NULL,
                                      NULL, list(n.trees = 5L), environment())
  fit <- stan4bart(yb ~ x + s + bart(u + v), d, weights = a, offset = o, cores = 1L,
                   verbose = -1L, chains = 2L, warmup = 10L, iter = 20L, seed = 5L,
                   bart_args = list(n.trees = 5L))
  for (i in 1:2)
    expect_identical(unname(fit$parametric[, , i]), unname(direct[[i]]$sample$parametric))
})

# a formula held in a variable fits, for both families, and the initial fit
# prints nothing
local({
  for (formula in list(mixed, binary)) {
    seen <- observe(stan4bart(formula, d, cores = 1L, verbose = -1L, chains = 1L, warmup = 5L,
                              iter = 10L, bart_args = list(n.trees = 5L)))
    expect_inherits(seen$value, "stan4bartFit")
    expect_identical(seen$printed, character())
    expect_identical(length(seen$warned), if (has_lme4) 0L else 1L)
  }
})

# the bound, the lines and the record, once more -----------------------------

# an estimated range from lme4's fit is bounded as the linear fit's is
if (has_lme4) local({
  set.seed(25L)
  n <- 300L
  near <- data.frame(g = factor(sample(10L, n, TRUE)), x = rnorm(n), u = runif(n), v = runif(n))
  near$xnear <- near$x + 0.01 * rnorm(n)
  near$y <- 2 * near$x + 10 * sin(pi * near$u * near$v) + rnorm(10L)[near$g] + rnorm(n)
  near0 <- stan4bart(y ~ x + (1 | g) + bart(xnear + u + v), near, iter = 0L)
  oracle <- lme4::lmer(y ~ x + xnear + u + v + (1 | g), near,
                       control = lme4::lmerControl(check.conv.grad = "ignore",
                                                   check.conv.singular = "ignore",
                                                   check.conv.hess = "ignore"))
  own <- (near$x - mean(near$x)) * lme4::fixef(oracle)[["x"]] +
    lme4::ranef(oracle)$g[as.character(near$g), 1L]
  # PRECONDITION: lme4's fitted range is the wider of the two
  expect_true(diff(range(near$y - own)) > diff(range(near$y)))

  seen <- observe(route_of(near0, "mixed", verbose = 1L))
  expect_identical(seen$value$range, range(near$y))
  expect_identical(seen$value[c("route", "fallback")], list(route = "mixed", fallback = "wider"))
  expect_identical(seen$value$info$fit, "lme4")
  expect_identical(seen$value$own, numeric(n))
  expect_identical(seen$value$sigma, sd(near$y))
  expect_identical(seen$warned, character())
  expect_identical(seen$printed, c(
    paste0("estimating the BART response range by a linear mixed model (lme4) on ", n,
           " rows and 5 fixed columns; see 'bart_range'"),
    paste0("the BART response range is the response's own, ", format(min(near$y), digits = 6L),
           " to ", format(max(near$y), digits = 6L), ": the fitted range was wider; see 'bart_range'")))
  fit <- fit_short(y ~ x + (1 | g) + bart(xnear + u + v), near)
  expect_identical(fit$range.bart, range(near$y))
  expect_identical(fit$range.fallback, "wider")
  expect_identical(state_pairs(fit), matrix(range(near$y), 2L, 2L))
})

# the bound is the response's own range over the rows in: rows of weight zero
# widen neither side of the comparison
local({
  set.seed(24L)
  n <- 300L
  near <- data.frame(x = rnorm(n), u = runif(n), v = runif(n), w = 1)
  near$xnear <- near$x + 0.01 * rnorm(n)
  near$y <- 2 * near$x + 10 * sin(pi * near$u * near$v) + rnorm(n)
  out <- c(11L, 77L)
  near$w[out] <- 0
  near$y[out] <- near$y[out] + c(-1000, 1000)
  rows_in <- near$w > 0
  near0 <- stan4bart(y ~ x + bart(xnear + u + v), near, weights = w, iter = 0L)
  fit <- lm.wfit(cbind(1, near$x, near$xnear, near$u, near$v)[rows_in, ], near$y[rows_in],
                 near$w[rows_in])
  width <- diff(range((near$y - (near$x - mean(near$x)) * fit$coefficients[[2L]])[rows_in]))
  # PRECONDITION: the fitted width lies between the response's own over the
  # rows in and over every row
  expect_true(width > diff(range(near$y[rows_in])) && width < diff(range(near$y)))
  route <- route_of(near0, "lm")
  expect_identical(route$fallback, "wider")
  expect_identical(route$range, range(near$y[rows_in]))
})

# the lines: the estimating line names lme4 for the mixed fit alone, and a
# pair prints nothing
local({
  seen <- observe(route_of(plain0, "mixed", verbose = 1L))
  expect_identical(seen$printed, paste("estimating the BART response range by a linear model on",
                                       sum(rows_in), "rows and 6 fixed columns; see 'bart_range'"))
  if (has_lme4) {
    seen <- observe(route_of(mixed0, "mixed", verbose = 1L))
    expect_identical(seen$printed, paste("estimating the BART response range by a linear mixed",
                                         "model (lme4) on", sum(rows_in),
                                         "rows and 6 fixed columns; see 'bart_range'"))
  }
  for (fit0 in list(plain0, mixed0)) {
    seen <- observe(route_of(fit0, c(0, 100), verbose = 1L))
    expect_identical(c(seen$printed, seen$warned), character())
  }
})

# a model with no random term records the route asked for, "mixed", and that
# its fit was linear
local({
  seen <- without_lme4(observe(fit_short(plain, d, weights = w, offset = o)))
  expect_identical(seen$warned, character())
  expect_identical(seen$value$range.route, "mixed")
  expect_null(seen$value$range.fallback)
  expect_identical(seen$value$range.info$fit, "linear")
  expect_identical(seen$value$range.bart, route_of(plain0, "lm")$range)
})

# a pair is warned of where it misses the values on the rows in, whatever
# the rows of weight zero hold
local({
  pair <- own_range[2L] + c(5, 10)
  # PRECONDITION: a row of weight zero lies above the pair
  expect_true(max(d$y - d$o) > pair[2L] && max((d$y - d$o)[rows_in]) < pair[1L])
  seen <- observe(route_of(plain0, pair))
  expect_identical(length(seen$warned), 1L)
  expect_true(startsWith(seen$warned, "'bart_range' ("))
  expect_identical(seen$value$range, pair)
})

# an offset that is zero on every row is no offset where it is added, and still
# replaces the part it names
local({
  d$z0 <- 0
  for (fit0 in list(plain0, mixed0)) {
    formula <- if (length(fit0$reTrms) > 0L) mixed else plain
    reference <- route_of(stan4bart(formula, d, weights = w, iter = 0L), "lm")
    expect_identical(reference$info$fit, "linear")
    zero0 <- stan4bart(formula, d, weights = w, offset = z0, iter = 0L)
    expect_identical(route_of(zero0, "lm")[c("range", "own", "sigma", "info")],
                     reference[c("range", "own", "sigma", "info")])
    for (offset_type in c("fixef", "bart", "parametric")) {
      zero0 <- stan4bart(formula, d, weights = w, offset = z0, offset_type = offset_type, iter = 0L)
      expect_identical(route_of(zero0, "lm")$own, numeric(n), info = offset_type)
    }
  }
})

# a forest factor's nesting in a grouping factor is judged on the rows in
local({
  set.seed(28L)
  d$fine <- factor(paste(d$g, sample(2L, n, TRUE)))
  # on one row of weight zero the factor's level belongs to another group
  out <- which(!rows_in & d$g != d$g[1L])[1L]
  d$fine[out] <- d$fine[1L]
  # PRECONDITION: nested over the rows in, and not over every row
  nested <- function(rows) all(tapply(as.integer(d$g)[rows], droplevels(d$fine[rows]),
                                      function(group) length(unique(group)) == 1L))
  expect_true(nested(rows_in) && !nested(seq_len(n)))
  fine0 <- stan4bart(y ~ x + (1 | g) + bart(u + fine), d, weights = w, offset = o, iter = 0L)
  columns <- stan4bart:::range_fixed_block(fine0, which(rows_in), d$w[rows_in])
  expect_identical(columns$left.out, "fine")
  expect_identical(columns$added, "u")
})

# lme4's and the optimizer's complaints change nothing and are not passed on
local({
  loud <- function(z, w, X, reTrms = NULL) {
    warning("an optimizer's complaint")
    message("boundary (singular) fit")
    stan4bart:::range_fit(z, w, X, reTrms)
  }
  for (fit0 in c(list(plain0), if (has_lme4) list(mixed0))) {
    seen <- observe(suppressMessages(route_of(fit0, "mixed", fitter = loud)))
    expect_identical(seen$warned, character())
    expect_null(seen$value$fallback)
    heard <- character()
    withCallingHandlers(route_of(fit0, "mixed", fitter = loud), message = function(m) {
      heard <<- c(heard, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
    expect_identical(heard, character())
    expect_identical(seen$value$range, route_of(fit0, "mixed")$range)
  }
})
# group effects a million times the noise: where lme4's optimizer warns of
# roundoff its estimates are used as they come. At home only, and only where
# the fit itself warns: whether an optimizer ends there in a warning is its
# own affair, and differs by platform.
if (has_lme4 && at_home()) local({
  set.seed(26L)
  n <- 80L
  far <- data.frame(g = factor(rep(1:40, each = 2L)), x = rnorm(n), u = runif(n))
  far$y <- as.numeric(far$g) * 1e6 + rnorm(n) * 1e-6
  far0 <- stan4bart(y ~ x + (1 | g) + bart(u), far, iter = 0L)
  heard <- character()
  rows <- stan4bart:::initial_fit_rows(far0)
  columns <- stan4bart:::range_fixed_block(far0, rows$rows_in, rows$w)
  withCallingHandlers(
    stan4bart:::range_fit(rows$target, rows$w, columns$X,
                          stan4bart:::range_cut_reTrms(far0$reTrms, rows$rows_in)),
    warning = function(w) {
      heard <<- c(heard, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  if (length(heard) > 0L) {
    seen <- observe(route_of(far0, "mixed", verbose = 1L))
    expect_identical(seen$warned, character())
    expect_identical(length(seen$printed), 1L)
    expect_identical(seen$value[c("route", "fallback")], list(route = "mixed", fallback = NULL))
    expect_identical(seen$value$info$fit, "lme4")
  }
})

# what the C++ creation hands the forest --------------------------------------

# With a user offset beside it, the forest's first offset is the offset plus
# the model's own part, and its first residual standard deviation the spread
# of what is left: a sampler given those through dbarts's own methods, both
# computed here, ends its first sweep in the state the creation leaves.
local({
  captured <- NULL
  invisible(suppressMessages(trace("stan4bart_fit_chains", where = asNamespace("stan4bart"),
                                   print = FALSE,
                                   tracer = function() captured <<- as.list(parent.frame()))))
  fit <- tryCatch(stan4bart(y ~ x + bart(u + v), d, weights = w, offset = o, bart_range = "lm",
                            cores = 1L, verbose = -1L, chains = 1L, warmup = 2L, iter = 4L,
                            seed = 5L, bart_args = list(n.trees = 5L)),
                  finally = invisible(suppressMessages(
                    untrace("stan4bart_fit_chains", where = asNamespace("stan4bart")))))
  expect_inherits(fit, "stan4bartFit")
  expect_true(is.list(captured))

  block <- cbind(1, d$x, d$u, d$v)
  coefficients <- lm.wfit(block[rows_in, ], (d$y - d$o)[rows_in], d$w[rows_in])$coefficients
  own <- (d$x - mean(d$x)) * coefficients[[2L]]
  sigma <- sd((d$y - d$o - own)[rows_in])
  pair <- range((d$y - d$o - own)[rows_in])
  # PRECONDITION: neither starting value is the one a creation that dropped it
  # would use
  expect_true(sd(own) > 1 && abs(sigma - 1) > 0.5)

  created <- function(by_cpp, first_offset = d$o + own, first_sigma = sigma) {
    set.seed(31L)
    sampler <- new("dbartsSampler", captured$control.bart, captured$model.bart, captured$data.bart)
    stan4bart:::install_bart_range(sampler, pair)
    if (by_cpp) {
      control.stan <- captured$control.stan
      control.stan$seed <- 99L
      handle <- .Call(stan4bart:::C_stan4bart_create, sampler$getPointer(), captured$control.bart,
                      captured$data.stan, control.stan, captured$control.common)
    } else {
      sampler$setOffset(first_offset, updateScale = FALSE, updateState = FALSE)
      sampler$setSigma(first_sigma, updateState = FALSE)
      sampler$sampleTreesFromPrior(updateState = FALSE)
      sampler$run(0L, 1L, updateState = FALSE)
    }
    sampler$storeState()
    sampler$state[[1L]][c("forests", "fit.scale", "rng.state")]
  }
  by_cpp <- created(TRUE)
  expect_identical(by_cpp$fit.scale, pair)
  expect_identical(by_cpp, created(FALSE))
  # PRECONDITION: the state tells both starting values
  expect_false(identical(by_cpp$forests, created(FALSE, first_offset = d$o)$forests))
  expect_false(identical(by_cpp$forests, created(FALSE, first_sigma = 1)$forests))

  # A C++ exception let out at an entry point is an R error, and R goes on:
  # the parametric model refuses, at creation, a coefficient prior it does
  # not know, which stan4bart() itself never hands it.
  refused <- captured$data.stan
  # PRECONDITION: the creation above took a prior it holds
  expect_true(refused$prior_dist %in% 0:2)
  refused$prior_dist <- 8L
  control.stan <- captured$control.stan
  control.stan$seed <- 99L
  sampler <- new("dbartsSampler", captured$control.bart, captured$model.bart, captured$data.bart)
  expect_error(.Call(stan4bart:::C_stan4bart_create, sampler$getPointer(), captured$control.bart,
                     refused, control.stan, captured$control.common),
               "unsupported beta prior_dist", fixed = TRUE)
})

# a constant response -------------------------------------------------------

local({
  set.seed(30L)
  n <- 60L
  flat <- data.frame(x = rnorm(n), u = runif(n), y = 5, w = rep_len(c(1, 1, 0), n))
  flat$part <- ifelse(flat$w > 0, 5, 5 + flat$x)
  reload <- function(fit) {
    file <- tempfile(fileext = ".rds")
    on.exit(unlink(file))
    saveRDS(fit, file)
    readRDS(file)
  }
  replays <- function(fit) {
    stored <- extract(fit, "indiv.bart", combine_chains = FALSE)
    saved <- reload(fit)
    expect_silent(stan4bart:::getBartSampler(saved))
    expect_equal(predict(saved, flat, type = "indiv.bart", combine_chains = FALSE), stored,
                 tolerance = 1e-10, check.attributes = FALSE)
    expect_false(any(grepl("BART response range",
                           suppressMessages(capture.output(print(summary(fit)))))))
  }

  # the default prior on the residual standard deviation is scaled by the
  # response's, which is zero: the call stops, in words, and R goes on
  seen <- observe(tryCatch(fit_short(y ~ x + bart(u), flat), error = conditionMessage))
  expect_identical(seen$value, paste0("the response is constant: the prior on the residual ",
                                      "standard deviation is scaled by the response's standard ",
                                      "deviation, which is zero; give it a scale, as in ",
                                      "prior_aux = exponential(1)"))

  # under a prior of a stated scale it fits: BART's own warning for a constant
  # response stands, no range is installed, and a restore installs none
  seen <- observe(tryCatch(fit_short(y ~ x + bart(u), flat,
    prior_aux = exponential(1)), error = conditionMessage))
  expect_inherits(seen$value, "stan4bartFit")
  expect_true(any(startsWith(seen$warned, "response values are indistinguishable")))
  if (inherits(seen$value, "stan4bartFit")) {
    fit <- seen$value
    expect_null(fit$range.bart)
    expect_identical(fit$range.route, "mixed")
    expect_identical(fit$range.fallback, "undefined")
    expect_identical(state_pairs(fit), matrix(5, 2L, 2L))
    replays(fit)
  }

  # constant on the rows in alone: the fit runs under the defaults, every
  # chain on the range dbarts gave its sampler
  seen <- observe(tryCatch(fit_short(part ~ x + bart(u), flat, weights = w),
                           error = conditionMessage))
  expect_inherits(seen$value, "stan4bartFit")
  if (inherits(seen$value, "stan4bartFit")) {
    fit <- seen$value
    expect_null(fit$range.bart)
    expect_identical(fit$range.route, "mixed")
    expect_identical(fit$range.fallback, "undefined")
    pairs <- state_pairs(fit)
    expect_identical(pairs[, 1L], pairs[, 2L])
    expect_true(pairs[2L, 1L] > pairs[1L, 1L])
    replays(fit)
  }
  # a fit whose own part rounding leaves a width to is not "wider" than a
  # response of no width: the fitted range has none
  barely <- function(z, w, X, reTrms = NULL) list(beta = c(5, 1e-13, 0), sigma = 1)
  route <- route_of(stan4bart(part ~ x + bart(u), flat, weights = w, iter = 0L), "mixed",
                    fitter = barely)
  expect_true(diff(range((flat$part - 1e-13 * (flat$x - mean(flat$x)))[flat$w > 0])) > 0)
  expect_identical(route[c("range", "fallback")], list(range = NULL, fallback = "undefined"))
})

# a pair the parametric sampler cannot start from stops the call, and R goes on
if (at_home()) local({
  seen <- observe(tryCatch(fit_short(plain, d, bart_range = c(-1e300, 1e300)),
                           error = function(e) "stopped"))
  expect_identical(seen$value, "stopped")
})

# the binary start, once more -------------------------------------------------

# a second model against glmer: an intercept and an uncorrelated slope, 0/1
# weights and an offset
if (has_lme4) local({
  crossed <- yb ~ x + s + (1 + s || g) + bart(u + v)
  crossed0 <- stan4bart(crossed, d, weights = a, offset = o, iter = 0L)
  oracle <- lme4::glmer(yb ~ x + s + (1 + s || g), d[rows_b, ],
                        family = binomial("probit"), offset = o,
                        control = lme4::glmerControl(check.conv.grad = "ignore",
                                                     check.conv.singular = "ignore",
                                                     check.conv.hess = "ignore"))
  fixed <- lme4::fixef(oracle)
  effects_g <- as.matrix(lme4::ranef(oracle)$g)
  effects_g <- effects_g[match(as.character(d$g), rownames(effects_g)), ]
  effects_g[is.na(effects_g)] <- 0
  own <- (d$x - mean(d$x)) * fixed[["x"]] + (d$s - mean(d$s)) * fixed[["s"]] +
    effects_g[, "(Intercept)"] + d$s * effects_g[, "s"]
  seen <- observe(start_of(crossed0, verbose = 1L))
  expect_true(max(abs(seen$value - own)) < 1e-4)
  expect_identical(c(seen$warned, seen$printed), character())

  # estimates that are not one for every column and every effect are a failed
  # fit, never a start: an lme4 before 2.0 returned no coefficients where the
  # second stage was not named
  short <- function(y, offset, X, reTrms = NULL) {
    fit <- stan4bart:::binary_fit(y, offset, X, reTrms)
    fit$beta <- numeric()
    fit
  }
  seen <- observe(start_of(crossed0, fitter = short))
  expect_identical(seen$value, numeric(n))
  expect_identical(seen$warned, paste0("the initial fit for the binary response failed (its ",
                                       "estimates are not of the model's size); the fit starts ",
                                       "from zero"))
})

# an offset that replaces a part leaves the start of the model without it
if (has_lme4) local({
  control <- lme4::glmerControl(check.conv.grad = "ignore", check.conv.singular = "ignore",
                                check.conv.hess = "ignore")
  parts_of <- function(oracle) {
    fixed <- lme4::fixef(oracle)
    effects <- lme4::ranef(oracle)$g
    effects <- effects[match(as.character(d$g), rownames(effects)), 1L]
    effects[is.na(effects)] <- 0
    list(fixed = (d$x - mean(d$x)) * fixed[["x"]] + (d$s - mean(d$s)) * fixed[["s"]],
         random = effects)
  }
  whole <- parts_of(lme4::glmer(yb ~ x + s + (1 | g), d[rows_b, ], family = binomial("probit"),
                                offset = o, control = control))
  random <- lme4::ranef(lme4::glmer(yb ~ 1 + (1 | g), d[rows_b, ], family = binomial("probit"),
                                    offset = o, control = control))$g
  random <- random[match(as.character(d$g), rownames(random)), 1L]
  random[is.na(random)] <- 0
  regression <- suppressWarnings(glm(yb ~ x + s, binomial("probit"), d[rows_b, ], offset = o))
  fixed <- (d$x - mean(d$x)) * coef(regression)[["x"]] + (d$s - mean(d$s)) * coef(regression)[["s"]]
  expected <- list(default = whole$fixed + whole$random, fixef = random, ranef = fixed,
                   bart = numeric(n))
  for (offset_type in names(expected)) {
    fit0 <- stan4bart(binary, d, weights = a, offset = o, offset_type = offset_type, iter = 0L)
    seen <- observe(start_of(fit0))
    expect_true(max(abs(seen$value - expected[[offset_type]])) < 1e-4, info = offset_type)
    expect_identical(seen$warned, character(), info = offset_type)
  }
  # PRECONDITION: the four starts differ
  for (pair in list(c("default", "fixef"), c("default", "ranef"), c("default", "bart")))
    expect_true(max(abs(expected[[pair[1L]]] - expected[[pair[2L]]])) > 0.1, info = pair[2L])
})
# and without lme4: the regression's fixed part, which is all of the start where
# the offset stands for the random effects, and none where it stands for the fixed
local({
  regression <- function(offset) {
    fit <- suppressWarnings(glm.fit(cbind(1, d$x, d$s)[rows_b, ], d$yb[rows_b], offset = offset,
                                    family = binomial("probit")))
    (d$x - mean(d$x)) * fit$coefficients[[2L]] + (d$s - mean(d$s)) * fit$coefficients[[3L]]
  }
  expected <- list(ranef = regression(d$o[rows_b]), bart = numeric(n), fixef = numeric(n))
  for (offset_type in names(expected)) {
    fit0 <- stan4bart(binary, d, weights = a, offset = o, offset_type = offset_type, iter = 0L)
    seen <- without_lme4(observe(start_of(fit0)))
    expect_true(max(abs(seen$value - expected[[offset_type]])) < 1e-10, info = offset_type)
    expect_identical(seen$warned, if (offset_type == "fixef") lme4_words else character(),
                     info = offset_type)
  }
  # PRECONDITION: the regression's start is not zero
  expect_true(max(abs(expected$ranef)) > 0.5)
})
