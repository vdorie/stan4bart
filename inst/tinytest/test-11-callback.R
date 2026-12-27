# stan4bart callback argument

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(100, TRUE, TRUE, FALSE)
rm(generateFriedmanData)

df <- with(testData, data.frame(x, g.1 = as.factor(g.1), g.2 = as.factor(g.2), y, z))
df.train <- df[1:80,]
df.test  <- df[81:100,]

callback <- function(draw) {
  yhat.test <- draw$yhatTest
  stan_pars <- draw$parameters
  rho <- parent.frame()
  if (is.null(rho$fixef.ind)) {
    rho$fixef.ind <- which(grepl("^beta|gamma", names(stan_pars)))
    rho$ranef.ind <- which(startsWith(names(stan_pars), "b."))
  }
  y.test <- rho$frame$y
  fixef <- stan_pars[rho$fixef.ind]
  ranef <- stan_pars[rho$ranef.ind]

  x_means <- rho$X_means
  keep_cols <- names(x_means) != "(Intercept)"

  intercept_delta <- sum(fixef[keep_cols] * x_means[keep_cols])

  # training X is rho$X, training Zt is rho$reTrms$Zt
  fit.fixef <- as.vector(rho$test$X %*% fixef) - intercept_delta
  fit.ranef <- as.vector(Matrix::crossprod(rho$test$reTrms$Zt, ranef))
  yhat.test.full <- yhat.test + fit.fixef + fit.ranef

  result <- c(yhat.test, fit.fixef, fit.ranef)
  names(result) <- c(
    paste0("yhat.test_", seq_along(yhat.test)),
    paste0("fit.fixef_", seq_along(fit.fixef)),
    paste0("fit.ranef_", seq_along(fit.ranef))
  )
  result
}
fn_env <- new.env(parent = baseenv())
environment(callback) <- fn_env

# callback is passed sample correctly
fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                 data = df.train,
                 test = df.test,
                 cores = 1, verbose = -1L, chains = 2, warmup = 7, iter = 13,
                 bart_args = list(n.trees = 11),
                 seed = 0,
                 callback = callback)
expect_inherits(fit, "stan4bartFit")

indiv.bart <- fit$callback[seq_len(20L),,]
indiv.fixef <- fit$callback[seq_len(20L) + 20L,,]
indiv.ranef <- fit$callback[seq_len(20L) + 40L,,]

expect_equal(unname(indiv.bart),
             unname(extract(fit, type = "indiv.bart",  sample = "test", combine_chains = FALSE)))
expect_equal(unname(indiv.fixef),
             unname(extract(fit, type = "indiv.fixef", sample = "test", combine_chains = FALSE)))
expect_equal(unname(indiv.ranef),
             unname(extract(fit, type = "indiv.ranef", sample = "test", combine_chains = FALSE)))

ev <- indiv.fixef + indiv.ranef + indiv.bart
expect_equal(unname(ev),
             unname(extract(fit, "ev", sample = "test", combine_chains = FALSE)))

expect_equal(
  dimnames(fit$callback)[[1L]],
  c(paste0("yhat.test_", seq_len(20L)),
    paste0("fit.fixef_", seq_len(20L)),
    paste0("fit.ranef_", seq_len(20L)))
)


fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                 data = df.train,
                 test = df.test,
                 cores = 1, verbose = -1L, chains = 2, warmup = 7, iter = 13,
                 bart_args = list(n.trees = 11),
                 seed = 0, keep_fits = FALSE,
                 callback = callback)
expect_inherits(fit, "stan4bartFit")

indiv.bart <- fit$callback[seq_len(20L),,]
indiv.fixef <- fit$callback[seq_len(20L) + 20L,,]
indiv.ranef <- fit$callback[seq_len(20L) + 40L,,]

expect_equal(unname(ev), unname(indiv.fixef + indiv.ranef + indiv.bart))

expect_true(is.null(fit$bart_train))
expect_true(is.null(fit$bart_test))
expect_true(is.null(fit$bart_varcount))
expect_true(is.null(fit$parametric))
expect_true(is.null(fit$par_names))
expect_true(is.null(fit$warmup$bart_train))
expect_true(is.null(fit$warmup$bart_test))
expect_true(is.null(fit$warmup$bart_varcount))
expect_true(is.null(fit$warmup$parametric))


# callback works with multiple threads
fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                 data = df.train,
                 test = df.test,
                 cores = 2, verbose = -1L, chains = 2, warmup = 7, iter = 13,
                 bart_args = list(n.trees = 11),
                 seed = 0,
                 callback = callback)
expect_inherits(fit, "stan4bartFit")


indiv.bart <- fit$callback[seq_len(20L),,]
indiv.fixef <- fit$callback[seq_len(20L) + 20L,,]
indiv.ranef <- fit$callback[seq_len(20L) + 40L,,]

expect_equal(unname(indiv.bart),
             unname(extract(fit, type = "indiv.bart",  sample = "test", combine_chains = FALSE)))
expect_equal(unname(indiv.fixef),
             unname(extract(fit, type = "indiv.fixef", sample = "test", combine_chains = FALSE)))
expect_equal(unname(indiv.ranef),
             unname(extract(fit, type = "indiv.ranef", sample = "test", combine_chains = FALSE)))

ev <- indiv.fixef + indiv.ranef + indiv.bart
expect_equal(unname(ev),
             unname(extract(fit, "ev", sample = "test", combine_chains = FALSE)))

callback <- function(draw) {
  yhat.test <- draw$yhatTest
  stan_pars <- draw$parameters
  rho <- parent.frame()
  if (is.null(rho$fixef.ind)) {
    rho$fixef.ind <- which(grepl("^beta|gamma", names(stan_pars)))
    rho$ranef.ind <- which(startsWith(names(stan_pars), "b."))
  }
  y.test <- rho$frame$y
  fixef <- stan_pars[rho$fixef.ind]
  ranef <- stan_pars[rho$ranef.ind]

  x_means <- rho$X_means
  keep_cols <- names(x_means) != "(Intercept)"

  intercept_delta <- sum(fixef[keep_cols] * x_means[keep_cols])

  # training X is rho$X, training Zt is rho$reTrms$Zt
  fit.fixef <- as.vector(rho$test$X %*% fixef) - intercept_delta
  fit.ranef <- as.vector(Matrix::crossprod(rho$test$reTrms$Zt, ranef))
  yhat.test.full <- yhat.test + fit.fixef + fit.ranef

  result <- cbind(yhat.test, fit.fixef, fit.ranef)
  dimnames(result) <- list(indiv = NULL, value = colnames(result))
  result
}
environment(callback) <- fn_env


# callback works with multiple dimmed results
fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                 data = df.train,
                 test = df.test,
                 cores = 1, verbose = -1L, chains = 2, warmup = 7, iter = 13,
                 bart_args = list(n.trees = 11),
                 seed = 0,
                 callback = callback)
expect_inherits(fit, "stan4bartFit")

expect_equal(dim(fit$callback)[1L], nrow(df.test))
expect_equal(dim(fit$callback)[2L], 3L)
expect_equal(dim(fit$callback)[3L], 13L - 7L)
expect_equal(dim(fit$callback)[4L], 2L)

expect_null(dimnames(fit$callback)[[1L]])
expect_equal(dimnames(fit$callback)[[2]], c("yhat.test", "fit.fixef", "fit.ranef"))
expect_null(dimnames(fit$callback)[[3]])
expect_equal(dimnames(fit$callback)[[4]], paste0("chain:", seq_len(2L)))

expect_equal(names(dimnames(fit$callback)), c("indiv", "value", "iterations", "chain"))

# extract() reads the callback's results whatever else the fit keeps
simple <- function(draw) mean(draw$yhatTrain)
for (keep_fits in c(TRUE, FALSE)) for (keepTrees in c(TRUE, FALSE)) {
  fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                   data = df.train, cores = 1, verbose = -1L, chains = 2, warmup = 7, iter = 13,
                   bart_args = list(n.trees = 11, keepTrees = keepTrees), seed = 0,
                   keep_fits = keep_fits, callback = simple)
  info <- paste("keep_fits", keep_fits, "keepTrees", keepTrees)
  expect_identical(extract(fit, "callback", combine_chains = FALSE), fit$callback, info = info)
  expect_identical(c(extract(fit, "callback")), c(fit$callback), info = info)
}

# A callback is passed the draw, which holds its chain and iteration. It sees
# each chain's draws in order, warmup first, the iteration counted over the
# fit.
# The sampling phase is longer than one run of a fit with a callback, 100
# iterations, so its draws are read across a run's end, and at
# keep_fits = FALSE from storage holding fewer draws than the phase.
fit_long <- function(callback, ..., chains = 2L, cores = 2L, warmup = 3L, verbose = -1L)
  stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 | g.2), data = df.train,
            test = df.test, verbose = verbose, chains = chains, cores = cores, warmup = warmup,
            iter = 108L, bart_args = list(n.trees = 11L), seed = 1L, callback = callback, ...)
seen <- new.env()
indexed <- function(draw) {
  seen$chain <- c(seen$chain, draw$chain)
  seen$iteration <- c(seen$iteration, draw$iteration)
  c(chain = draw$chain, iteration = draw$iteration, draw$yhatTrain[1:2], draw$yhatTest[1:2],
    aux = draw$parameters[["aux.1"]])
}
calls <- function() {
  result <- split(seen$iteration, seen$chain)
  rm(list = ls(seen), envir = seen)
  result
}
kept <- fit_long(indexed, save_warmup = TRUE)
expect_identical(calls(), list("1" = 1:108, "2" = 1:108))
for (chain in 1:2) {
  values <- kept$callback[, , chain]
  info <- paste("chain", chain)
  expect_identical(unname(values["chain", ]), rep(as.double(chain), 105L), info = info)
  expect_identical(unname(values["iteration", ]), as.double(4:108), info = info)
  expect_identical(unname(values[3:4, ]), unname(kept$bart_train[1:2, , chain]), info = info)
  expect_identical(unname(values[5:6, ]), unname(kept$bart_test[1:2, , chain]), info = info)
  expect_identical(unname(values["aux", ]), unname(kept$parametric["aux.1", , chain]), info = info)
  warmup <- kept$warmup$callback[, , chain]
  expect_identical(unname(warmup["iteration", ]), as.double(1:3), info = info)
  expect_identical(unname(warmup[3:4, ]), unname(kept$warmup$bart_train[1:2, , chain]), info = info)
  expect_identical(unname(warmup["aux", ]), unname(kept$warmup$parametric["aux.1", , chain]), info = info)
}
expect_identical(dimnames(kept$callback)[[1L]],
                 c("chain", "iteration", "", "", "", "", "aux"))

# The same results with the fits not kept, warmup not saved, one thread or one
# chain; the callback still sees every warmup draw.
not_kept <- fit_long(indexed, keep_fits = FALSE)
expect_identical(calls(), list("1" = 1:108, "2" = 1:108))
expect_identical(not_kept$callback, kept$callback)
expect_null(not_kept$warmup$callback)
expect_identical(fit_long(indexed, cores = 1L)$callback, kept$callback)
invisible(calls())
one <- fit_long(indexed, chains = 1L, cores = 1L, keep_fits = FALSE)
expect_identical(calls(), list("1" = 1:108))
expect_identical(unname(one$callback[, , 1L]), unname(kept$callback[, , 1L]))
# so too a phase of more than one run at keep_fits = FALSE, and runs ended by
# progress lines
long_warmup <- fit_long(indexed, keep_fits = FALSE, warmup = 104L, save_warmup = TRUE)
invisible(calls())
progress <- NULL
output <- capture.output(progress <- suppressMessages(fit_long(indexed, keep_fits = FALSE, warmup = 104L,
                                                               save_warmup = TRUE, verbose = 2L,
                                                               refresh = 30L)))
# PRECONDITION: the progress lines end runs inside each phase
expect_identical(grep("^  iter", output, value = TRUE), c("  iter 030 / 104", "  iter 060 / 104", "  iter 090 / 104"))
expect_identical(calls(), list("1" = 1:108, "2" = 1:108))
expect_identical(progress$callback, long_warmup$callback)
expect_identical(progress$warmup$callback, long_warmup$warmup$callback)
expect_identical(long_warmup$warmup$callback[, , 2L],
                 fit_long(indexed, warmup = 104L, save_warmup = TRUE)$warmup$callback[, , 2L])
invisible(calls())

# At keep_fits = FALSE a run holds every chain's training and test fits near a
# million numbers: 6000 rows at two chains run 83 iterations at a time, where
# keep_fits = TRUE runs 100, and the results are the same.
local({
  set.seed(2L)
  big <- data.frame(x1 = runif(6000L), x2 = runif(6000L), z = rnorm(6000L))
  big$y <- sin(pi * big$x1) + big$x2 + 0.5 * big$z + rnorm(6000L, sd = 0.5)
  order_seen <- NULL
  recorder <- function(draw) {
    order_seen <<- c(order_seen, draw$chain)
    c(mean(draw$yhatTrain), draw$yhatTest[1L], draw$parameters[["aux.1"]])
  }
  fit_big <- function(keep_fits) {
    order_seen <<- NULL
    fit <- stan4bart(y ~ bart(x1 + x2) + z, big[1:5000, ], test = big[5001:6000, ], verbose = -1L,
                     chains = 2L, cores = 2L, warmup = 2L, iter = 90L, bart_range = "response",
                     bart_args = list(n.trees = 5L), seed = 3L, keep_fits = keep_fits,
                     callback = recorder)
    list(callback = fit$callback, runs = rle(order_seen)$lengths)
  }
  kept <- fit_big(TRUE)
  not_kept <- fit_big(FALSE)
  expect_identical(kept$runs, c(2L, 2L, 88L, 88L))
  expect_identical(not_kept$runs, c(2L, 2L, 83L, 83L, 5L, 5L))
  expect_identical(not_kept$callback, kept$callback)
})

# The draw holds the fields of the compiled callback's stan4bart_draw that an
# R vector does not carry in its length or names: the BART fits, the test
# fits or NULL without test rows, the named parametric values, the chain, the
# iteration and whether it is a warmup draw.
drawn <- NULL
shape <- function(draw) {
  if (is.null(drawn)) drawn <<- draw
  c(draw$isWarmup, is.integer(draw$chain), is.integer(draw$iteration))
}
shaped <- fit_long(shape, chains = 1L, cores = 1L, save_warmup = TRUE)
expect_identical(names(drawn), c("yhatTrain", "yhatTest", "parameters", "chain", "iteration", "isWarmup"))
expect_identical(drawn$yhatTrain, shaped$warmup$bart_train[, 1L, 1L])
expect_identical(unname(drawn$yhatTest), unname(shaped$warmup$bart_test[, 1L, 1L]))
expect_identical(drawn$parameters, shaped$warmup$parametric[, 1L, 1L])
expect_identical(drawn[c("chain", "iteration", "isWarmup")], list(chain = 1L, iteration = 1L, isWarmup = TRUE))
expect_identical(unname(shaped$warmup$callback[, , 1L]), matrix(1, 3L, 3L))
expect_identical(unname(shaped$callback[, , 1L]), rbind(rep(0, 105L), 1, 1))
drawn <- NULL
invisible(stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z, data = df.train, verbose = -1L, chains = 1L,
                    cores = 1L, warmup = 2L, iter = 3L, bart_args = list(n.trees = 5L), seed = 1L,
                    callback = shape))
expect_true("yhatTest" %in% names(drawn))
expect_null(drawn$yhatTest)

# A function that takes one argument is passed the draw by position, whatever
# its name, with dots or further arguments that have defaults; one that cannot
# take the draw alone is refused without an internal call.
for (callback in list(function(x) x$iteration, function(...) ..1$iteration,
                      function(draw, offset = 0) draw$iteration + offset))
  expect_identical(c(fit_long(callback, chains = 1L, cores = 1L)$callback), as.double(4:108))
for (callback in list(function() 1, function(draw, extra) 1, function(a, b, c, d) 1)) {
  failure <- tryCatch(fit_long(callback), error = identity)
  expect_identical(conditionMessage(failure), "callback must take one argument, the draw")
  expect_null(conditionCall(failure))
}

# A function of exactly three arguments is 0.0-13's form, deprecated: it is
# passed the training fits, the test fits and the parametric values, whatever
# the arguments' names, with one warning per fit. The model has random terms,
# so where lme4 is not installed the fit also warns of that, which is not
# counted.
deprecated <- paste0("a callback of three arguments is deprecated; write it as function(draw) and ",
                     "read draw$yhatTrain, draw$yhatTest and draw$parameters. Three arguments will be ",
                     "refused from stan4bart 0.0-15.")
in_draw <- fit_long(function(draw) c(draw$yhatTrain[1:2], draw$yhatTest[1:2], draw$parameters), cores = 1L)
for (callback in list(function(yhat.train, yhat.test, stan_pars) c(yhat.train[1:2], yhat.test[1:2], stan_pars),
                      function(a, b, chain) c(a[1:2], b[1:2], chain),
                      function(a, b, ...) c(a[1:2], b[1:2], ..1))) {
  warnings <- character()
  three <- withCallingHandlers(fit_long(callback, cores = 1L), warning = function(cond) {
    if (!startsWith(conditionMessage(cond), "lme4 is not installed"))
      warnings <<- c(warnings, conditionMessage(cond))
    invokeRestart("muffleWarning")
  })
  expect_identical(warnings, deprecated)
  expect_identical(three$callback, in_draw$callback)
}

# Every result has the length of the first, so that none is written past the
# space the first set; the error names the chain and iteration.
grows <- function(draw)
  if (draw$chain == 2L && draw$iteration == 50L) c(1, 2) else 1
failure <- tryCatch(fit_long(grows), error = identity)
expect_inherits(failure, "error")
expect_identical(failure$message,
                 paste("callback returned 2 values at chain 2, iteration 50, where its first result",
                       "had 1; every result must have the same length"))
expect_null(failure$call)
stops <- function(draw) if (draw$iteration < 5L) 1
expect_error(fit_long(stops), "callback returned 0 values at chain 1, iteration 5, where its first result had 1",
             fixed = TRUE)
# a callback returning NULL keeps nothing
expect_null(fit_long(function(draw) NULL)$callback)
# an integer or logical result is kept as numbers; anything else is refused
counts <- fit_long(function(draw) c(n = sum(draw$yhatTrain > 0), any(draw$yhatTest > 0)),
                   keep_fits = FALSE)
expect_identical(typeof(counts$callback), "double")
expect_identical(dimnames(counts$callback)[[1L]], c("n", ""))
expect_error(fit_long(function(draw) "a"),
             "callback returned a character at chain 1, iteration 1; it must return a numeric vector or NULL",
             fixed = TRUE)

# one length holds for the whole fit, warmup and sampling alike, and a first
# NULL fixes it at none
per_phase <- function(draw) if (draw$iteration <= 3L) 1 else c(1, 2)
expect_error(fit_long(per_phase), "callback returned 2 values at chain 1, iteration 4, where its first result had 1",
             fixed = TRUE)
null_first <- function(draw) if (draw$iteration > 1L) 1
expect_error(fit_long(null_first), "callback returned 1 value at chain 1, iteration 2, where its first result had 0",
             fixed = TRUE)
expect_error(fit_long(function(draw) factor("a")),
             "callback returned a factor at chain 1, iteration 1; it must return a numeric vector or NULL",
             fixed = TRUE)

# a chain's failure is raised before the callback sees any draw of the failed run
called <- FALSE
failure <- tryCatch(
  {
    options(stan4bart.fail_chain = 2L)
    fit_long(function(draw) called <<- TRUE)
  }, error = identity, finally = options(stan4bart.fail_chain = NULL))
expect_false(called)
expect_true(startsWith(conditionMessage(failure), "chain 2: "))

# what a callback keeps is not overwritten by a later draw
first <- new.env()
keeper <- function(draw) {
  if (is.null(first$draw)) first$draw <- draw
  NULL
}
kept <- fit_long(keeper, chains = 1L, cores = 1L, save_warmup = TRUE)
expect_identical(unname(first$draw$yhatTrain), unname(kept$warmup$bart_train[, 1L, 1L]))
expect_identical(unname(first$draw$yhatTest), unname(kept$warmup$bart_test[, 1L, 1L]))
common <- intersect(names(first$draw$parameters), rownames(kept$warmup$parametric))
# PRECONDITION: the fit stores the parametric values the callback sees
expect_true(length(common) > 2L)
expect_identical(first$draw$parameters[common], kept$warmup$parametric[common, 1L, 1L])
expect_identical(first$draw[c("chain", "iteration", "isWarmup")],
                 list(chain = 1L, iteration = 1L, isWarmup = TRUE))
