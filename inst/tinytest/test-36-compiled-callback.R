# A compiled callback runs in each draw, on the thread that owns the chain. The
# test callbacks are compiled into stan4bart, so no test compiles code: "copy"
# writes the values copy_draw computes from an R callback's arguments, and
# "return" and "throw" do the same but fail at chain 2, iteration 10.

options(mc.cores = 2L)

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)
testData <- generateFriedmanData(100, TRUE, TRUE, FALSE)
rm(generateFriedmanData)
df <- with(testData, data.frame(x, g.1, g.2, y, z))
df$yb <- as.integer(testData$y > median(testData$y))
rm(testData)

warmup <- 5L
fit_continuous <- function(...)
  stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z + (1 | g.2), df[1:80, ], verbose = -1L,
            chains = 2L, warmup = warmup, iter = 10L, seed = 4L, bart_args = list(n.trees = 11L), ...)
fit_binary <- function(...)
  stan4bart(yb ~ bart(. - g.1 - g.2 - X4 - z - y) + X4 + z + (1 | g.2), df[1:80, ], verbose = -1L,
            chains = 2L, warmup = warmup, iter = 10L, seed = 4L, bart_args = list(n.trees = 11L), ...)
draws <- function(fit) fit[c("bart_train", "bart_test", "bart_varcount", "stan", "fit_rmse")]
test_callback <- function(kind) .Call(stan4bart:::C_stan4bart_testCallback, kind)

# the copy callback's values: what it reads from the draw, the value its
# context points to and the parameters
copy_draw <- function(yhat.train, yhat.test, stan_pars, chain, iteration)
  unname(c(chain, iteration, iteration <= warmup, length(yhat.train), length(yhat.test),
           length(stan_pars), yhat.train[1L], yhat.train[length(yhat.train)],
           if (is.null(yhat.test)) NaN else yhat.test[1L], sum(nchar(names(stan_pars))), 42,
           stan_pars))
num_values <- 11L

# The compiled callback sees what the R callback sees and its results take the
# R callback's shape, warmup included; a value it does not write is NA. Draws
# are those of a fit with the R callback, or none.
for (cores in 1:2) {
  fits <- list(
    continuous = function(...) fit_continuous(test = df[81:100, ], save_warmup = TRUE, ...),
    binary = function(...) fit_binary(keep_fits = FALSE, ...))
  for (fit in fits) {
    in_r <- fit(cores = cores, callback = copy_draw)
    num_results <- dim(in_r$callback)[1L]
    expect_true(num_results > num_values)
    compiled <- fit(cores = cores, callback = compiled_callback(test_callback("copy"), num_results + 2L))
    expect_identical(compiled$callback[seq_len(num_results), , , drop = FALSE], in_r$callback)
    expect_true(all(is.na(compiled$callback[num_results + 1:2, , ])))
    if (!is.null(in_r$warmup$callback))
      expect_identical(compiled$warmup$callback[seq_len(num_results), , , drop = FALSE],
                       in_r$warmup$callback)
    expect_identical(draws(compiled), draws(in_r))
    if (cores == 1L) expect_identical(draws(fit(cores = cores)), draws(in_r))
  }
}
expect_identical(dim(compiled$callback), c(num_results + 2L, 5L, 2L))
# a shorter result gets the values that fit
short <- fit_continuous(cores = 2L, callback = compiled_callback(test_callback("copy"), 3L))
expect_identical(dimnames(short$callback), list(callback = NULL, iterations = NULL,
                                                chain = c("chain:1", "chain:2")))
expect_identical(c(short$callback[, , 2L]), as.double(rbind(2, 6:10, 0)))

# A callback that returns nonzero, a negative failure or a positive value the
# header reserves, or throws stops the fit with one error naming the chain and
# the iteration, at either thread count.
expected <- c(
  return = "chain 2: the compiled callback returned 3 at iteration 10",
  negative = "chain 2: the compiled callback returned -1 at iteration 10",
  throw = "chain 2: the compiled callback threw at iteration 10: a failure thrown for testing")
for (cores in 1:2) for (kind in names(expected)) {
  num_warnings <- 0L
  failure <- withCallingHandlers(
    tryCatch(fit_continuous(cores = cores, callback = compiled_callback(test_callback(kind))),
             error = identity),
    warning = function(w) {
      num_warnings <<- num_warnings + 1L
      invokeRestart("muffleWarning")
    })
  # a fit that returns fails these rather than stopping the file
  expect_inherits(failure, "error")
  expect_identical(if (inherits(failure, "error")) conditionMessage(failure), expected[[kind]])
  expect_true(inherits(failure, "error") && is.null(conditionCall(failure)))
  expect_identical(num_warnings, 0L)
}

# A pointer is refused where it is given when stan4bart cannot call it: built
# against another major version of callback.h, not made by
# stan4bart_makeCallbackPointer, or restored from a saved session.
expect_error(compiled_callback(test_callback("major")),
             paste("'pointer' was built against version 2 of stan4bart's callback.h, and this",
                   "stan4bart takes version 1; rebuild it against the installed stan4bart"),
             fixed = TRUE)
expect_error(compiled_callback(1),
             "'pointer' must be an external pointer made by stan4bart_makeCallbackPointer()",
             fixed = TRUE)
expect_error(compiled_callback(unserialize(serialize(test_callback("copy"), NULL))),
             paste("'pointer' points to no function, as a pointer restored from a saved session",
                   "does; create it again in this session"), fixed = TRUE)
for (num_results in list(0, 1.5, NA_real_, "1", c(1, 2), 2^31))
  expect_error(compiled_callback(test_callback("copy"), num_results),
               "'length' must be a positive whole number", fixed = TRUE)
# The fit checks the pointer again when it starts, since an object made by
# compiled_callback() can be saved and restored, or built by hand.
expect_error(fit_continuous(cores = 1L,
                            callback = unserialize(serialize(compiled_callback(test_callback("copy")),
                                                             NULL))),
             paste("'callback' points to no function, as a pointer restored from a saved session",
                   "does; create it again in this session"), fixed = TRUE)
expect_error(fit_continuous(cores = 1L,
                            callback = structure(list(pointer = test_callback("major"), length = 1L),
                                                 class = "stan4bartCompiledCallback")),
             paste("'callback' was built against version 2 of stan4bart's callback.h, and this",
                   "stan4bart takes version 1; rebuild it against the installed stan4bart"),
             fixed = TRUE)
expect_error(fit_continuous(cores = 1L, callback = "copy"),
             "callback must be a function or made by compiled_callback()", fixed = TRUE)
