# A compiled callback runs in each draw, on the thread that owns the chain. The
# test callbacks are compiled into stan4bart, so no test compiles code: "copy"
# writes the values copy_draw computes from an R callback's arguments, and
# "negative", "positive" and "throw" do the same but fail at chain 2, iteration
# 10 as R counts them (1 and 9 in the compiled draw, which counts from 0). The "recorded" kinds point to copy as RcppXPtrUtils::cppXPtr() does.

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
draws <- function(fit) fit[c("bart_train", "bart_test", "bart_varcount", "parametric", "fit_rmse")]
test_callback <- function(kind) .Call(stan4bart:::C_stan4bart_testCallback, kind)

# the copy callback's values: what it reads from the draw, the value its
# context points to, that the result's size is the header's, and the
# parameters; the R draw's warmup flag is checked against the iteration
copy_draw <- function(draw)
  with(draw, unname(c(chain, iteration, if (isWarmup == (iteration <= warmup)) isWarmup else NA,
                      length(yhatTrain), length(yhatTest), length(parameters), yhatTrain[1L],
                      yhatTrain[length(yhatTrain)], if (is.null(yhatTest)) NaN else yhatTest[1L],
                      sum(nchar(names(parameters))), 42, 1, parameters)))
num_values <- 12L
context_value <- 11L

# The compiled callback sees what the R callback sees and its results take the
# R callback's shape, warmup included; a value it does not write is NA. A
# pointer from stan4bart_makeCallbackPointer and those shaped as cppXPtr's,
# whose argument texts differ in spelling alone, give the same values, less
# the context only the first carries. Draws are those of a fit with the R
# callback, or none.
pointer_kinds <- c("copy", "recorded", "recorded-after", "recorded-unnamed")
for (cores in 1:2) {
  fits <- list(
    continuous = function(...) fit_continuous(test = df[81:100, ], save_warmup = TRUE, ...),
    binary = function(...) fit_binary(keep_fits = FALSE, ...))
  for (fit in fits) {
    in_r <- fit(cores = cores, callback = copy_draw)
    num_results <- dim(in_r$callback)[1L]
    expect_true(num_results > num_values)
    for (kind in pointer_kinds) {
      compiled <- fit(cores = cores, callback = test_callback(kind),
                      n.callback.values = num_results + 2L)
      if (kind != "copy") {
        expect_true(all(is.nan(compiled$callback[context_value, , ])))
        compiled$callback[context_value, , ] <- 42
        if (!is.null(compiled$warmup$callback)) compiled$warmup$callback[context_value, , ] <- 42
      }
      # the compiled draw counts chain and iteration from 0, the R draw from 1
      compiled$callback[1:2, , ] <- compiled$callback[1:2, , ] + 1
      if (!is.null(compiled$warmup$callback))
        compiled$warmup$callback[1:2, , ] <- compiled$warmup$callback[1:2, , ] + 1
      expect_identical(compiled$callback[seq_len(num_results), , , drop = FALSE], in_r$callback)
      expect_true(all(is.na(compiled$callback[num_results + 1:2, , ])))
      if (!is.null(in_r$warmup$callback))
        expect_identical(compiled$warmup$callback[seq_len(num_results), , , drop = FALSE],
                         in_r$warmup$callback)
      expect_identical(draws(compiled), draws(in_r))
    }
    if (cores == 1L) expect_identical(draws(fit(cores = cores)), draws(in_r))
  }
}
expect_identical(dim(compiled$callback), c(num_results + 2L, 5L, 2L))
# A phase run in several runs, as a progress line or an R callback makes it,
# writes each draw's values to the draw's own place.
whole <- fit_continuous(test = df[81:100, ], cores = 2L, save_warmup = TRUE,
                        callback = test_callback("copy"), n.callback.values = num_values)
old_options <- options(stan4bart.chunk = 2L)
chunked <- fit_continuous(test = df[81:100, ], cores = 2L, save_warmup = TRUE,
                          callback = test_callback("copy"), n.callback.values = num_values)
options(old_options)
expect_identical(chunked$callback, whole$callback)
expect_identical(chunked$warmup$callback, whole$warmup$callback)
expect_false(anyNA(whole$callback))
# a shorter result gets the values that fit
short <- fit_continuous(cores = 2L, callback = test_callback("copy"), n.callback.values = 3L)
expect_identical(dimnames(short$callback), list(callback = NULL, iterations = NULL,
                                                chain = c("chain:1", "chain:2")))
expect_identical(c(short$callback[, , 2L]), as.double(rbind(1, 5:9, 0)))

# A callback that returns nonzero, a negative failure or a positive value the
# header reserves, or throws stops the fit with one error naming the chain and
# the iteration, at either thread count, and no warning. The model has random
# terms, so where lme4 is not installed the fit warns of that: that one warning
# is not counted.
expected <- c(
  negative = "chain 2: the compiled callback returned -1 at iteration 10",
  positive = "chain 2: the compiled callback returned 3 at iteration 10 (positive values are reserved)",
  throw = "chain 2: the compiled callback threw at iteration 10: a failure thrown for testing")
for (cores in 1:2) for (kind in names(expected)) {
  num_warnings <- 0L
  failure <- withCallingHandlers(
    tryCatch(fit_continuous(cores = cores, callback = test_callback(kind), n.callback.values = 1L),
             error = identity),
    warning = function(w) {
      if (!startsWith(conditionMessage(w), "lme4 is not installed"))
        num_warnings <<- num_warnings + 1L
      invokeRestart("muffleWarning")
    })
  # a fit that returns fails these rather than stopping the file
  expect_inherits(failure, "error")
  expect_identical(if (inherits(failure, "error")) conditionMessage(failure), expected[[kind]])
  expect_true(inherits(failure, "error") && is.null(conditionCall(failure)))
  expect_identical(num_warnings, 0L)
}

# A callback stan4bart cannot call is refused by stan4bart() before the model
# is built, as are a count that is missing, malformed or given where no
# compiled callback takes it. The formula names no column, so a fit that went
# on to build the model would fail otherwise.
refused <- function(callback, ..., message) {
  failure <- tryCatch(stan4bart(y ~ bart(no_such_column), df, callback = callback, ...),
                      error = identity)
  expect_inherits(failure, "error")
  expect_identical(if (inherits(failure, "error")) conditionMessage(failure), message)
  expect_true(inherits(failure, "error") && is.null(conditionCall(failure)))
}
# an accepted callback goes on to the model, which names no column
expect_error(stan4bart(y ~ bart(no_such_column), df, callback = test_callback("copy"),
                       n.callback.values = 1L), "no_such_column", fixed = TRUE)
refused(unserialize(serialize(test_callback("copy"), NULL)), n.callback.values = 1L,
        message = paste("'callback' points to no function, as a pointer restored from a saved",
                        "session does; create it again in this session"))
refused(unserialize(serialize(test_callback("recorded"), NULL)), n.callback.values = 1L,
        message = paste("'callback' points to no function, as a pointer restored from a saved",
                        "session does; create it again in this session"))
refused(test_callback("major"), n.callback.values = 1L,
        message = paste("'callback' was built against version 2 of stan4bart's callback.h, and",
                        "this stan4bart takes version 1; rebuild it against the installed",
                        "stan4bart"))
refused(test_callback("text"), n.callback.values = 1L,
        message = paste("'callback' was compiled as 'int f(void* context, const stan4bart_draw*",
                        "draw, double* result, size_t resultLength)', and stan4bart calls",
                        "'int f(const stan4bart_draw& draw, stan4bart_draw_result& result)'"))
# the return type and the argument count are read as well as the arguments
expected_signature <- "int f(const stan4bart_draw& draw, stan4bart_draw_result& result)"
recorded <- c("recorded-double" = sub("^int", "double", expected_signature),
              "recorded-three" = sub(")$", ", int extra)", expected_signature))
for (kind in names(recorded))
  refused(test_callback(kind), n.callback.values = 1L,
          message = paste0("'callback' was compiled as '", recorded[[kind]],
                           "', and stan4bart calls '", expected_signature, "'"))
contexts <- c(numeric = "a numeric vector", list = "a list", `function` = "a function")
for (kind in names(contexts))
  refused(test_callback(paste0("context-", kind)), n.callback.values = 1L,
          message = paste0("the context of 'callback' must be an external pointer or NULL; it is ",
                           contexts[[kind]]))
cannot_call <- paste("'callback' is an external pointer that stan4bart cannot call; build one",
                     "with RcppXPtrUtils::cppXPtr() or with stan4bart_makeCallbackPointer()",
                     "from stan4bart/callback.h")
refused(test_callback("foreign"), n.callback.values = 1L, message = cannot_call)
refused(test_callback("bare"), n.callback.values = 1L, message = cannot_call)
sampler <- dbarts::dbarts(y ~ X1, df[1:20, ])
refused(sampler$getPointer(), n.callback.values = 1L, message = cannot_call)
rm(sampler)
refused("copy", message = "callback must be a function or an external pointer to a compiled callback")
refused(test_callback("copy"),
        message = paste("a compiled callback requires 'n.callback.values', the count of values",
                        "it writes at each draw"))
for (count in list(0, 1.5, NA_real_, "1", c(1, 2), 2^31))
  refused(test_callback("copy"), n.callback.values = count,
          message = "'n.callback.values' must be one positive whole number")
refused(copy_draw, n.callback.values = 1L,
        message = paste("'n.callback.values' goes with a compiled callback alone; the results of",
                        "a callback written in R take the length of its first"))
refused(NULL, n.callback.values = 1L, message = "'n.callback.values' is given with no callback")

# The help's cppXPtr form, where RcppXPtrUtils is installed; it compiles, so
# not on CRAN.
if (at_home() && requireNamespace("RcppXPtrUtils", quietly = TRUE)) {
  callback <- RcppXPtrUtils::cppXPtr(
    "int firstFits(stan4bart_draw const &draw, stan4bart_draw_result &result) {
      result.values[0] = draw.yhatTrain[0];
      result.values[1] = draw.yhatTest[0];
      result.values[2] = STAN4BART_DRAW_HAS(&draw, isWarmup) ? draw.isWarmup : -1;
      return 0;
    }", depends = "stan4bart", includes = "#include <stan4bart/callback.h>")
  for (cores in 1:2) {
    compiled <- fit_continuous(test = df[81:100, ], save_warmup = TRUE, cores = cores,
                               callback = callback, n.callback.values = 3L)
    in_r <- fit_continuous(test = df[81:100, ], save_warmup = TRUE, cores = cores,
                           callback = function(draw)
                             c(draw$yhatTrain[1L], draw$yhatTest[1L], draw$isWarmup))
    expect_identical(unname(compiled$callback), unname(in_r$callback))
    expect_identical(unname(compiled$warmup$callback), unname(in_r$warmup$callback))
  }
}

# Under QR = TRUE the sampler draws the coefficients of a rotated design; both
# callbacks are given those of the fit's columns, as extract() is, with and
# without stored draws
parameters <- function(draw) unname(draw$parameters)
for (keep_fits in c(TRUE, FALSE)) {
  in_r <- fit_continuous(QR = TRUE, callback = copy_draw, keep_fits = keep_fits, save_warmup = TRUE)
  compiled <- fit_continuous(QR = TRUE, callback = test_callback("copy"), keep_fits = keep_fits,
                             n.callback.values = dim(in_r$callback)[1L], save_warmup = TRUE)
  compiled$callback[1:2, , ] <- compiled$callback[1:2, , ] + 1
  compiled$warmup$callback[1:2, , ] <- compiled$warmup$callback[1:2, , ] + 1
  expect_identical(compiled$callback, in_r$callback, info = keep_fits)
  expect_identical(compiled$warmup$callback, in_r$warmup$callback, info = keep_fits)
}
kept <- fit_continuous(QR = TRUE, callback = parameters, save_warmup = TRUE)
expect_identical(unname(kept$callback[, , ]), unname(kept$parametric))
expect_identical(unname(kept$warmup$callback[, , ]), unname(kept$warmup$parametric))
rows <- grep("^beta\\.", rownames(kept$parametric))
expect_identical(unname(kept$callback[rows, , ]), unname(extract(kept, "fixef", combine_chains = FALSE)))
bare <- fit_continuous(QR = TRUE, keep_fits = FALSE)
expect_identical(bare$kept_pars, kept$parametric[rownames(bare$kept_pars), , , drop = FALSE])
expect_identical(bare$mixing, kept$mixing)
