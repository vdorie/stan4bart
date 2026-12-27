# Every chain of a fit runs in one dbarts sampler, on min(cores, chains)
# threads. Each chain's seeds depend on the seed and the chain's number alone,
# so draws depend neither on cores nor on how a phase is split into runs, and
# chain 1 is the one-chain fit.

# predictions take their threads from the session when they run, at most 2 here
options(mc.cores = 2L)

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)
testData <- generateFriedmanData(100, TRUE, TRUE, FALSE)
rm(generateFriedmanData)
df <- with(testData, data.frame(x, g.1, g.2, y, z))
df$yb <- as.integer(testData$y > median(testData$y))
rm(testData)

with_options <- function(values, expr) {
  old <- options(values)
  on.exit(options(old))
  expr
}

fit_continuous <- function(..., seed = 4L, verbose = -1L, bart_args = list(n.trees = 11L))
  stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z + (1 | g.2), df, verbose = verbose,
            warmup = 5L, iter = 10L, seed = seed, bart_args = bart_args, ...)
fit_binary <- function(..., seed = 4L, verbose = -1L, bart_args = list(n.trees = 11L))
  stan4bart(yb ~ bart(. - g.1 - g.2 - X4 - z - y) + X4 + z + (1 | g.2), df, verbose = verbose,
            warmup = 5L, iter = 10L, seed = seed, bart_args = bart_args, ...)
draws <- function(fit) fit[c("bart_train", "bart_varcount", "parametric")]
# TRUE when every pair of chains differs somewhere in the block
chains_differ <- function(block) {
  chain <- function(i) if (length(dim(block)) == 3L) block[, , i] else block[, i]
  pairs <- combn(dim(block)[length(dim(block))], 2L)
  all(apply(pairs, 2L, function(pair) any(chain(pair[1L]) != chain(pair[2L]))))
}

# draws do not depend on the thread count
three <- fit_continuous(chains = 3L, cores = 1L)
expect_identical(draws(fit_continuous(chains = 3L, cores = 2L)), draws(three))

# chain 1 is the one-chain fit, at either thread count
one <- fit_continuous(chains = 1L, cores = 1L)
for (cores in 1:2) {
  four <- fit_continuous(chains = 4L, cores = cores)
  expect_identical(four$bart_train[, , 1L], one$bart_train[, , 1L])
  expect_identical(four$parametric[, , 1L], one$parametric[, , 1L])
}
# and chain c is the same whatever the chain count
two <- fit_continuous(chains = 2L, cores = 2L)
expect_identical(three$bart_train[, , 2L], two$bart_train[, , 2L])
expect_identical(three$parametric[, , 2L], two$parametric[, , 2L])

# Each chain's BART part draws under its own parametric part's residual
# standard deviation (aux.1): the BART sigma recorded at each draw is the aux.1
# of the same iteration. The warmup trace keeps both, every draw at this
# warmup.
warmup_trace <- three$adaptation$trace
# PRECONDITION: every warmup draw of every chain is in the trace
expect_identical(dim(warmup_trace$sigma), c(5L, 3L))
expect_equal(warmup_trace$sigma, warmup_trace$parametric["aux.1", , ], check.attributes = FALSE, tolerance = 1e-12)
# So it does under BART thinning, where the parametric step runs only on the
# sweeps that end an iteration.
thinned_trace <- fit_continuous(chains = 2L, cores = 2L, skip = c(bart = 2L, parametric = 1L))$adaptation$trace
# PRECONDITION: every warmup draw of every chain is in the trace
expect_identical(dim(thinned_trace$sigma), c(5L, 2L))
expect_equal(thinned_trace$sigma, thinned_trace$parametric["aux.1", , ], check.attributes = FALSE, tolerance = 1e-12)

# every pair of chains differs, in the residual standard deviation (aux.1) too
expect_true(chains_differ(three$bart_train))
expect_true(chains_differ(three$parametric))
expect_true(chains_differ(three$parametric["aux.1", , ]))

# Each chain's parametric part draws from a seed of its own: with a user
# offset in place of the BART part, a continuous fit's parametric draws depend
# on nothing else.
offset <- rep(0.1, nrow(df))
expect_true(chains_differ(fit_continuous(chains = 3L, cores = 2L, offset = offset,
                                         offset_type = "bart")$parametric))
# So does its BART part, chain 1's being the one-chain fit's: with a user
# offset in place of the parametric part, a binary fit's BART draws depend on
# nothing else. (bart_args takes no seed; the fit's seed seeds both parts.)
bart_only <- fit_binary(chains = 3L, cores = 2L, offset = offset, offset_type = "parametric")
expect_true(chains_differ(bart_only$bart_train))
expect_identical(bart_only$bart_train[, , 1L],
                 fit_binary(chains = 1L, cores = 1L, offset = offset,
                            offset_type = "parametric")$bart_train[, , 1L])

# an unseeded fit draws its seeds from R's generator and advances it; a seeded
# one leaves the generator as it found it
set.seed(5L)
first <- fit_continuous(chains = 2L, cores = 2L, seed = NA_integer_)
second <- fit_continuous(chains = 2L, cores = 2L, seed = NA_integer_)
expect_true(any(first$bart_train != second$bart_train))
before <- .Random.seed
invisible(fit_continuous(chains = 2L, cores = 2L))
expect_identical(.Random.seed, before)

# How a phase is split into runs cannot move a draw or a kept tree: one
# iteration a run, and runs that end at each progress line, against one run a
# phase. Each progress line counts every chain.
trees <- list(n.trees = 11L, keepTrees = TRUE)
for (fit in list(fit_continuous, fit_binary)) {
  whole <- fit(chains = 2L, cores = 2L, bart_args = trees)
  chunked <- with_options(list(stan4bart.chunk = 1L), fit(chains = 2L, cores = 2L, bart_args = trees))
  expect_identical(draws(chunked), draws(whole))
  expect_identical(predict(chunked, df, type = "indiv.bart"), predict(whole, df, type = "indiv.bart"))
  output <- capture.output(progress <- suppressMessages(fit(chains = 2L, cores = 2L, verbose = 2L,
                                                            refresh = 3L, bart_args = trees)))
  expect_identical(draws(progress), draws(whole))
  expect_identical(grep("^fitting|^starting|^  iter", output, value = TRUE),
                   c("fitting 2 chains on 2 threads", "starting warmup, 5 draws", "  iter 003 / 005",
                     "starting sampling, 5 draws", "  iter 003 / 005"))
}

# The callback sees each chain's draws, the ones a fit keeps; keep_fits = FALSE
# keeps the callback's results alone, the same results. Neither depends on the
# thread count.
callback <- function(draw) c(draw$yhatTrain, draw$parameters[["aux.1"]])
kept <- fit_continuous(chains = 2L, cores = 2L, callback = callback)
n <- nrow(df)
expect_identical(unname(kept$callback[seq_len(n), , ]), unname(kept$bart_train))
expect_identical(unname(kept$callback[n + 1L, , ]), unname(kept$parametric["aux.1", , ]))
expect_identical(fit_continuous(chains = 2L, cores = 2L, callback = callback, keep_fits = FALSE)$callback,
                 kept$callback)
expect_identical(fit_continuous(chains = 2L, cores = 1L, callback = callback)$callback, kept$callback)

# A chain's failure stops every chain with one error naming it, its message
# whole (the forced one runs past 255 characters) and no internal call;
# nothing warns and nothing is rerun. The BART range is the response's own, so
# that no initial fit runs: without lme4, a Suggests, the mixed model's range
# warns that lme4 is missing, a warning before the run and not of the failure.
for (cores in 1:2) {
  warnings <- 0L
  failure <- with_options(list(stan4bart.fail_chain = 2L), withCallingHandlers(
    tryCatch(fit_continuous(chains = 3L, cores = cores, bart_range = "response"),
             error = identity),
    warning = function(w) {
      warnings <<- warnings + 1L
      invokeRestart("muffleWarning")
    }))
  expect_identical(conditionMessage(failure),
                   paste0("chain 2: a failure forced for testing", strrep(".", 300L)))
  expect_null(conditionCall(failure))
  expect_identical(warnings, 0L)
}
expect_error(with_options(list(stan4bart.fail_chain = 0L), fit_continuous(chains = 1L, cores = 1L)),
             "option 'stan4bart.fail_chain' must be a positive whole number")

# cores is one positive whole number
for (cores in list(0L, 1.5, NA_integer_, c(1L, 2L), "2"))
  expect_error(fit_continuous(chains = 2L, cores = cores), "'cores' must be a positive integer")

# The default is mc.cores when that is set, and otherwise dbarts'
# defaultNumThreads, which runs no more than two threads under R CMD check's
# core limit.
threads_line <- function(...)
  grep("^fitting", capture.output(invisible(suppressMessages(fit_continuous(verbose = 1L, ...)))),
       value = TRUE)
local({
  limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", NA)
  on.exit(if (is.na(limit)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else
    Sys.setenv("_R_CHECK_LIMIT_CORES_" = limit))
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")
  expected <- stan4bart:::default_threads(4L)
  if (is.na(expected)) expected <- 1L
  # PRECONDITION: the limit holds
  expect_true(expected <= 2L)
  expect_identical(with_options(list(mc.cores = NULL), threads_line()),
                   paste0("fitting 4 chains on ", expected, if (expected > 1L) " threads" else " thread"))
  expect_identical(with_options(list(mc.cores = 1L), threads_line()), "fitting 4 chains on 1 thread")
})
