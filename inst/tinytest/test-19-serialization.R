# stan4bart bart-state serialization and lazy pointer rebuild

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(120, TRUE, TRUE, FALSE)
binaryData <- generateFriedmanData(120, TRUE, TRUE, TRUE)
rm(generateFriedmanData)

df <- with(testData, data.frame(x, g.1, g.2, y, z))
df_b <- with(binaryData, data.frame(x, g.1, g.2, y, z))

# Run an expression in a FRESH R session (no callr dependency): write a script
# that inherits this session's library paths, run it with Rscript, and read
# back its saved result. Mirrors the standing reload bug's reproduction - the
# fit's live externalptr dies across the process boundary.
run_in_fresh_session <- function(body_lines) {
  script <- tempfile(fileext = ".R")
  # deparse() wraps long vectors across elements; collapse so the generated
  # line stays one valid expression
  writeLines(c(sprintf(".libPaths(%s)", paste(deparse(.libPaths()), collapse = "")),
               "suppressMessages(library(stan4bart))",
               body_lines),
             script)
  out <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(script)),
                 stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status")
  list(ok = is.null(status) || status == 0L, output = out)
}

# keepTrees fit retains serializable bart state and rebuilds the pointer after reload
if (at_home()) local({

  fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                   cores = 1L, verbose = -1L, chains = 2L,
                   warmup = 2L, iter = 8L,
                   bart_args = list(n.trees = 10L, keepTrees = TRUE))

  # C2: the serializable inputs are retained and a session cache cell exists
  expect_false(is.null(fit$state.bart))
  expect_true(is.environment(fit$bart_env))

  # in-session path is UNCHANGED: getBartSampler returns the original live
  # pointer with no rebuild (the cache cell stays empty)
  expect_identical(stan4bart:::getBartSampler(fit), fit$sampler.bart)
  expect_null(fit$bart_env$ptr)

  # in-session reference values to reproduce after reload
  pred_before  <- predict(fit, df, type = "indiv.bart", combine_chains = TRUE)
  trees_before <- extract(fit, "trees")

  fit_rds   <- tempfile(fileext = ".rds")
  df_rds    <- tempfile(fileext = ".rds")
  pred_rds  <- tempfile(fileext = ".rds")
  trees_rds <- tempfile(fileext = ".rds")
  out_rds   <- tempfile(fileext = ".rds")
  saveRDS(fit, fit_rds)
  saveRDS(df,  df_rds)

  res <- run_in_fresh_session(c(
    sprintf("fit2 <- readRDS(%s)", deparse(fit_rds)),
    sprintf("df2  <- readRDS(%s)", deparse(df_rds)),
    # the live pointer arrives DEAD after reload (this is the standing bug)
    "dead <- !stan4bart:::bart_pointer_is_live(fit2$sampler.bart)",
    # predict/extract for the bart component succeed via the lazy rebuild
    "pred2  <- predict(fit2, df2, type = 'indiv.bart', combine_chains = TRUE)",
    "trees2 <- extract(fit2, 'trees')",
    # rebuilt once and now held in the session cache cell
    "cached <- stan4bart:::bart_pointer_is_live(fit2$bart_env$ptr)",
    sprintf("saveRDS(list(dead = dead, cached = cached), %s)", deparse(out_rds)),
    sprintf("saveRDS(pred2,  %s)", deparse(pred_rds)),
    sprintf("saveRDS(trees2, %s)", deparse(trees_rds))))

  expect_true(file.exists(out_rds), info = paste(res$output, collapse = "\n"))
  flags <- readRDS(out_rds)

  # the reload genuinely killed the live pointer, and the rebuild recovered it
  expect_true(flags$dead)
  expect_true(flags$cached)

  # reloaded predict/extract match the in-session values to tight tolerance
  expect_equal(readRDS(pred_rds),  pred_before, tolerance = 1e-12)
  expect_equal(readRDS(trees_rds), trees_before)
})

# keepTrees = FALSE fit retains no bart state (no object-size change)
local({
  fit0 <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                    cores = 1L, verbose = -1L, chains = 1L,
                    warmup = 2L, iter = 8L,
                    bart_args = list(n.trees = 10L))

  # nothing bart-state related is attached, so the object is byte-for-byte the
  # size it was before C2 (the retained state lands ONLY under keepTrees)
  expect_null(fit0$sampler.bart)
  expect_null(fit0$state.bart)
  expect_null(fit0$bart_env)
  expect_error(predict(fit0, df, type = "indiv.bart"), "bart_args = list(keepTrees = TRUE)", fixed = TRUE)
})

# A serialized external pointer reads back dead in the same session, so the
# rebuild after a reload is reached without a fresh one.
reload <- function(fit) {
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file))
  saveRDS(fit, file)
  readRDS(file)
}
fit_kept <- function(df, chains = 3L, bart_args = list(), ...) {
  stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
            cores = 1L, verbose = -1L, chains = chains, warmup = 7L, iter = 13L, seed = 5L,
            bart_args = c(list(n.trees = 10L, keepTrees = TRUE), bart_args), ...)
}

# predictions take their threads from the session when they run, at most 2 here
options(mc.cores = 2L)

# The rebuild leaves R's generator as it was, or with no seed where there was
# none, so the first prediction that draws has the live fit's draws, as every
# later one has.
local({
  fit <- fit_kept(df, chains = 2L)
  new <- df[1:5, ]
  new$g.1 <- factor("new")
  for (type in c("ppd", "ev")) {
    set.seed(3); live <- predict(fit, new, type = type)
    read <- reload(fit)
    for (time in c("first", "second")) {
      set.seed(3); expect_identical(predict(read, new, type = type), live, info = paste(type, time))
    }
  }
  read <- reload(fit)
  old <- get(".Random.seed", globalenv())
  rm(".Random.seed", envir = globalenv())
  invisible(extract(read, "trees"))
  expect_false(exists(".Random.seed", globalenv(), inherits = FALSE))
  assign(".Random.seed", old, globalenv())
})

# one sampler holds every chain, so a fit carries one copy of the BART data
# whatever its chain count; it is built for the fit rather than being the
# sampler that ran, whose engine goes when the run's handle is collected
local({
  sampler_size <- function(fit) length(serialize(stan4bart:::getBartSampler(fit), NULL))
  fit <- fit_kept(df)
  expect_inherits(fit$sampler.bart, "dbartsSampler")
  expect_identical(fit$sampler.bart$control@n.chains, 3L)
  expect_identical(fit$sampler.bart$control@n.samples, 6L)
  live <- function() .Call(dbarts:::C_dbarts_bartcore_isValidPointer, fit$sampler.bart$pointer)
  expect_true(live())
  invisible(gc())
  expect_true(live())
  expect_true(sampler_size(fit) < 1.2 * sampler_size(fit_kept(df, 1L)))
})

# The fit's sampler is built afresh from the state its run stored, so it holds
# no sweep hook of that run, and a stan4bart creation on it, which registers
# its own hook only after its creation draw, starts as on another restore.
local({
  captured <- NULL
  invisible(suppressMessages(trace("stan4bart_fit_chains", where = asNamespace("stan4bart"),
                                   print = FALSE,
                                   tracer = function() captured <<- as.list(parent.frame()))))
  fit <- tryCatch(fit_kept(df, 2L), finally = invisible(suppressMessages(
    untrace("stan4bart_fit_chains", where = asNamespace("stan4bart")))))
  created <- function(sampler) {
    control.stan <- captured$control.stan
    control.stan$seed <- 99L
    handle <- .Call(stan4bart:::C_stan4bart_create, sampler$getPointer(), captured$control.bart,
                    captured$data.stan, control.stan, captured$control.common)
    .Call(stan4bart:::C_stan4bart_run, handle, 2L, TRUE)
  }
  expect_identical(created(fit$sampler.bart), created(stan4bart:::getBartSampler(reload(fit))))
})

# the threads a prediction runs on are read from the session when it runs,
# never from the fit, they reach dbarts, and the draws are the same at every
# count; the cutoff below which a prediction stays on one thread is set so
# that it never does, and at the default one these fits stay there
local({
  partition <- function() {
    split <- .Call(dbarts:::C_dbarts_bartcore_lastPredictPartition)
    c(resolved = split$resolved, n.workers = split$n.workers)
  }
  fit <- reload(fit_kept(df, bart_args = list(predictParallelCutoff = 1L)))
  op <- options(mc.cores = NULL)
  on.exit(options(op))
  default <- stan4bart:::default_threads(3L)
  expect_identical(stan4bart:::prediction_threads(3L),
                   if (is.na(default)) 1L else as.integer(min(default, 3L)))
  for (cores in 1:5) {
    options(mc.cores = cores)
    expect_identical(stan4bart:::prediction_threads(3L), cores, info = cores)
  }
  for (cores in list(0L, 1.5, "2", 1:2)) {
    options(mc.cores = cores)
    expect_error(stan4bart:::prediction_threads(3L), "option 'mc.cores' must be a positive integer",
                 fixed = TRUE)
  }

  asked <- new.env()
  asked$threads <- integer()
  invisible(suppressMessages(trace("prediction_threads", where = asNamespace("stan4bart"),
                                   print = FALSE,
                                   exit = bquote(assign("threads", c(.(asked)$threads,
                                                                     returnValue()),
                                                        envir = .(asked))))))
  draws <- tryCatch(lapply(1:2, function(cores) {
    options(mc.cores = cores)
    predicted <- predict(fit, df, type = "indiv.bart", combine_chains = FALSE)
    expect_identical(unname(partition()), rep(min(cores, 3L), 2L), info = cores)
    recomputed <- stan4bart:::recompute_bart_block(fit, "train")
    expect_identical(unname(partition()), rep(min(cores, 3L), 2L), info = cores)
    list(predict = predicted, recomputed = recomputed)
  }), finally = invisible(suppressMessages(
    untrace("prediction_threads", where = asNamespace("stan4bart")))))
  expect_identical(asked$threads, c(1L, 1L, 2L, 2L))
  expect_identical(draws[[1L]], draws[[2L]])

  options(mc.cores = 2L)
  invisible(predict(fit_kept(df), df, type = "indiv.bart"))
  expect_identical(partition(), c(resolved = 2L, n.workers = 1L))
})

# a continuous fit's kept trees replay to its stored fits after a reload,
# every chain through one sampler at the one response range the fit fixed
local({
  fit <- fit_kept(df)

  # every chain ended warmup on the range the fit records
  mappings <- vapply(fit$state.bart$state, function(state) state$fit.scale, double(2L))
  expect_identical(mappings, matrix(fit$range.bart, 2L, 3L))

  stored <- extract(fit, "indiv.bart", combine_chains = FALSE)
  expect_equal(predict(fit, df, type = "indiv.bart", combine_chains = FALSE), stored,
               tolerance = 1e-10, check.attributes = FALSE)

  fit2 <- reload(fit)
  expect_false(stan4bart:::bart_pointer_is_live(fit2$sampler.bart))
  expect_equal(predict(fit2, df, type = "indiv.bart", combine_chains = FALSE), stored,
               tolerance = 1e-10, check.attributes = FALSE)
  expect_equal(predict(fit2, df, type = "ev"), extract(fit, "ev"), tolerance = 1e-10)
  expect_identical(stan4bart:::getBartSampler(fit2)$control@n.chains, 3L)
  expect_identical(extract(fit2, "trees"), extract(fit, "trees"))
  expect_identical(extract(fit2, "trees", chainNums = c(3L, 1L)),
                   extract(fit, "trees", chainNums = c(3L, 1L)))
  expect_identical(rle(extract(fit2, "trees", chainNums = c(3L, 1L))$chain)$values, c(3L, 1L))

  # the restored sampler reports that range, as the width and the midpoint
  # dbarts's getLeafPrior reads off the sampler
  for (restored in list(fit, fit2)) {
    leafPrior <- stan4bart:::getBartSampler(restored)$getLeafPrior()
    expect_identical(leafPrior$response.scale, diff(fit$range.bart))
    expect_equal(leafPrior$response.shift, mean(fit$range.bart), tolerance = 1e-12)
  }

  # an offset on the sampler's data moves neither the range nor the trees' fit
  withOffset <- fit
  withOffset$bartData <- dbarts::dbartsData(y ~ . - g.1 - g.2 - X4 - z, df, offset = 100 * df$X1)
  withOffset <- reload(withOffset)
  expect_equal(predict(withOffset, df, type = "indiv.bart", combine_chains = FALSE), stored,
               tolerance = 1e-10, check.attributes = FALSE)
  offsetSampler <- stan4bart:::getBartSampler(withOffset)
  expect_identical(model.offset(model.frame(offsetSampler$data)), 100 * df$X1)
  expect_identical(offsetSampler$data@response.range, fit$range.bart)
  # and a fit given an offset and weights predicts the same after a reload
  offsetFit <- fit_kept(df, weights = rep_len(1:2, nrow(df)), offset = 10 * df$X1)
  expect_equal(predict(reload(offsetFit), df, offset = 10 * df$X1, type = "ev"), extract(offsetFit, "ev"),
               tolerance = 1e-10)

  # the reloaded trees are tied to the fits the run stored: a leaf's value is
  # its share of the fit in the one unit every chain shares, so over a draw's
  # leaves the values weighted by their row counts, times the range's width
  # and plus its middle on every row, sum to that draw's stored fits
  trees <- extract(fit2, "trees")
  leaves <- trees[trees$var == -1L, ]
  leafSums <- tapply(leaves$n * leaves$value, list(leaves$sample, leaves$chain), sum)
  storedSums <- leafSums * diff(fit$range.bart) + nrow(df) * mean(fit$range.bart)
  expect_equal(storedSums, apply(stored, c(2L, 3L), sum), tolerance = 1e-10, check.attributes = FALSE)
})

# a fit whose samplers were removed saves smaller and rebuilds them from its
# states, after a reload and in session
local({
  fit <- fit_kept(df)
  stored <- extract(fit, "indiv.bart", combine_chains = FALSE)
  trees <- extract(fit, "trees")

  slim <- fit
  slim$sampler.bart <- NULL
  expect_true(length(serialize(slim, NULL)) < length(serialize(fit, NULL)))
  slim2 <- reload(slim)
  expect_equal(predict(slim2, df, type = "indiv.bart", combine_chains = FALSE), stored,
               tolerance = 1e-10, check.attributes = FALSE)
  expect_equal(predict(slim2, df, type = "ev"), extract(fit, "ev"), tolerance = 1e-10)
  expect_identical(extract(slim2, "trees"), trees)

  expect_equal(predict(slim, df, type = "indiv.bart", combine_chains = FALSE), stored,
               tolerance = 1e-10, check.attributes = FALSE)
  expect_identical(extract(slim, "trees"), trees)

  # the rebuild is kept in the environment every copy shares, which saving
  # writes; clearing it too makes the file smaller again (sizes compared at
  # one moment, the formula's environment being saved with the fit)
  expect_false(is.null(slim$bart_env$ptr))
  cachedSize <- length(serialize(slim, NULL))
  slim$bart_env$ptr <- NULL
  expect_true(length(serialize(slim, NULL)) < 0.9 * cachedSize)
  expect_true(length(serialize(slim, NULL)) < length(serialize(fit, NULL)))
  slim3 <- reload(slim)
  expect_equal(predict(slim3, df, type = "indiv.bart", combine_chains = FALSE), stored,
               tolerance = 1e-10, check.attributes = FALSE)
})

# a fit saved by stan4bart 0.0-13 or earlier holds its sampler as a bare
# pointer and no stored state, its trees having died with its session
local({
  old <- fit_kept(df, 2L)
  old$sampler.bart <- old$sampler.bart$pointer
  old$state.bart <- NULL
  old$bart_env <- NULL
  old <- reload(old)
  refit <- "stan4bart 0.0-13 and earlier kept only in the session that made the fit; refit the model"
  expect_error(predict(old, df, type = "indiv.bart"), refit, fixed = TRUE)
  expect_error(predict(old, df), refit, fixed = TRUE)
  expect_error(extract(old, "trees"), refit, fixed = TRUE)
})

# keep_fits = FALSE stores of the draws only sigma's, the fixed coefficients'
# and the covariance factor's, but the kept trees give the BART component all
# the same, at the training rows as store = "trees" does, and the coefficients
# the fixed part; every other type reads the draws, and each call says so
local({
  bare <- fit_kept(df, 2L, keep_fits = FALSE)
  trees <- fit_kept(df, 2L, store = "trees")
  expect_null(bare$parametric)
  expect_identical(predict(bare, df, type = "indiv.bart", combine_chains = FALSE),
                   predict(trees, df, type = "indiv.bart", combine_chains = FALSE))
  expect_identical(predict(bare, type = "indiv.bart"), predict(trees, type = "indiv.bart"))
  expect_identical(extract(bare, "indiv.bart", combine_chains = FALSE),
                   extract(trees, "indiv.bart", combine_chains = FALSE))
  expect_identical(fitted(bare, "indiv.bart"), fitted(trees, "indiv.bart"))
  expect_equal(extract(bare, "indiv.bart", combine_chains = FALSE),
               predict(bare, df, type = "indiv.bart", combine_chains = FALSE),
               tolerance = 0, check.attributes = FALSE)
  unstored <- function(verb, type)
    paste0(verb, " with type '", type, "' reads the fit's draws, which keep_fits = FALSE does not store")
  for (type in c("ev", "ppd", "indiv.ranef")) {
    expect_error(predict(bare, df, type = type), unstored("predict", type), fixed = TRUE)
    expect_error(predict(bare, type = type), unstored("predict", type), fixed = TRUE)
    expect_error(extract(bare, type), unstored("extract", type), fixed = TRUE)
  }
  for (draws_of in list(as.array, as.matrix)) for (include_warmup in list(FALSE, TRUE, "only"))
    expect_error(draws_of(bare, include_warmup = include_warmup),
                 "as.array() and as.matrix() read the fit's draws, which keep_fits = FALSE does not store",
                 fixed = TRUE)
  for (type in c("ranef", "varcount", "parametric"))
    expect_error(extract(bare, type), unstored("extract", type), fixed = TRUE)
  expect_identical(predict(bare, df, type = "indiv.fixef"), predict(trees, df, type = "indiv.fixef"))
  expect_identical(predict(bare, type = "indiv.fixef"), predict(trees, type = "indiv.fixef"))
  expect_identical(fitted(bare, "indiv.fixef"), fitted(trees, "indiv.fixef"))
  for (type in c("fixef", "indiv.fixef", "sigma", "Sigma"))
    expect_identical(extract(bare, type, combine_chains = FALSE),
                     extract(trees, type, combine_chains = FALSE), info = type)
  for (type in c("ev", "ppd", "indiv.ranef"))
    expect_error(fitted(bare, type), unstored("fitted", type), fixed = TRUE)
  expect_error(fitted(bare), "fitted with type 'ev'", fixed = TRUE)
  expect_identical(fitted(bare, "fixef"), fitted(trees, "fixef"))

  # without kept trees there is nothing to replay
  untreed <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                       cores = 1L, verbose = -1L, chains = 1L, warmup = 2L, iter = 4L,
                       keep_fits = FALSE, bart_args = list(n.trees = 10L))
  for (route in list(function() predict(untreed, df, type = "indiv.bart"),
                     function() predict(untreed, type = "indiv.bart"),
                     function() extract(untreed, "indiv.bart"),
                     function() fitted(untreed, "indiv.bart")))
    expect_error(route(), "bart_args = list(keepTrees = TRUE)", fixed = TRUE)
})

# rows of weight zero: a fit with zero weights on every second row, saved and
# read back, predicts its stored fits
local({
  w <- rep_len(c(1.5, 0), nrow(df))
  fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                   weights = w, cores = 1L, verbose = -1L, chains = 2L, warmup = 7L, iter = 13L,
                   seed = 5L, bart_args = list(n.trees = 10L, keepTrees = TRUE))
  stored <- extract(fit, "indiv.bart", combine_chains = FALSE)
  fit2 <- reload(fit)
  expect_false(stan4bart:::bart_pointer_is_live(fit2$sampler.bart))
  expect_equal(predict(fit2, df, type = "indiv.bart", combine_chains = FALSE), stored,
               tolerance = 1e-10, check.attributes = FALSE)
  # the range read the rows of positive weight alone
  expect_true(diff(fit$range.bart) <= diff(range(df$y[w > 0])))
})

# a binary fit's mapping is fixed, and its kept trees replay to its stored fits
# the same way
local({
  fit <- fit_kept(df_b)

  mappings <- vapply(fit$state.bart$state, function(state) state$fit.scale, double(2L))
  expect_identical(anyDuplicated(mappings, MARGIN = 2L), 2L)

  stored <- extract(fit, "indiv.bart", combine_chains = FALSE)
  expect_equal(predict(fit, df_b, type = "indiv.bart", combine_chains = FALSE), stored,
               tolerance = 1e-10, check.attributes = FALSE)

  fit2 <- reload(fit)
  expect_false(stan4bart:::bart_pointer_is_live(fit2$sampler.bart))
  expect_equal(predict(fit2, df_b, type = "indiv.bart", combine_chains = FALSE), stored,
               tolerance = 1e-10, check.attributes = FALSE)
  expect_equal(predict(fit2, df_b, type = "ev"), extract(fit, "ev"), tolerance = 1e-10)
})

# the bundle holds no sampler data: a rebuild makes it again from the fit's
# bartData by the call the fit made, so a reloaded fit predicts as the live one
# does, with the weights, the cut settings and a prior read from where the
# user wrote it all held by value
local({
  make <- function(df, weights = NULL) {
    kk <- 3
    stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
              cores = 1L, verbose = -1L, chains = 2L, warmup = 7L, iter = 13L, seed = 5L,
              weights = weights,
              bart_args = list(n.trees = 10L, keepTrees = TRUE, leaf.prior = normal(k = kk),
                               n.cuts = 15, useQuantiles = TRUE))
  }
  for (case in list(list(df = df, w = NULL), list(df = df, w = rep(c(1, 2), length.out = nrow(df))),
                    list(df = df, w = rep_len(c(1.5, 0), nrow(df))),
                    list(df = df_b, w = NULL))) {
    fit <- make(case$df, weights = case$w)
    expect_null(fit$state.bart$data)
    expect_false(is.null(fit$state.bart$spec))
    expect_identical(get("kk", fit$state.bart$spec$env), 3)
    rebuilt <- stan4bart:::rebuild_bart_data(fit)
    live <- fit$sampler.bart$data
    expect_identical(model.frame(rebuilt), model.frame(live))
    expect_identical(rebuilt@n.cuts, live@n.cuts)
    expect_identical(rebuilt@useQuantiles, TRUE)
    expect_identical(rebuilt@sigma, live@sigma)
    fit2 <- reload(fit)
    expect_identical(predict(fit2, case$df, type = "indiv.bart", combine_chains = FALSE),
                     predict(fit, case$df, type = "indiv.bart", combine_chains = FALSE))
    expect_identical(extract(fit2, "trees"), extract(fit, "trees"))
    expect_identical(stan4bart:::getBartSampler(fit2)$getLeafPrior(), fit$sampler.bart$getLeafPrior())
    expect_identical(stan4bart:::getBartSampler(fit2)$data, live)
  }
})

# the rebuild makes the data alone: a prior that calls a function the reading
# session lacks (myk is local here, and a saved fit holds no function a call
# names) is not run again
local({
  myk <- function() 2
  fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 | g.2), df,
                   cores = 1L, verbose = -1L, chains = 1L, warmup = 2L, iter = 8L, seed = 5L,
                   bart_args = list(n.trees = 10L, keepTrees = TRUE, leaf.prior = normal(k = myk())))
  fit2 <- reload(fit)
  expect_identical(stan4bart:::rebuild_bart_data(fit2)@n.cuts, fit$sampler.bart$data@n.cuts)
  expect_identical(stan4bart:::getBartSampler(fit2)$data, fit$sampler.bart$data)
})
