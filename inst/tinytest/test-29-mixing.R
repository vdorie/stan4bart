# end-of-fit mixing check: split rank-normalized R-hat of sigma, each group sd
# and the in-sample fit

split_rhat <- stan4bart:::split_rhat
fit_mixing <- stan4bart:::fit_mixing
format_mixing <- stan4bart:::format_mixing

# the helper against posterior::rhat (1.7.0), computed once on these matrices;
# built from sin and cos so that no random stream is involved
pin <- function(n, m, f) outer(seq_len(n), seq_len(m), f)
cases <- list(
  agree     = list(pin(40, 4, function(i, j) sin(i * 1.7 + j * 2.3) + cos(i * i * 0.37 + j)), 0.9944477630),
  shifted   = list(pin(41, 3, function(i, j) sin(i * 0.9 + j) + (j == 2) * 0.8), 1.1527850310),
  trend     = list(pin(30, 2, function(i, j) sin(i * 1.3 + j * 5) + 0.05 * i), 1.1479243606),
  one_chain = list(pin(24, 1, function(i, j) sin(i * 2.1) + cos(i * i * 0.11)), 0.9770982846),
  scale     = list(pin(20, 4, function(i, j) (1 + 3 * (j == 4)) * sin(i * 1.9 + j * 7.1)), 1.3763920699),
  heavy     = list(pin(21, 3, function(i, j) exp(sin(i * 3.3 + j)) * ifelse(i %% 7 == 0, 40, 1)), 1.0474392455),
  ties      = list(pin(16, 3, function(i, j) round(sin(i * 1.1 + j) * 3)), 0.9710777520))
for (nm in names(cases))
  expect_equal(split_rhat(cases[[nm]][[1L]]), cases[[nm]][[2L]], tolerance = 1e-8, info = nm)

# posterior returns NA for a constant quantity and for draws it cannot split
expect_true(is.na(split_rhat(matrix(2, 10, 3))))
expect_true(is.na(split_rhat(matrix(c(1, 2, 3), 3, 1))))
expect_true(is.na(split_rhat(cbind(c(1:9, NA), 1:10))))
# two-valued columns have no variance left once folded: NA, never NaN
for (two in list(matrix(rep(c(0, 1), each = 8), 16, 1), cbind(rep(0, 8), rep(1, 8)), matrix(rep(c(0, 1), 4), 8, 2)))
  expect_identical(split_rhat(two), NA_real_)

# the summary's line: each value as it is, with no star and no key whatever its
# size; an NA is said to be unchecked
expect_identical(format_mixing(c(sigma = 1.09, "g sd" = 1.1, fit = 1.0)),
                 "R-hat: sigma 1.09, g sd 1.10, fit 1.00")
expect_identical(format_mixing(c(sigma = 3.3, "g sd" = 1.02, fit = 1.01)),
                 "R-hat: sigma 3.30, g sd 1.02, fit 1.01")
expect_identical(format_mixing(c(sigma = 1.5, "g sd" = 2.5, fit = NA)),
                 c("R-hat: sigma 1.50, g sd 2.50, fit NA", "NA: could not be checked"))
expect_identical(format_mixing(structure(c(sigma = 1.5, fit = NA), reasons = c(fit = "out of memory"))),
                 c("R-hat: sigma 1.50, fit NA", "NA: could not be checked (out of memory)"))

set.seed(1)
n <- 200
d <- data.frame(g = sample(10, n, TRUE), x1 = rnorm(n), xb = runif(n))
d$y <- 1 + 2 * d$x1 + sin(3 * d$xb) + rnorm(10)[d$g] * 0.7 + rnorm(n) * 0.5
d$z <- as.integer(d$y > 1.5)
# without lme4 a fit with random effects warns that the BART response range or
# the binary start is the plain one; that warning is not under test here
fit_stan4bart <- function(...)
  withCallingHandlers(stan4bart(...), warning = function(cond) {
    if (startsWith(conditionMessage(cond), "lme4 is not installed"))
      invokeRestart("muffleWarning")
  })

args <- list(data = d, cores = 2L, verbose = -1L, seed = 3L, iter = 300L, warmup = 150L,
             bart_args = list(n.trees = 25L))

# a healthy fit is silent, carries the three kinds of quantity, and summary()
# prints them on one line, with no flag
fit <- NULL
expect_silent(fit <- do.call(fit_stan4bart, c(list(y ~ x1 + bart(xb) + (1 | g)), args)))
expect_equal(names(fit$mixing), c("sigma", "g sd", "fit"))
expect_true(all(is.finite(fit$mixing)))
out <- capture.output(print(summary(fit)))
line <- grep("^R-hat: ", out, value = TRUE)
expect_equal(length(line), 1L)
expect_equal(line, format_mixing(fit$mixing)[1L])
expect_false(any(grepl("\\*|over 1", out)))
expect_false(any(grepl("R-hat", capture.output(print(fit)))))

# a fit with no grouping factor has no group sd; a binary fit has no sigma
fit <- do.call(fit_stan4bart, c(list(y ~ x1 + bart(xb)), args))
expect_equal(names(fit$mixing), c("sigma", "fit"))
fit <- do.call(fit_stan4bart, c(list(z ~ x1 + bart(xb) + (1 | g)), args))
expect_equal(names(fit$mixing), c("g sd", "fit"))

# one chain is checked too, by comparing its halves
fit <- NULL
expect_silent(fit <- do.call(fit_stan4bart, c(list(y ~ x1 + bart(xb) + (1 | g)), args[names(args) != "cores"],
                                         list(chains = 1L))))
expect_true(all(is.finite(fit$mixing)))

# warmup draws are never read: the check is the same with them saved
fit_w <- do.call(fit_stan4bart, c(list(y ~ x1 + bart(xb) + (1 | g)), args[names(args) != "cores"],
                              list(chains = 1L, save_warmup = TRUE)))
expect_equal(fit_w$mixing, fit$mixing)

# a planted disagreement is printed as a value, with no star and no key: the
# same fit with one chain's sigma draws moved apart
fit <- do.call(fit_stan4bart, c(list(y ~ x1 + bart(xb) + (1 | g)), args))
sigma_row <- match("aux.1", dimnames(fit$stan)[[1L]])
fit$stan[sigma_row, , 1L] <- fit$stan[sigma_row, , 1L] + 5
fit$mixing <- fit_mixing(fit)
expect_true(fit$mixing[["sigma"]] > 1.1)
expect_true(all(fit$mixing[c("g sd", "fit")] < fit$mixing[["sigma"]]))
out <- capture.output(print(summary(fit)))
line <- grep("^R-hat: ", out, value = TRUE)
expect_true(grepl(sprintf("sigma %.2f,", fit$mixing[["sigma"]]), line, fixed = TRUE))
expect_false(grepl("*", line, fixed = TRUE))
expect_false(any(grepl("over 1", out)))
# print() of the fit says nothing of it
expect_false(any(grepl("R-hat|over 1.1", capture.output(print(fit)))))

# a real fit too short to mix raises no warning, whatever verbose says; its
# R-hats are stored, and its summary prints them
for (verbose in c(-1L, 0L)) {
  warnings <- character()
  short <- withCallingHandlers(
    do.call(fit_stan4bart, c(list(y ~ x1 + bart(xb) + (1 | g)),
                         modifyList(args, list(verbose = verbose, seed = 3L, iter = 12L, warmup = 2L,
                                               bart_args = list(n.trees = 5L))))),
    warning = function(cond) {
      warnings <<- c(warnings, conditionMessage(cond))
      invokeRestart("muffleWarning")
    })
  expect_equal(length(warnings), 0L, info = verbose)
  expect_true(any(short$mixing > 1.1), info = verbose)
}
out <- capture.output(print(summary(short)))
expect_false(any(grepl("\\*|over 1", out)))
expect_true(grepl(sprintf("sigma %.2f", short$mixing[["sigma"]]), grep("^R-hat: ", out, value = TRUE), fixed = TRUE))

# the fit quantity is taken in the sampling loop: each draw's in-sample RMSE is
# the unblocked computation on the whole block of expected values to rounding,
# in the order of the draws and chains, for a stored block and for kept trees,
# with and without parametric parts, and for a binary response (probability
# scale); its R-hat is the R-hat of that computation. Two draws that sit equally
# far from the median are told apart by rounding in the last bits, which the
# R-hat's ranks can amplify to a few parts in a thousand.
unblocked_rmse <- function(fit) {
  ev <- extract(fit, "ev", combine_chains = FALSE)
  d <- dim(ev)
  y <- fit$y
  dropped <- attr(fit$frame, "na.action.all")
  if (inherits(dropped, "exclude")) {
    y <- rep(NA_real_, nrow(fit$frame))
    y[-dropped] <- fit$y
  }
  resid <- ev - y
  dim(resid) <- c(d[1L], d[2L] * d[3L])
  sqrt(colMeans(resid^2, na.rm = TRUE))
}
for (store in c("fits", "trees")) {
  for (form in list(y ~ x1 + bart(xb) + (1 | g), y ~ x1 + bart(xb), z ~ x1 + bart(xb) + (1 | g))) {
    fit <- do.call(fit_stan4bart, c(list(form), args[names(args) != "cores"],
                                    list(chains = 2L, store = store)))
    expected <- unblocked_rmse(fit)
    dims <- dim(fit$stan)[2L:3L]
    expect_identical(dim(fit$fit_rmse), dims)
    expect_identical(dimnames(fit$fit_rmse)$chain, c("chain:1", "chain:2"))
    expect_equal(as.vector(fit$fit_rmse), expected, tolerance = 1e-10, info = store)
    expect_equal(fit$mixing[["fit"]], split_rhat(matrix(expected, dims[1L], dims[2L])),
                 tolerance = 5e-3, info = store)
    expect_equal(fit$mixing[["fit"]], split_rhat(fit$fit_rmse))
    expect_equal(fit_mixing(fit), fit$mixing)
  }
}

# the draws of each chain are its own, whatever the threads: the cores give the
# same values, and so do the chains of a fit and a one-chain fit of the first
form <- y ~ x1 + bart(xb) + (1 | g)
one <- do.call(fit_stan4bart, c(list(form), args[names(args) != "cores"], list(chains = 3L, cores = 1L)))
two <- do.call(fit_stan4bart, c(list(form), args[names(args) != "cores"], list(chains = 3L, cores = 2L)))
expect_identical(one$fit_rmse, two$fit_rmse)
expect_equal(as.vector(one$fit_rmse), unblocked_rmse(one), tolerance = 1e-10)
single <- do.call(fit_stan4bart, c(list(form), args[names(args) != "cores"], list(chains = 1L, cores = 1L)))
expect_identical(single$fit_rmse[, 1L], one$fit_rmse[, 1L])

# a draw's value is of the sampling phase: the warmup draws, kept on request,
# have their own, and the sampling ones do not change with that
kept_warmup <- do.call(fit_stan4bart, c(list(form), args[names(args) != "cores"],
                                        list(chains = 2L, cores = 1L, save_warmup = TRUE)))
dropped_warmup <- do.call(fit_stan4bart, c(list(form), args[names(args) != "cores"],
                                           list(chains = 2L, cores = 1L)))
expect_identical(kept_warmup$fit_rmse, dropped_warmup$fit_rmse)
expect_identical(dim(kept_warmup$warmup$fit_rmse), c(150L, 2L))
expect_identical(dim(kept_warmup$fit_rmse), c(150L, 2L))
expect_false(isTRUE(all.equal(kept_warmup$warmup$fit_rmse, kept_warmup$fit_rmse)))

# the warmup draws' values are the warmup's own, chain by chain, for a stored
# block and with a grouping factor, and a binary response
for (form in list(y ~ x1 + bart(xb), z ~ x1 + bart(xb), y ~ x1 + bart(xb) + (1 | g))) {
  fit <- do.call(fit_stan4bart, c(list(form), args[names(args) != "cores"],
                                  list(chains = 2L, cores = 1L, save_warmup = TRUE)))
  ev <- extract(fit, "ev", combine_chains = FALSE, include_warmup = "only")
  resid <- matrix(ev - fit$y, dim(ev)[1L])
  expect_equal(as.vector(fit$warmup$fit_rmse), sqrt(colMeans(resid^2)), tolerance = 1e-10,
               info = deparse(form))
}

# the value is unweighted, whatever the weights: it is the RMSE of the expected
# value's draws against the response, each row counting once
weighted <- d
for (resp in c("y", "z")) {
  # a probit fit takes only weights of 0 and 1, and a row of weight 0 counts
  weighted$w <- if (resp == "y") rep(c(0.5, 2), length.out = n) else rep(c(0, 1, 1), length.out = n)
  fit <- do.call(fit_stan4bart, c(list(as.formula(paste(resp, "~ x1 + bart(xb) + (1 | g)"))),
                                  modifyList(args, list(data = weighted)), list(weights = weighted$w)))
  expect_equal(as.vector(fit$fit_rmse), unblocked_rmse(fit), tolerance = 1e-10, info = resp)
}

# a run shorter than the phase, which a callback or a progress line sets and the
# stan4bart.chunk option sets for a test, leaves each draw's value in its place
old_options <- options(stan4bart.chunk = 7L)
chunked <- do.call(fit_stan4bart, c(list(form), args[names(args) != "cores"], list(chains = 2L, cores = 1L)))
options(old_options)
expect_identical(chunked$fit_rmse, dropped_warmup$fit_rmse)
called <- do.call(fit_stan4bart, c(list(form), args[names(args) != "cores"],
                                   list(chains = 2L, cores = 1L, callback = function(a, b, c) 0)))
expect_identical(called$fit_rmse, dropped_warmup$fit_rmse)

# the cases the block replay could not take, which took the full block, and a
# fit that keeps no draws: each is the unblocked computation, and a fit with
# keep_fits = FALSE has its twin's values, checked on the fit alone
off <- seq(-1, 1, length.out = n)
for (type in c("default", "fixef", "ranef", "bart", "parametric")) {
  for (form in list(y ~ x1 + bart(xb) + (1 | g), z ~ x1 + bart(xb) + (1 | g))) {
    fit <- do.call(fit_stan4bart, c(list(form), args, list(offset = off, offset_type = type)))
    expect_equal(as.vector(fit$fit_rmse), unblocked_rmse(fit), tolerance = 1e-10, info = type)
    expect_true(is.finite(fit$mixing[["fit"]]), info = type)
    bare <- do.call(fit_stan4bart, c(list(form), args, list(offset = off, offset_type = type,
                                                           keep_fits = FALSE)))
    expect_identical(bare$fit_rmse, fit$fit_rmse, info = type)
    expect_equal(names(bare$mixing), "fit", info = type)
    expect_equal(bare$mixing[["fit"]], fit$mixing[["fit"]], info = type)
  }
}
fit <- do.call(fit_stan4bart, c(list(y ~ x1 + bart(xb) + (1 | g)), args, list(store = "trees", offset = off,
                                                                              offset_type = "bart")))
expect_equal(as.vector(fit$fit_rmse), unblocked_rmse(fit), tolerance = 1e-10)

# na.exclude: the rows the fit used, not the frame's; where the old check took
# the full block, a grouping level only on dropped rows included
holed <- d
holed$g <- factor(as.character(holed$g), levels = c(levels(factor(holed$g)), "new"))
holed$g[1:2] <- "new"
holed$xb[1:2] <- NA
holed$x1[5:6] <- NA
for (resp in c("y", "z")) for (na in list(na.exclude, na.omit)) {
  fit <- do.call(fit_stan4bart, c(list(as.formula(paste(resp, "~ x1 + bart(xb) + (1 | g)"))),
                                  modifyList(args, list(data = holed)), list(na.action = na)))
  expect_equal(as.vector(fit$fit_rmse), unblocked_rmse(fit), tolerance = 1e-10, info = resp)
  expect_true(is.finite(fit$mixing[["fit"]]), info = resp)
}

# the check reads no design: a fit whose designs are gone, which the block
# replay refused with an NA and its reason, has the value it had
fit <- do.call(fit_stan4bart, c(list(y ~ x1 + bart(xb) + (1 | g)), args))
for (strip in list(function(f) { f$reTrms$Zt <- NULL; f }, function(f) { f$X <- NULL; f })) {
  broken <- strip(fit)
  mixing <- fit_mixing(broken)
  expect_equal(names(mixing), c("sigma", "g sd", "fit"))
  expect_identical(mixing, fit$mixing)
  expect_null(attr(mixing, "reasons"))
}

# test data with new and old grouping levels leaves the in-sample value alone
test <- d[1:20, ]
test$g <- factor(rep(c("1", "99"), 10), levels = c(levels(factor(d$g)), "99"))
with_test <- do.call(fit_stan4bart, c(list(y ~ x1 + bart(xb) + (1 | g)), args, list(test = test)))
expect_identical(with_test$fit_rmse, fit$fit_rmse)

# keep_fits = FALSE keeps no other draw, but is checked on the fit alone
bare <- do.call(fit_stan4bart, c(list(y ~ x1 + bart(xb) + (1 | g)), args, list(keep_fits = FALSE)))
expect_null(bare$stan)
expect_null(bare$bart_train)
expect_equal(names(bare$mixing), "fit")
expect_identical(bare$fit_rmse, fit$fit_rmse)
expect_equal(bare$mixing[["fit"]], fit$mixing[["fit"]])
out <- capture.output(print(summary(bare)))
expect_equal(grep("^R-hat: ", out, value = TRUE), format_mixing(bare$mixing)[1L])
