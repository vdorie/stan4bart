# weights, offset/offset_type/offset_test, the end-node sensitivity ('k')
# parameter, and subset

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(80, TRUE, TRUE, FALSE)
rm(generateFriedmanData)

df <- with(testData, data.frame(x, g.1, g.2, y, z))
rm(testData)

# weights ------------------------------------------------------------------

# the warning that predictive draws are asked at rows of a weighted fit that
# have no weights; 'beside' where the weights name a column of the data too
no_weights_warning <- function(to, columns = NULL, beside = FALSE)
  paste0("predictive draws at rows with no weights assume weight 1",
         if (length(columns) > 0L)
           paste0("; add the column", if (length(columns) > 1L) "s", " ",
                  paste0("'", columns, "'", collapse = ", "), " to '", to, "'"),
         if (beside) ", or, for a lookup table, give predict() 'weights'")
# the warnings a call gives, with its value
with_warnings <- function(expr) {
  caught <- character()
  value <- withCallingHandlers(expr, warning = function(cond) {
    caught <<- c(caught, conditionMessage(cond))
    invokeRestart("muffleWarning")
  })
  list(value = value, caught = caught)
}

set.seed(7)
w <- runif(nrow(df), 0.5, 2)
w[c(2L, 11L)] <- 0

fit.w <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                   weights = w,
                   cores = 1, verbose = -1L, chains = 1, warmup = 2, iter = 4,
                   bart_args = list(n.trees = 3))
expect_equal(as.vector(fit.w$weights), w)
expect_true("(weights)" %in% colnames(fit.w$frame))

# with 'treatment' the test rows are the fit's own, so the weights carry over
# without a warning, whether they are a column of the data or an expression;
# the formula does not name the weights, so the fit's frame does not hold them
local({
  df.w <- cbind(df, wt = w)
  for (weights_arg in list(quote(wt), quote(wt * 1)))
  {
    caught <- character()
    fit.wt <- withCallingHandlers(
      eval(bquote(stan4bart(y ~ bart(X1 + X2 + X3 + X5 + X6 + X7 + X8 + X9 + X10) + X4 + z + (1 | g.1), df.w,
                            weights = .(weights_arg), treatment = z,
                            cores = 1, verbose = -1L, chains = 1, warmup = 2, iter = 4,
                            bart_args = list(n.trees = 3)))),
      warning = function(cond) {
        # only the weights warnings are under test; a run this short may
        # draw sampler warnings on some builds
        if (grepl("weights", conditionMessage(cond), fixed = TRUE))
          caught <<- c(caught, conditionMessage(cond))
        invokeRestart("muffleWarning")
      })
    expect_equal(caught, character(), info = deparse(weights_arg))
    expect_equal(fit.wt$test$frame[["(weights)"]], w, info = deparse(weights_arg))
  }
})

# with 'test' the weights are read from the test data by the same expression,
# whether or not the formula names them; test data without them warns and
# carries none
local({
  wt.fit <- 1 + seq_len(nrow(df)) %% 2L
  df.fit <- cbind(df, wt = wt.fit)
  df.test <- cbind(df, wt = 3 - wt.fit)
  form <- y ~ bart(X1 + X2 + X3 + X5 + X6 + X7 + X8 + X9 + X10) + X4 + z + (1 | g.1)
  fit_with_test <- function(weights_arg, test) {
    caught <- character()
    fit <- withCallingHandlers(
      eval(bquote(stan4bart(form, df.fit, weights = .(weights_arg), test = test,
                            cores = 1, verbose = -1L, chains = 1, warmup = 2, iter = 4,
                            bart_args = list(n.trees = 3)))),
      warning = function(cond) {
        # only the weights warnings are under test; a run this short may
        # draw sampler warnings on some builds
        if (grepl("weights", conditionMessage(cond), fixed = TRUE))
          caught <<- c(caught, conditionMessage(cond))
        invokeRestart("muffleWarning")
      })
    list(fit = fit, caught = caught)
  }
  
  for (weights_arg in list(quote(wt), quote(wt * 1)))
  {
    res <- fit_with_test(weights_arg, df.test)
    expect_equal(res$caught, character(), info = deparse(weights_arg))
    expect_equal(res$fit$test$frame[["(weights)"]], df.test$wt, info = deparse(weights_arg))
  }
  
  # no warning at the fit: the test rows are told at the predictive draws,
  # once for each call, and not at the other types
  df.test$wt <- NULL
  res <- fit_with_test(quote(wt), df.test)
  expect_equal(res$caught, character())
  expect_true(is.null(res$fit$test$frame[["(weights)"]]))
  drawn <- with_warnings(extract(res$fit, "ppd", sample = "test"))
  expect_equal(drawn$caught, no_weights_warning("test", "wt"))
  expect_false(anyNA(drawn$value))
  expect_equal(with_warnings(fitted(res$fit, "ppd", sample = "test"))$caught, no_weights_warning("test", "wt"))
  expect_equal(with_warnings(fitted(res$fit, "ev", sample = "test"))$caught, character())
  expect_equal(with_warnings(extract(res$fit, "ev", sample = "test"))$caught, character())
  expect_equal(with_warnings(extract(res$fit, "ppd", sample = "train"))$caught, character())
  expect_equal(with_warnings(fitted(res$fit, "ppd", sample = "train"))$caught, character())

  # a variable of the column's name outside the test frame is not the column,
  # even with the test frame's row count: the rows carry no weight
  wt <- rep(100, nrow(df.test))
  res <- fit_with_test(quote(wt), df.test)
  expect_equal(res$caught, character())
  expect_true(is.null(res$fit$test$frame[["(weights)"]]))
  expect_equal(with_warnings(extract(res$fit, "ppd", sample = "test"))$caught, no_weights_warning("test", "wt"))
  rm(wt)

  # several columns are named, each once
  two <- cbind(df, wa = 1, wb = 2)
  fit_two <- stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), two, weights = wa * wb, test = df,
                       cores = 1, verbose = -1L, chains = 1, warmup = 2, iter = 4, bart_args = list(n.trees = 3))
  expect_equal(with_warnings(extract(fit_two, "ppd", sample = "test"))$caught,
               no_weights_warning("test", c("wa", "wb")))

  # weights given as a value, as do.call writes them, are the training rows'
  # alone, as are those of a variable outside the data that the test rows have
  # no column for: they draw at weight 1 without a warning from the fit,
  # whatever their count, and the draws name the variable
  w.outside <- wt.fit
  for (test in list(df.test, rbind(df.test, df.test[1:6, ]))) {
    for (weights_arg in list(wt.fit, quote(w.outside))) {
      info <- paste(if (is.name(weights_arg)) "variable" else "value", nrow(test), "test rows")
      res <- fit_with_test(weights_arg, test)
      expect_equal(res$caught, character(), info = info)
      expect_true(is.null(res$fit$test$frame[["(weights)"]]), info = info)
      expect_equal(res$fit$weights, wt.fit, info = info)
      drawn <- with_warnings(extract(res$fit, "ppd", sample = "test"))
      expect_equal(drawn$caught, no_weights_warning("test", if (is.name(weights_arg)) "w.outside"), info = info)
      expect_false(anyNA(drawn$value), info = info)
    }
  }

  # a name in the expression that is not a column of the data is read from the
  # test rows where they have it, else from the fit: the test rows take the
  # weights predict takes at them
  k <- 2
  with.k <- cbind(df, wt = 3 - wt.fit, k = 100)
  for (test in list(with.k, with.k[names(with.k) != "k"])) {
    res <- fit_with_test(quote(wt * k), test)
    expect_equal(res$caught, character())
    expect_equal(res$fit$test$frame[["(weights)"]], test$wt * if (is.null(test$k)) 2 else 100)
    expect_equal(res$fit$test$frame[["(weights)"]], stan4bart:::newdata_weights(res$fit, test, nrow(test)))
  }
  rm(k)

  # an expression that reads a column and an outside vector of a value for each
  # training row needs both of the test rows, however many there are
  for (rows in list(1:10, seq_len(nrow(df)))) {
    test <- cbind(df, wt = 3 - wt.fit)[rows, ]
    res <- fit_with_test(quote(wt * w.outside), test)
    expect_true(is.null(res$fit$test$frame[["(weights)"]]))
    expect_equal(with_warnings(extract(res$fit, "ppd", sample = "test"))$caught,
                 no_weights_warning("test", "w.outside", beside = TRUE))
    test$w.outside <- 2
    res <- fit_with_test(quote(wt * w.outside), test)
    expect_equal(res$fit$test$frame[["(weights)"]], test$wt * 2)
  }

  # a missing test weight stops the fit, naming the rows, where it left NaN
  # predictive draws; a row dropped for a missing fixed predictor does not count
  df.test <- cbind(df, wt = 3 - wt.fit)
  df.test$wt[c(2L, 5L)] <- NA
  expect_error(fit_with_test(quote(wt), df.test),
               "the weights of the test rows 2, 5 are missing; fill them or drop those rows from 'test'", fixed = TRUE)
  df.test$wt[5L] <- 1
  expect_error(fit_with_test(quote(wt), df.test),
               paste("the weight of test row 2 is missing; fill it or drop that row from 'test',",
                     "or leave 'test' out and give predict() 'weights' for those rows"), fixed = TRUE)
  # a row that a table outside the data has no weight for is refused alike
  cfg <- list(tab = c(1, 2))
  df.test <- df[1:6, ]
  df.test$z[3L] <- 2
  expect_error(fit_with_test(quote(cfg$tab[z + 1]), df.test),
               paste("the weight of test row 3 is missing; fill it or drop that row from 'test',",
                     "or leave 'test' out and give predict() 'weights' for those rows"), fixed = TRUE)
  df.test <- cbind(df, wt = 3 - wt.fit)
  df.test$wt[c(2L, 5L, 7L, 9L, 11L, 13L, 15L)] <- NA
  expect_error(fit_with_test(quote(wt), df.test),
               "the weights of the test rows 2, 5, 7, 9, 11 and 2 more are missing", fixed = TRUE)
  # a test column of missing values alone is logical: its weights are missing
  # all the same, refused under the default and dropped under na.omit (on a
  # formula with no group, whose terms cannot be built on no rows)
  all.na <- cbind(df, wt = NA)[1:6, ]
  expect_error(fit_with_test(quote(wt), all.na),
               "the weights of the test rows 1, 2, 3, 4, 5 and 1 more are missing; fill them or drop those rows from 'test'",
               fixed = TRUE)
  omitted <- suppressWarnings(stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z, df.fit, weights = wt, test = all.na,
                                        na.action = "na.omit", cores = 1, verbose = -1L, chains = 1, warmup = 2,
                                        iter = 4, bart_args = list(n.trees = 3)))
  expect_equal(as.vector(omitted$test$na.action.all), 1:6)
  expect_equal(nrow(extract(omitted, "ev", sample = "test")), 0L)
  df.test$wt[c(5L, 7L, 9L, 11L, 13L, 15L)] <- 1
  df.test$X4[2L] <- NA
  res <- fit_with_test(quote(wt), df.test)
  expect_equal(res$caught, character())
})

# the test sample reports the rows no component dropped under na.omit and every
# row under na.exclude, and the weights its ppd draws are scaled by are those of
# the rows it reports; weights alternate 1 and 100 so that a row reading a
# neighbor's is a factor of ten off in spread
if (at_home()) local({
  wt <- ifelse(seq_len(nrow(df)) %% 2L == 1L, 1, 100)
  w.vec <- wt
  df.na <- cbind(df, wt = wt)
  df.na$X1[c(3L, 10L)] <- NA
  form <- y ~ bart(X1 + X2 + X3 + X5 + X6 + X7 + X8 + X9 + X10) + X4 + z + (1 | g.1)
  
  # the sd of each reported row's ppd noise in units of its own weight's: 1 when
  # the row is scaled by its own weight
  standardized_spread <- function(fit, w) {
    set.seed(1)
    ev <- extract(fit, "ev", sample = "test")
    ppd <- extract(fit, "ppd", sample = "test")
    sigma <- as.vector(extract(fit, "sigma"))
    sqrt(rowMeans(sweep(ppd - ev, 2L, sigma, "/")^2) * w)
  }
  check_spread <- function(fit, naa, info) {
    reported <- if (naa == "na.omit") setdiff(seq_along(wt), c(3L, 10L)) else seq_along(wt)
    caught <- character()
    s <- withCallingHandlers(standardized_spread(fit, wt[reported]),
                             warning = function(cond) {
                               caught <<- c(caught, conditionMessage(cond))
                               invokeRestart("muffleWarning")
                             })
    expect_equal(caught, character(), info = info)
    expect_equal(length(s), length(reported), info = info)
    expect_equal(is.na(s), reported %in% c(3L, 10L), info = info)
    expect_true(all(s[!is.na(s)] > 0.5 & s[!is.na(s)] < 2), info = info)
  }
  fit_args <- list(cores = 1, verbose = -1L, chains = 1, warmup = 20, iter = 60, seed = 3,
                   bart_args = list(n.trees = 5))
  
  for (naa in c("na.omit", "na.exclude"))
  {
    for (weights_arg in list(quote(wt), quote(w.vec)))
    {
      fit <- do.call(stan4bart, c(list(form, df.na, weights = weights_arg, treatment = quote(z), na.action = naa),
                                  fit_args))
      check_spread(fit, naa, paste("treatment", naa, deparse(weights_arg)))
    }
    
    # the test data hold the weights, and the missing values
    df.fit <- df.na
    df.fit$X1[c(3L, 10L)] <- df$X1[c(3L, 10L)]
    df.fit$wt <- 1
    fit <- do.call(stan4bart, c(list(form, df.fit, weights = quote(wt), test = df.na, na.action = naa),
                                fit_args))
    check_spread(fit, naa, paste("test", naa))
  }
})

expect_error(stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                       weights = rep(-1, nrow(df)),
                       cores = 1, verbose = -1L, chains = 1, warmup = 2, iter = 4,
                       bart_args = list(n.trees = 3)),
             "Negative weights")

expect_error(stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                       weights = as.character(rep(1, nrow(df))),
                       cores = 1, verbose = -1L, chains = 1, warmup = 2, iter = 4,
                       bart_args = list(n.trees = 3)),
             "numeric vector")

# all-zero weights leave no observation in the likelihood; refused up front on
# both response families rather than failing inside the lme4/glm init fits
expect_error(stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                       weights = rep(0, nrow(df)),
                       cores = 1, verbose = -1L, chains = 1, warmup = 2, iter = 4,
                       bart_args = list(n.trees = 3)),
             "all zero")
df.bin <- df
df.bin$y <- as.double(df$y > median(df$y))
expect_error(stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + (1 | g.1), df.bin,
                       weights = rep(0, nrow(df)),
                       cores = 1, verbose = -1L, chains = 1, warmup = 2, iter = 4,
                       bart_args = list(n.trees = 3)),
             "all zero")
rm(df.bin)

# heterogeneous weights rescale the ppd noise: observation-level ppd
# variance should be sigma^2 / weight (regression coverage for the weighted
# noise branch of extract(..., "ppd"))
if (at_home()) {
  set.seed(7)
  w.hetero <- c(rep(4, floor(nrow(df) / 2)), rep(0.25, ceiling(nrow(df) / 2)))

  fit.hetero <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                          weights = w.hetero,
                          cores = 1, verbose = -1L, chains = 1, warmup = 50, iter = 350,
                          bart_args = list(n.trees = 15))
  ev  <- extract(fit.hetero, "ev")
  ppd <- extract(fit.hetero, "ppd")
  resid.var <- apply(ppd - ev, 1, var)
  sigma <- fitted(fit.hetero, "sigma")

  ratio <- mean(resid.var * w.hetero / sigma^2)
  expect_true(ratio > 0.7 && ratio < 1.4)
}

# predictive draws read weights with the fit's meaning -----------------------

# predict reads the weights it is given, or with none the fit's weights column
# from new data that hold it, as a precision: a row's noise is sigma / sqrt(w).
# A row of weight 0 has NA draws by every route, drawn and then set to NA, with
# no warning, so every other row draws what it would at weight 1 there.
local({
  set.seed(5)
  n <- 60L
  d <- data.frame(g = factor(sample(4L, n, TRUE)), x = rnorm(n), u = runif(n),
                  w = rep(c(1, 4), n / 2L), t = rep(0:1, each = n / 2L))
  d$y <- d$x + 3 * d$u + rnorm(4L)[d$g] + rnorm(n, 0, 1 / sqrt(d$w))
  d$w[3L] <- 0
  args <- list(cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
               bart_args = list(n.trees = 5L, keepTrees = TRUE))
  fit <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d, weights = quote(w),
                                   test = d[1:6, ]), args))
  draw <- function(..., expected = character()) {
    set.seed(9)
    drawn <- with_warnings(predict(fit, type = "ppd", ...))
    expect_identical(drawn$caught, expected)
    drawn$value
  }
  nd <- d[1:8, ]
  nd$w[3L] <- 1
  ev <- predict(fit, nd, type = "ev")

  # the column, read as the same weights stated; the noise at weight w is the
  # noise at weight 1 over sqrt(w), from the same stream
  by_column <- draw(nd)
  expect_identical(by_column, draw(nd, weights = nd$w))
  at_one <- draw(nd, weights = 1)
  expect_equal((by_column - ev) * sqrt(nd$w), at_one - ev, tolerance = 1e-12)
  expect_false(isTRUE(all.equal(by_column, at_one)))

  # a weight of 0 holds its row out
  nd$w[3L] <- 0
  held <- draw(nd)
  expect_true(all(is.na(held[3L, ])))
  expect_identical(held[-3L, ], by_column[-3L, ])
  expect_identical(draw(nd, weights = replace(nd$w, 3L, 1))[-3L, ], held[-3L, ])

  # weights stated beside the column win
  expect_identical(draw(nd, weights = 1), at_one)

  # new data without the column draw at weight 1, never reading a variable of
  # its name elsewhere
  nd_without <- nd
  nd_without$w <- NULL
  # and the call says so, once, naming the column to add
  without <- draw(nd_without, expected = no_weights_warning("newdata", "w"))
  w <- rep(100, nrow(nd_without))
  expect_identical(draw(nd_without, expected = no_weights_warning("newdata", "w")), without)
  rm(w)
  # weights of 1, stated or read from a column, draw as none do, on a weighted fit as well
  expect_identical(draw(nd_without, weights = 1), without)
  nd_ones <- nd
  nd_ones$w <- 1
  expect_identical(draw(nd_ones), without)
  sigma <- as.vector(extract(fit, "sigma"))
  set.seed(9)
  expect_equal(without - ev, matrix(rnorm(nrow(nd) * length(sigma), 0, rep(sigma, each = nrow(nd))),
                                    nrow(nd)), check.attributes = FALSE)

  # the expected value reads no weight, but the form of the weights is asked
  # at every type: numbers, one value or one per row
  expect_identical(predict(fit, nd, type = "ev", weights = 2), ev)
  for (type in c("ev", "ppd", "indiv.bart")) {
    expect_error(predict(fit, nd, type = type, weights = "abc"), "'weights' must be numeric or logical", fixed = TRUE)
    expect_error(predict(fit, nd, type = type, weights = factor("a")), "'weights' must be numeric or logical",
                 fixed = TRUE)
    expect_error(predict(fit, nd, type = type, weights = 1:3),
                 "'weights' must be one number or one per newdata row (8)", fixed = TRUE)
    expect_error(predict(fit, nd, type = type, weights = matrix(1, 8L, 2L)),
                 "'weights' must be one number or one per row", fixed = TRUE)
    expect_error(predict(fit, type = type, weights = "abc"), "'weights' must be numeric or logical", fixed = TRUE)
    expect_error(predict(fit, type = type, weights = 1:3),
                 "'weights' must be one number or one per training row (60)", fixed = TRUE)
  }

  # refusals: a missing weight, naming its rows, and weights the fit cannot read
  nd_missing <- nd
  nd_missing$w[c(2L, 5L)] <- NA
  expect_error(predict(fit, nd_missing, type = "ppd"),
               "the weights of the newdata rows 2, 5 are missing; fill them or drop those rows from 'newdata', or state the weights in 'weights'",
               fixed = TRUE)
  expect_error(predict(fit, nd, type = "ppd", weights = replace(nd$w, 4L, NA)),
               "the weight of newdata row 4 is missing; fill it or drop that row from 'newdata' and 'weights'",
               fixed = TRUE)
  # a logical weight is 1 or 0, as predict.lm reads its weights, at every type
  # and with or without newdata
  lw <- rep(c(TRUE, FALSE), length.out = nrow(nd))
  for (type in c("ev", "indiv.bart"))
    expect_identical(predict(fit, nd, type = type, weights = lw), predict(fit, nd, type = type))
  expect_identical(draw(nd, weights = lw), draw(nd, weights = as.numeric(lw)))
  expect_true(all(is.na(draw(nd, weights = lw)[!lw, ])))
  expect_identical(draw(nd, weights = TRUE), draw(nd, weights = 1))
  expect_identical(draw(weights = rep(c(TRUE, FALSE), 30L)), draw(weights = rep(c(1, 0), 30L)))
  expect_identical(predict(fit, type = "ev", weights = rep(TRUE, 60L)), predict(fit, type = "ev"))
  expect_error(predict(fit, nd, type = "ppd", weights = c(TRUE, NA, rep(TRUE, 6L))),
               "the weight of newdata row 2 is missing", fixed = TRUE)

  expect_error(predict(fit, nd, type = "ppd", weights = c(1, 2)),
               "'weights' must be one number or one per newdata row (8)", fixed = TRUE)
  expect_error(predict(fit, nd, type = "ppd", weights = -1),
               "'weights' must be non-negative and finite", fixed = TRUE)
  expect_error(predict(fit, nd, type = "ppd", weights = Inf),
               "'weights' must be non-negative and finite", fixed = TRUE)
  expect_error(predict(fit, nd, type = "ppd", weights = "1"),
               "'weights' must be numeric or logical", fixed = TRUE)
  nd_character <- nd
  nd_character$w <- as.character(nd$w)
  expect_error(predict(fit, nd_character, type = "ppd"),
               "the weights read from 'newdata' (w) must be numeric", fixed = TRUE)

  # the training rows: weight 0 drawn and then NA, and weights stated in
  # place of the fit's
  set.seed(9)
  train <- extract(fit, "ppd")
  expect_true(all(is.na(train[3L, ])))
  expect_identical(draw(), train)
  expect_identical(draw(weights = replace(d$w, 3L, 1))[-3L, ], train[-3L, ])
  expect_error(predict(fit, type = "ppd", weights = replace(d$w, 7L, NA)),
               "the weight of training row 7 is missing; fill it", fixed = TRUE)
  # a weight stated as 0 holds its training row out, the rest drawing as the fit's
  stated <- draw(weights = replace(d$w, 5L, 0))
  expect_true(all(is.na(stated[5L, ])))
  expect_identical(stated[-5L, ], train[-5L, ])

  # the test rows
  set.seed(9)
  test <- extract(fit, "ppd", sample = "test")
  expect_true(all(is.na(test[3L, ])))
  expect_true(all(is.finite(test[-3L, ])))

  # a treatment fit's counterfactual rows carry the fit's weights
  fit_t <- do.call(stan4bart, c(list(y ~ t + x + bart(u) + (1 | g), d, weights = quote(w),
                                     treatment = quote(t)), args))
  # at the fit's weights: its rows are asked at no row without weights, so no warning
  counterfactual <- with_warnings(extract(fit_t, "ppd", sample = "test"))
  expect_equal(counterfactual$caught, character())
  counterfactual <- counterfactual$value
  expect_true(all(is.na(counterfactual[3L, ])))
  expect_true(all(is.finite(counterfactual[-3L, ])))

  # weights given as a value, as do.call writes them, name no column: new rows
  # draw at weight 1
  fit_value <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d, weights = d$w), args))
  ev_value <- predict(fit_value, nd, type = "ev")
  sigma <- as.vector(extract(fit_value, "sigma"))
  set.seed(9)
  by_value <- with_warnings(predict(fit_value, nd, type = "ppd"))
  expect_equal(by_value$caught, no_weights_warning("newdata"))
  by_value <- by_value$value
  expect_equal(with_warnings(predict(fit_value, nd, type = "ev"))$caught, character())
  expect_equal(with_warnings(predict(fit_value, type = "ppd"))$caught, character())
  set.seed(9)
  expect_equal(by_value - ev_value,
               matrix(rnorm(nrow(nd) * length(sigma), 0, rep(sigma, each = nrow(nd))), nrow(nd)),
               check.attributes = FALSE)

  # test weights are held to the same rule at fit time
  test_negative <- d[1:6, ]
  test_negative$w[2L] <- -1
  expect_error(do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d, weights = quote(w),
                                         test = test_negative), args)),
               "the test weights must be non-negative and finite", fixed = TRUE)
})

# an na.exclude fit drew nothing at a row it dropped, so a weight missing there
# is no refusal on the training rows
local({
  set.seed(5)
  n <- 40L
  d <- data.frame(g = factor(sample(4L, n, TRUE)), x = rnorm(n), u = runif(n), w = rep(c(1, 4), n / 2L))
  d$y <- d$x + 3 * d$u + rnorm(4L)[d$g] + rnorm(n)
  args <- list(cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
               bart_args = list(n.trees = 5L, keepTrees = TRUE))
  d_missing <- d
  d_missing$w[4L] <- NA
  fit <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d_missing, weights = quote(w),
                                   na.action = na.exclude), args))
  drawn <- predict(fit, type = "ppd", weights = d_missing$w)
  expect_true(all(is.na(drawn[4L, ])))
  expect_true(all(is.finite(drawn[-4L, ])))
  expect_error(predict(fit, type = "ppd", weights = replace(d_missing$w, 6L, NA)),
               "the weight of training row 6 is missing", fixed = TRUE)
})

# weights of 1 on a fit with none draw as none do
local({
  set.seed(5)
  n <- 40L
  d <- data.frame(g = factor(sample(4L, n, TRUE)), x = rnorm(n), u = runif(n), w = rep(c(1, 4), n / 2L))
  d$y <- d$x + 3 * d$u + rnorm(4L)[d$g] + rnorm(n)
  args <- list(cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
               bart_args = list(n.trees = 5L, keepTrees = TRUE))
  fit <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d), args))
  set.seed(9)
  by_none <- predict(fit, d[1:8, ], type = "ppd")
  set.seed(9)
  expect_identical(predict(fit, d[1:8, ], type = "ppd", weights = 1), by_none)
  set.seed(9)
  by_none <- predict(fit, type = "ppd")
  set.seed(9)
  expect_identical(predict(fit, type = "ppd", weights = 1), by_none)
})

# one stream order for every continuous draw: a fit whose weights are all 1
# draws the predictive draws of the same fit without weights
local({
  set.seed(5)
  n <- 40L
  d <- data.frame(g = factor(sample(4L, n, TRUE)), x = rnorm(n), u = runif(n), w = 1)
  d$y <- d$x + 3 * d$u + rnorm(4L)[d$g] + rnorm(n)
  args <- list(cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
               bart_args = list(n.trees = 5L, keepTrees = TRUE))
  fit_ones <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d, weights = quote(w)), args))
  fit_none <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d), args))
  set.seed(9)
  by_none <- extract(fit_none, "ppd")
  set.seed(9)
  expect_identical(extract(fit_ones, "ppd"), by_none)
})

# a name in the weights expression that is not a column is read at the fit
local({
  set.seed(5)
  n <- 40L
  d <- data.frame(g = factor(sample(4L, n, TRUE)), x = rnorm(n), u = runif(n), w = rep(c(1, 4), n / 2L))
  d$y <- d$x + 3 * d$u + rnorm(4L)[d$g] + rnorm(n)
  args <- list(cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
               bart_args = list(n.trees = 5L, keepTrees = TRUE))
  scale <- 2
  fit <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d, weights = quote(w * scale)), args))
  nd <- d[1:8, ]
  set.seed(9)
  at_fit <- predict(fit, nd, type = "ppd")
  scale <- 100
  set.seed(9)
  expect_identical(predict(fit, nd, type = "ppd"), at_fit)
  rm(scale)
  set.seed(9)
  expect_identical(predict(fit, nd, type = "ppd"), at_fit)
})

# a weights expression that cannot be evaluated at predict is refused naming it
local({
  set.seed(5)
  n <- 40L
  d <- data.frame(g = factor(sample(4L, n, TRUE)), x = rnorm(n), u = runif(n), w = rep(c(1, 4), n / 2L))
  d$y <- d$x + 3 * d$u + rnorm(4L)[d$g] + rnorm(n)
  args <- list(cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
               bart_args = list(n.trees = 5L, keepTrees = TRUE))
  twice <- function(x) x
  fit <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d, weights = quote(twice(w))), args))
  rm(twice)
  expect_error(predict(fit, d[1:8, ], type = "ppd"),
               "the weights read from 'newdata' (twice(w)) could not be evaluated: ", fixed = TRUE)
  expect_error(predict(fit, d[1:8, ], type = "ppd"),
               "state the weights in 'weights'", fixed = TRUE)
})

# weights written d$w read a vector from an object, not a column of the data:
# the fit carries no copy of the data, and new data holding a column of that
# name draw at weight 1
local({
  set.seed(5)
  n <- 40L
  d <- data.frame(g = factor(sample(4L, n, TRUE)), x = rnorm(n), u = runif(n), w = rep(c(1, 4), n / 2L))
  d$y <- d$x + 3 * d$u + rnorm(4L)[d$g] + rnorm(n)
  args <- list(cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
               bart_args = list(n.trees = 5L, keepTrees = TRUE))
  fit <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d, weights = quote(d$w)), args))
  expect_null(fit$weights_requirements)
  expect_null(fit$weights_expr)
  nd <- d[1:8, ]
  set.seed(9)
  by_data <- with_warnings(predict(fit, nd, type = "ppd"))
  # the weights name no column, so the draws say they are at weight 1 and add no column
  expect_equal(by_data$caught, no_weights_warning("newdata"))
  nd$w <- NULL
  set.seed(9)
  again <- with_warnings(predict(fit, nd, type = "ppd"))
  expect_equal(again$caught, no_weights_warning("newdata"))
  expect_identical(again$value, by_data$value)
})

# test = and predict read the same weights at the same rows, or stop alike
local({
  set.seed(5)
  n <- 40L
  d <- data.frame(x = rnorm(n), u = runif(n), w = rep(c(1, 4), n / 2L))
  d$y <- d$x + 3 * d$u + rnorm(n)
  nd <- transform(d[1:6, ], w = 1:6)
  cfg <- list(k = 2, double = function(w) 2 * w, w = d$w)
  needs_ten <- function(w) if (length(w) < 10L) stop("fewer than 10 rows") else w
  fit_with <- function(weights, test = NULL)
    suppressWarnings(eval(bquote(stan4bart(y ~ x + bart(u), d, weights = .(weights), test = test, cores = 1L, verbose = -1L,
                                           chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
                                           bart_args = list(n.trees = 5L, keepTrees = TRUE)))))
  ppd <- function(expr) {
    set.seed(9)
    with_warnings(expr)
  }
  at_test <- function(expr, rows) ppd(extract(fit_with(expr, rows), "ppd", sample = "test"))
  at_predict <- function(expr, rows, ...) ppd(predict(fit_with(expr), rows, type = "ppd", ...))
  # the rows as a list, and what the weights read from an object
  for (case in list(list(quote(w), as.list(nd), 1:6), list(quote(w * cfg$k), nd, 2 * 1:6), list(quote(cfg$double(w)), nd, 2 * 1:6),
                    list(quote(w / cfg[["k"]]), nd, 1:6 / 2), list(quote(w * mean(cfg$w)), as.list(nd), 2.5 * 1:6))) {
    info <- deparse(case[[1L]])
    given <- at_predict(case[[1L]], nd, weights = case[[3L]])
    expect_equal(at_predict(case[[1L]], case[[2L]]), given, info = info)
    test <- at_test(case[[1L]], case[[2L]])
    expect_equal(test$caught, character(), info = info)
    expect_equal(test$value, given$value, check.attributes = FALSE, info = info)
  }
  # weights that a function looks up or works out
  by_table <- function(w) c(3, 1, 4, 1, 5, 9)[w]
  by_long_table <- function(w) {
    table <- data.frame(w = 1:n, weight = n:1)
    table$weight[match(w, table$w)]
  }
  by_switch <- function(w) vapply(as.character(w), switch, 0, "1" = 1, "4" = 4, 2)
  by_cuts <- function(w) c(1, 2, 3)[cut(w, c(0, 3, 5, 100))]
  by_two <- function(x, w) w + findInterval(x, qnorm((1:9) / 10))
  model <- glm(y > 0 ~ x, binomial, d)
  by_model <- function(x) predict(model, data.frame(x = x), type = "response")
  for (expr in list(quote(by_table(w)), quote(by_long_table(w)), quote(by_switch(w)), quote(by_cuts(w)),
                    quote(by_two(x, w)), quote(by_model(x)), quote(cumsum(by_table(w))), quote(cfg$double(w) / mean(cfg$w)))) {
    info <- deparse(expr)
    given <- at_predict(expr, nd, weights = unname(eval(expr, nd)))
    expect_equal(at_predict(expr, nd), given, info = info)
    test <- at_test(expr, nd)
    expect_equal(test$caught, character(), info = info)
    expect_equal(test$value, given$value, check.attributes = FALSE, info = info)
  }
  # a table that a column looks up may have as many values as the data have rows
  per_unit <- seq_len(n) / 10
  sizes <- data.frame(id = n:1, r = per_unit)
  for (expr in list(quote(by_two(x, per_unit[w])), quote(by_table(w) * sizes$r[match(w, sizes$id)]))) {
    info <- deparse(expr)
    given <- at_predict(expr, nd, weights = eval(expr, nd))
    expect_equal(at_predict(expr, nd), given, info = info)
    test <- at_test(expr, nd)
    expect_equal(test$caught, character(), info = info)
    expect_equal(test$value, given$value, check.attributes = FALSE, info = info)
  }
  # given whole to a function it could be the rows' own values
  look_up <- function(w, values) values[w]
  expect_equal(at_predict(quote(look_up(w, sizes$r)), nd)$caught, no_weights_warning("newdata"))
  expect_equal(at_predict(quote(look_up(w, per_unit)), nd)$caught, no_weights_warning("newdata", "per_unit", beside = TRUE))
  # What a function reads inside itself is not looked at: one that hides values of the training rows gives these to
  # other rows, with no message. This is meant.
  hidden <- function(w) w * d$w
  same <- d[n:1, ]
  expect_equal(at_predict(quote(hidden(w)), same), at_predict(quote(hidden(w)), same, weights = same$w * d$w))
  expect_equal(at_test(quote(hidden(w)), same)$caught, character())
  expect_error(suppressWarnings(at_predict(quote(hidden(w)), nd[1:3, ])),
               paste("the weights read from 'newdata' (hidden(w)) must be one number or one per newdata row (3);",
                     "state the weights in 'weights'"), fixed = TRUE)
  expect_error(suppressWarnings(at_test(quote(hidden(w)), nd[1:3, ])),
               paste("the test weights (hidden(w)) must be one number or one per test row (3);",
                     "leave 'test' out and give predict() 'weights' for those rows"), fixed = TRUE)
  # the training rows' values in what is written, beside a function or handed to it
  outside <- d$w
  for (weights in list(quote(by_table(w) * cfg$w), quote(hidden(d$w) * w)))
    expect_equal(at_predict(weights, same)$caught, no_weights_warning("newdata"), info = deparse(weights))
  expect_equal(at_predict(quote(by_table(outside) * w), same)$caught, no_weights_warning("newdata", "outside", beside = TRUE))
  # the function is run for each set of other rows once
  runs <- 0
  counted <- function(w) {
    runs <<- runs + 1
    w + runif(length(w))
  }
  fit <- fit_with(quote(counted(w)))
  at_fit <- runs
  predict(fit, nd, type = "ppd")
  expect_equal(runs, at_fit + 1)
  # rows that lack the column are told of it by its name
  for (weights in list(quote(w), quote(w * cfg$k))) {
    lacks <- as.list(nd)[names(nd) != "w"]
    expect_equal(at_test(weights, lacks)$caught, no_weights_warning("test", "w"))
    expect_equal(at_predict(weights, lacks)$caught, no_weights_warning("newdata", "w"))
  }
  # the training rows' own, however the code reads them
  for (weights in list(quote(cfg$w), quote(cfg$w * exp(x)), quote(ifelse(x > 0, cfg$w, 1)))) {
    expect_equal(at_test(weights, nd)$caught, no_weights_warning("test"), info = deparse(weights))
    expect_equal(at_predict(weights, nd)$caught, no_weights_warning("newdata"), info = deparse(weights))
  }
  # code that stops on the rows
  expect_error(at_test(quote(needs_ten(w)), nd),
               paste("the test weights (needs_ten(w)) could not be evaluated: fewer than 10 rows;",
                     "leave 'test' out and give predict() 'weights' for those rows"), fixed = TRUE)
  expect_error(at_predict(quote(needs_ten(w)), nd),
               paste("the weights read from 'newdata' (needs_ten(w)) could not be evaluated: fewer than 10 rows;",
                     "state the weights in 'weights'"), fixed = TRUE)
  # a column of missing values alone is logical
  expect_error(at_test(quote(w), transform(nd, w = NA)), "the weights of the test rows 1, 2, 3, 4, 5 and 1 more are missing",
               fixed = TRUE)
  expect_error(at_predict(quote(w), transform(nd, w = NA)),
               "the weights of the newdata rows 1, 2, 3, 4, 5 and 1 more are missing", fixed = TRUE)
})

# a qualified name in the weights expression stays as written when the rest is read at the fit
local({
  set.seed(5)
  n <- 40L
  d <- data.frame(g = factor(sample(4L, n, TRUE)), x = rnorm(n), u = runif(n), w = rep(c(1, 4), n / 2L))
  d$y <- d$x + 3 * d$u + rnorm(4L)[d$g] + rnorm(n)
  args <- list(cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
               bart_args = list(n.trees = 5L, keepTrees = TRUE))
  fit <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d, weights = quote(base::pi * w)), args))
  nd <- d[1:8, ]
  ev <- predict(fit, nd, type = "ev")
  set.seed(9)
  by_column <- predict(fit, nd, type = "ppd")
  set.seed(9)
  expect_identical(predict(fit, nd, type = "ppd", weights = pi * nd$w), by_column)
  expect_true(all(is.finite(by_column)))
})

# the fitted ppd message names the rows of weight 0 where the fit has them
local({
  set.seed(5)
  n <- 40L
  d <- data.frame(g = factor(sample(4L, n, TRUE)), x = rnorm(n), u = runif(n), w = rep(c(1, 4), n / 2L))
  d$y <- d$x + 3 * d$u + rnorm(4L)[d$g] + rnorm(n)
  args <- list(cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
               bart_args = list(n.trees = 5L, keepTrees = TRUE))
  d_held <- d
  d_held$w[3L] <- 0
  fit_held <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d_held, weights = quote(w)), args))
  fit_kept <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d, weights = quote(w)), args))
  said <- function(fit) {
    rm(list = ls(stan4bart:::.message_env), envir = stan4bart:::.message_env)
    caught <- character()
    withCallingHandlers(invisible(fitted(fit, "ppd")), message = function(m) {
      caught <<- c(caught, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
    caught
  }
  expect_true(any(grepl("except at the rows of weight 0", said(fit_held), fixed = TRUE)))
  expect_false(any(grepl("except at the rows of weight 0", said(fit_kept), fixed = TRUE)))
})

# on a binary fit a weight is 0 or 1: a 0 holds its row out of the likelihood
# and gives NA predictive draws by every route, where it gave draws of 0
local({
  set.seed(6)
  n <- 80L
  d <- data.frame(g = factor(sample(4L, n, TRUE)), x = rnorm(n), u = runif(n),
                  m = rep(c(1, 1, 0, 1), n / 4L))
  d$y <- as.double(d$x + 3 * d$u + rnorm(n) > 1.5)
  fit <- stan4bart(y ~ x + bart(u) + (1 | g), d, weights = m, test = d[1:8, ],
                   cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
                   bart_args = list(n.trees = 5L, keepTrees = TRUE))
  held <- d$m == 0
  set.seed(9)
  train <- extract(fit, "ppd")
  expect_identical(storage.mode(train), "integer")
  expect_true(all(is.na(train[held, ])))
  expect_true(all(train[!held, ] %in% 0:1))
  set.seed(9)
  expect_true(all(is.na(extract(fit, "ppd", sample = "test")[held[1:8], ])))
  set.seed(9)
  by_column <- predict(fit, d[1:8, ], type = "ppd")
  expect_true(all(is.na(by_column[held[1:8], ])))
  set.seed(9)
  expect_identical(by_column[!held[1:8], ], predict(fit, d[1:8, ], type = "ppd", weights = 1)[!held[1:8], ])
  expect_error(predict(fit, d[1:8, ], type = "ppd", weights = 2),
               "'weights' of a binary fit must be 0 or 1, which keep a row or hold it out", fixed = TRUE)
  test_two <- d[1:8, ]
  test_two$m[1L] <- 2
  expect_error(stan4bart(y ~ x + bart(u) + (1 | g), d, weights = m, test = test_two,
                         cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
                         bart_args = list(n.trees = 5L)),
               "the test weights of a binary fit must be 0 or 1", fixed = TRUE)
})

# offset / offset_type -------------------------------------------------------

off <- rnorm(nrow(df))

# the expected value is the sum of the parts the offset does not replace and
# the offset; a part it replaces has no draws to ask for
for (ot in c("bart", "fixef", "ranef", "parametric", "default")) {
  fit.o <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                     weights = w, offset = off, offset_type = ot,
                     cores = 1, verbose = -1L, chains = 1, warmup = 2, iter = 4,
                     bart_args = list(n.trees = 3))

  ev <- extract(fit.o, "ev")
  kept <- switch(ot,
    bart       = c("indiv.fixef", "indiv.ranef"),
    fixef      = c("indiv.ranef", "indiv.bart"),
    ranef      = c("indiv.fixef", "indiv.bart"),
    parametric = "indiv.bart",
    default    = c("indiv.fixef", "indiv.ranef", "indiv.bart"))
  expected <- Reduce(`+`, lapply(kept, function(type) extract(fit.o, type))) + off
  expect_equal(unname(ev), unname(expected), info = paste("offset_type =", ot))
  for (type in setdiff(c("indiv.fixef", "indiv.ranef"), kept))
    expect_error(extract(fit.o, type), "its offset takes their place", info = paste(ot, type))
}

# offset_test supplies a separate offset applied only to test predictions
df.train <- df[seq_len(floor(0.75 * nrow(df))),]
df.test  <- df[seq.int(floor(0.75 * nrow(df)) + 1L, nrow(df)),]
off.test <- rnorm(nrow(df.test))

fit.ot <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                    df.train, test = df.test, offset_test = off.test,
                    cores = 1, verbose = -1L, chains = 1, warmup = 2, iter = 4,
                    bart_args = list(n.trees = 3))
expect_equal(as.vector(fit.ot$test$offset), off.test)

ev.test <- extract(fit.ot, "ev", sample = "test")
ev.test.components <- extract(fit.ot, "indiv.fixef", sample = "test") +
  extract(fit.ot, "indiv.ranef", sample = "test") + extract(fit.ot, "indiv.bart", sample = "test")
expect_equal(unname(ev.test - ev.test.components), unname(matrix(off.test, nrow(df.test), ncol(ev.test))))

# end-node sensitivity parameter 'k' -----------------------------------------

n.chains <- 2L; n.warmup <- 2L; n.iter <- 5L
fit.k <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                   cores = 1, verbose = -1L, chains = n.chains, warmup = n.warmup, iter = n.iter,
                   bart_args = list(n.trees = 3, k = chi(1.25, Inf)))

k.combined <- extract(fit.k, "k")
expect_equal(length(k.combined), (n.iter - n.warmup) * n.chains)

k.uncombined <- extract(fit.k, "k", combine_chains = FALSE)
expect_equal(dim(k.uncombined), c(n.iter - n.warmup, n.chains))
expect_true(all(k.uncombined > 0))

# subset ----------------------------------------------------------------

fit.subset <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                        subset = X1 > median(X1),
                        cores = 1, verbose = -1L, chains = 1, warmup = 2, iter = 4,
                        bart_args = list(n.trees = 3))
expect_equal(nrow(fit.subset$frame), sum(df$X1 > median(df$X1)))

# rows dropped for a missing value ---------------------------------------

# the weights and the offset are cut to the rows the model keeps, as the
# response and the designs are
local({
  set.seed(3)
  n <- 60L
  d <- data.frame(g = factor(sample(6L, n, TRUE)), x = rnorm(n), u = runif(n), v = runif(n),
                  w = runif(n, 0.5, 2), o = rnorm(n))
  d$y <- d$x + 3 * d$u + rnorm(6L)[d$g] + rnorm(n)
  d$u[c(4L, 17L)] <- NA # the forest's
  d$x[9L] <- NA         # a fixed column's
  d$y[30L] <- NA        # the response's
  d$w[2L] <- 0
  d$s <- !(seq_len(n) %in% c(5L, 11L, 23L, 41L, 55L))
  dropped <- c(4L, 9L, 17L, 30L)

  fit_rows <- function(use_subset, na.action, ...) {
    if (use_subset)
      stan4bart(y ~ x + bart(u + v) + (1 | g), d, weights = w, offset = o, subset = s,
                na.action = na.action, ...)
    else
      stan4bart(y ~ x + bart(u + v) + (1 | g), d, weights = w, offset = o,
                na.action = na.action, ...)
  }

  for (use_subset in c(FALSE, TRUE)) {
    rows <- if (use_subset) which(d$s) else seq_len(n)
    kept <- setdiff(rows, dropped)
    info <- paste("subset:", use_subset)

    fit <- fit_rows(use_subset, na.omit, iter = 0L)
    expect_identical(c(length(fit$weights), length(fit$offset), nrow(fit$X), ncol(fit$reTrms$Zt),
                       nrow(fit$bartData@x), length(fit$bartData@y)),
                     rep(length(kept), 6L), info = info)
    expect_identical(fit$y, d$y[kept], info = info)
    expect_identical(as.vector(fit$weights), d$w[kept], info = info)
    expect_identical(as.vector(fit$offset), d$o[kept], info = info)

    # the fit runs, and what it reports is on the kept rows: the expected value
    # holds each row's own offset, and the predictive draws each row's own weight
    fit <- fit_rows(use_subset, na.omit, cores = 1L, verbose = -1L, chains = 1L, warmup = 3L,
                    iter = 7L, bart_args = list(n.trees = 5L))
    ev <- extract(fit, "ev")
    parts <- extract(fit, "indiv.fixef") + extract(fit, "indiv.ranef") + extract(fit, "indiv.bart")
    expect_equal(ev - parts, matrix(d$o[kept], length(kept), ncol(ev)), check.attributes = FALSE,
                 info = info)
    sigma <- extract(fit, "sigma")
    warned <- character()
    set.seed(11)
    ppd <- withCallingHandlers(extract(fit, "ppd"), warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    # a row of weight zero is drawn as at weight 1 and its draws then set to NA,
    # with no warning, so every other row draws what it would otherwise
    w_drawn <- d$w[kept]
    w_drawn[w_drawn == 0] <- 1
    set.seed(11)
    expected <- matrix(rnorm(length(kept) * length(sigma), 0, rep(sigma, each = length(kept)) / sqrt(w_drawn)),
                       length(kept))
    expected[d$w[kept] == 0, ] <- NA
    expect_identical(warned, character(), info = info)
    expect_equal(ppd - ev, expected, check.attributes = FALSE, info = info)

    # under na.exclude the dropped rows are reported as missing and the kept
    # ones as above
    fit <- fit_rows(use_subset, na.exclude, cores = 1L, verbose = -1L, chains = 1L, warmup = 3L,
                    iter = 7L, bart_args = list(n.trees = 5L))
    ev <- extract(fit, "ev")
    parts <- suppressWarnings(extract(fit, "indiv.fixef") + extract(fit, "indiv.ranef") +
                              extract(fit, "indiv.bart"))
    expect_identical(which(is.na(ev[, 1L])), match(intersect(dropped, rows), rows), info = info)
    expect_equal((ev - parts)[match(kept, rows), ], matrix(d$o[kept], length(kept), ncol(ev)),
                 check.attributes = FALSE, info = info)
    warned <- character()
    ppd <- withCallingHandlers(extract(fit, "ppd"), warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    expect_identical(warned, character(), info = info)
    expect_identical(which(is.na(ppd[, 1L])),
                     sort(match(c(2L, intersect(dropped, rows)), rows)), info = info)
  }
})

# weights and an offset given as integers ----------------------------------

# they are the numbers they hold: the fit is that of the same values as
# doubles, for the range, the parametric sampler and the forest alike
local({
  set.seed(4)
  n <- 80L
  d <- data.frame(g = factor(sample(8L, n, TRUE)), x = rnorm(n), u = runif(n), v = runif(n))
  d$oi <- sample(-3:3, n, TRUE)
  d$od <- as.double(d$oi)
  d$wi <- sample(0:3, n, TRUE)
  d$wd <- as.double(d$wi)
  d$y <- 2 * d$x + 3 * d$u + rnorm(8L)[d$g] + d$od + rnorm(n)
  d$yb <- as.double(d$y > median(d$y))
  d$ai <- as.integer(seq_len(n) %% 4L != 0L)
  d$ad <- as.double(d$ai)
  # the call is evaluated where it is written, so that 'weights' and 'offset'
  # name columns of the data
  short <- function(...) {
    call <- match.call()
    call[[1L]] <- quote(stan4bart)
    call[c("cores", "verbose", "chains", "warmup", "iter", "seed", "bart_range")] <-
      list(1L, -1L, 2L, 5L, 10L, 3L, "lm")
    call$bart_args <- quote(list(n.trees = 5L))
    eval(call, parent.frame())
  }
  same <- function(a, b, info) {
    expect_inherits(a, "stan4bartFit", info = info)
    if (!inherits(a, "stan4bartFit")) return(invisible(NULL))
    expect_identical(typeof(a$offset), "double", info = info)
    expect_identical(typeof(a$weights), "double", info = info)
    expect_identical(a$offset, b$offset, info = info)
    expect_identical(a$weights, b$weights, info = info)
    expect_identical(a$range.bart, b$range.bart, info = info)
    expect_identical(a$parametric, b$parametric, info = info)
    expect_identical(a$bart_train, b$bart_train, info = info)
  }
  formula <- y ~ x + (1 | g) + bart(u + v)
  as_double <- short(formula, d, weights = wd, offset = od)
  same(tryCatch(short(formula, d, weights = wi, offset = oi), error = conditionMessage),
       as_double, "both")
  same(short(formula, d, weights = wd, offset = oi), as_double, "offset")
  same(tryCatch(short(formula, d, weights = wi, offset = od), error = conditionMessage),
       as_double, "weights")
  # PRECONDITION: the offset and the weights reach the draws
  expect_false(identical(as_double$parametric, short(formula, d, weights = wd)$parametric))
  expect_false(identical(as_double$parametric, short(formula, d, offset = od)$parametric))
  # the expected value holds the offset
  ev <- extract(short(formula, d, offset = oi), "ev")
  parts <- extract(short(formula, d, offset = oi), "indiv.fixef") +
    extract(short(formula, d, offset = oi), "indiv.ranef") +
    extract(short(formula, d, offset = oi), "indiv.bart")
  expect_equal(ev - parts, matrix(d$od, n, ncol(ev)), check.attributes = FALSE)

  # a binary response: 0/1 weights and an offset as integers
  binary <- yb ~ x + (1 | g) + bart(u + v)
  same(tryCatch(suppressWarnings(short(binary, d, weights = ai, offset = oi)),
                error = conditionMessage),
       suppressWarnings(short(binary, d, weights = ad, offset = od)), "binary")
})

# a binary fit's weights are 0 or 1, row membership and no precision: its
# predictive draws assume nothing at rows without them, so nothing is said
local({
  set.seed(5)
  n <- 40L
  d <- data.frame(g = factor(sample(4L, n, TRUE)), x = rnorm(n), u = runif(n), w = rep(c(1, 0), n / 2L))
  d$y <- as.double(d$x + 3 * d$u + rnorm(n) > 1.5)
  args <- list(cores = 1L, verbose = -1L, chains = 1L, warmup = 5L, iter = 10L, seed = 2L,
               bart_args = list(n.trees = 5L, keepTrees = TRUE))
  nd <- d[1:8, ]
  nd$w <- NULL
  for (weights_arg in list(quote(w), d$w)) {
    fit <- do.call(stan4bart, c(list(y ~ x + bart(u) + (1 | g), d, weights = weights_arg,
                                     test = nd), args))
    expect_equal(with_warnings(extract(fit, "ppd", sample = "test"))$caught, character())
    expect_equal(with_warnings(fitted(fit, "ppd", sample = "test"))$caught, character())
    expect_equal(with_warnings(predict(fit, nd, type = "ppd"))$caught, character())
  }
  # the refusal of a weight that is no number names what it was given
  expect_error(predict(fit, nd, type = "ppd", weights = "a"),
               "'weights' must be numeric or logical, not a character", fixed = TRUE)
  expect_error(predict(fit, nd, type = "ev", weights = factor("a")),
               "'weights' must be numeric or logical, not a factor", fixed = TRUE)
})
