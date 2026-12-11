# stan4bart treatment argument

# predictions take their threads from the session when they run, at most 2 here
options(mc.cores = 2L)

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(100, TRUE, TRUE, FALSE)
rm(generateFriedmanData)

df <- with(testData, data.frame(x, g.1, g.2, y, z))

# works with logical treatment
df$z <- df$z > 0

fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                 cores = 1, verbose = -1L, chains = 3, warmup = 7, iter = 13,
                 bart_args = list(n.trees = 11),
                 treatment = z)
expect_inherits(fit, "stan4bartFit")

expect_inherits(fitted(fit, sample = "test"), "numeric")

# a treatment that is no column of the fit's frame is refused, saying which
# way it fails
df$u <- as.numeric(df$z)
form <- y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1)
expect_error(stan4bart(form, df, cores = 1, verbose = -1L, chains = 1, warmup = 1, iter = 2,
                       bart_args = list(n.trees = 3), treatment = u),
             "'u' is not a variable of the formula", fixed = TRUE)
expect_error(stan4bart(form, df, cores = 1, verbose = -1L, chains = 1, warmup = 1, iter = 2,
                       bart_args = list(n.trees = 3), treatment = 3),
             "'treatment' argument must be a character or symbol", fixed = TRUE)

# treatment is a column given as a symbol or a string; an expression is refused
# by saying so, not by looking for its variables
local({
  set.seed(4)
  n <- 40L
  dd <- data.frame(x = rnorm(n), tr = rep(0:1, length.out = n), g = gl(4L, n / 4L))
  dd$y <- dd$x + dd$tr + rnorm(n)
  fit_with <- function(treatment)
    do.call(stan4bart, list(y ~ bart(x) + tr + (1 | g), dd, treatment = treatment, chains = 1L,
                            warmup = 2L, iter = 4L, cores = 1L, verbose = -1L,
                            bart_args = list(n.trees = 3L)))
  expect_inherits(fit_with("tr"), "stan4bartFit")
  for (e in list(quote(tr == 1), quote(factor(tr)), 1, c("tr", "x")))
    expect_error(fit_with(e), "must be a character or symbol naming a column",
                 fixed = TRUE, info = deparse(e))
})

# the counterfactual rows read the offset on the data with the treatment
# flipped: every formula offset() term and an offset argument given as an
# expression, as test = <the flipped data> does, however they reach the
# treatment; a vector is the fit's
local({
  set.seed(4)
  n <- 60L
  dd <- data.frame(u = runif(n), x = rnorm(n), tr = rep(0:1, length.out = n), o = rep(10, n),
                   g = gl(4L, n / 4L), time = runif(n, 1, 2))
  dd$y <- dd$x + 2 * dd$u + 4 * dd$tr + 10 + rnorm(n)
  flipped <- dd
  flipped$tr <- 1 - dd$tr
  args <- list(chains = 1L, warmup = 5L, iter = 15L, cores = 1L, verbose = -1L, seed = 3L,
               bart_args = list(n.trees = 5L, keepTrees = TRUE))
  fit_trt <- function(formula, data = dd, ...)
    do.call(stan4bart, c(list(formula, data, treatment = quote(tr), ...), args))
  fit_test <- function(formula, test, ...)
    do.call(stan4bart, c(list(formula, dd, test = test, ...), args))
  counterfactual <- function(fit) as.vector(fit$test$offset)
  form <- y ~ bart(u) + x + tr + offset(o + 5 * tr) + (1 | g)

  # the run of the ruling: the term at the treatment flipped, not its observed value
  f_term <- fit_trt(form)
  expect_equal(counterfactual(f_term), dd$o + 5 * (1 - dd$tr))
  expect_equal(as.vector(f_term$offset), dd$o + 5 * dd$tr)
  # treatment = reads as test = <the data with the treatment flipped>, and as
  # predict() on them
  f_flip <- fit_test(form, flipped)
  expect_identical(counterfactual(f_term), counterfactual(f_flip))
  expect_identical(extract(f_term, "ev", sample = "test"), extract(f_flip, "ev", sample = "test"))
  expect_equal(unname(predict(f_term, flipped, type = "ev")), unname(extract(f_term, "ev", sample = "test")),
               tolerance = 1e-8)
  treated <- dd$tr == 1
  expect_true(abs(mean(extract(f_term, "ev", sample = "test")[treated]) -
                  mean(predict(f_term, flipped, type = "ev")[treated, ])) < 1e-8)

  # an offset that reaches the treatment only through get() is read as well
  nm <- "tr"
  form_get <- y ~ bart(u) + x + tr + offset(o + 5 * get(nm)) + (1 | g)
  f_get <- fit_trt(form_get)
  expect_equal(counterfactual(f_get), dd$o + 5 * (1 - dd$tr))
  # the same draws as the term that names the treatment outright, and as
  # test = <the flipped data> and predict(), with nm found in the formula's
  # environment on each route
  expect_identical(extract(f_get, "ev", sample = "test"), extract(f_term, "ev", sample = "test"))
  f_get_test <- fit_test(form_get, flipped)
  expect_identical(counterfactual(f_get), counterfactual(f_get_test))
  expect_identical(extract(f_get, "ev", sample = "test"), extract(f_get_test, "ev", sample = "test"))
  expect_equal(unname(predict(f_get, flipped, type = "ev")),
               unname(extract(f_get, "ev", sample = "test")), tolerance = 1e-8)
  f_get_arg <- fit_trt(y ~ bart(u) + x + tr + (1 | g), offset = quote(o + 5 * get(nm)))
  expect_equal(counterfactual(f_get_arg), dd$o + 5 * (1 - dd$tr))

  # offset_test adds to the term read on the flipped data, as it adds on test rows
  f_add <- fit_trt(form, offset_test = 1)
  expect_equal(counterfactual(f_add), dd$o + 5 * (1 - dd$tr) + 1)
  expect_identical(extract(f_add, "ev", sample = "test"),
                   extract(fit_test(form, flipped, offset_test = 1), "ev", sample = "test"))

  # an offset argument that names the treatment
  form_arg <- y ~ bart(u) + x + tr + (1 | g)
  f_arg <- fit_trt(form_arg, offset = quote(o + 5 * tr))
  expect_equal(counterfactual(f_arg), dd$o + 5 * (1 - dd$tr))
  expect_identical(extract(f_arg, "ev", sample = "test"),
                   extract(fit_test(form_arg, flipped, offset = quote(o + 5 * tr), offset_test = NULL),
                           "ev", sample = "test"))
  # offset_test replaces what the argument gives, and keeps the term
  f_arg_given <- fit_trt(form, offset = quote(2 * o), offset_test = 1)
  expect_equal(counterfactual(f_arg_given), dd$o + 5 * (1 - dd$tr) + 1)
  # both the term and the argument
  f_both <- fit_trt(form, offset = quote(3 * tr))
  expect_equal(counterfactual(f_both), dd$o + 5 * (1 - dd$tr) + 3 * (1 - dd$tr))

  # a vector offset is the fit's, and so is an offset that names no treatment
  ov <- seq(0, 1, length.out = n)
  f_vec <- fit_trt(form_arg, offset = ov)
  expect_equal(counterfactual(f_vec), ov)
  f_time <- fit_trt(y ~ bart(u) + x + tr + offset(log(time)) + (1 | g))
  expect_identical(counterfactual(f_time), log(dd$time))
  f_obs <- fit_trt(form_arg, offset = quote(log(time)))
  expect_identical(counterfactual(f_obs), log(dd$time))

  # the subset and a row the fit drops: the counterfactual offset is cut to the
  # fit's rows, as the frame is
  dm <- dd
  dm$x[7L] <- NA
  f_sub <- fit_trt(form, dm, subset = quote(u > 0.3))
  rows <- as.integer(rownames(f_sub$frame))
  expect_true(length(rows) < n && 7L %in% rows)
  expect_equal(counterfactual(f_sub), dm$o[rows] + 5 * (1 - dm$tr[rows]))
  f_sub_arg <- fit_trt(form_arg, dm, subset = quote(u > 0.3), offset = quote(o + 5 * tr))
  expect_equal(counterfactual(f_sub_arg), dm$o[rows] + 5 * (1 - dm$tr[rows]))
  kept <- !is.na(dm$x[rows])
  expect_equal(unname(predict(f_sub, flipped[rows[kept], ], type = "ev")),
               unname(extract(f_sub, "ev", sample = "test")[kept, ]), tolerance = 1e-8)

  # a logical treatment
  dl <- dd
  dl$tr <- dd$tr == 1
  f_lgl <- do.call(stan4bart, c(list(form, dl, treatment = quote(tr)), args))
  expect_equal(counterfactual(f_lgl), dd$o + 5 * (1 - dd$tr))
})

# an offset that cannot be read on the counterfactual rows is named as the user
# wrote it, not as the fit froze it with its data
local({
  set.seed(4)
  n <- 40L
  dd <- data.frame(x = rnorm(n), tr = rep(0:1, length.out = n), o = 10, g = gl(4L, n / 4L))
  dd$y <- dd$x + dd$tr + rnorm(n)
  e <- quote(if (all(tr == dd$tr)) o else stop("boom"))
  msg <- tryCatch(stan4bart(y ~ bart(x) + tr + (1 | g), dd, treatment = tr, offset = if (all(tr == dd$tr)) o else stop("boom"),
                            chains = 1L, warmup = 2L, iter = 4L, cores = 1L, verbose = -1L,
                            bart_args = list(n.trees = 3L)),
                  error = conditionMessage)
  expect_identical(msg, paste0("the offset ", paste(deparse(e), collapse = ""),
                               " could not be read on the counterfactual rows: boom"))
})
