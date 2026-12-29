# each argument of a call and each term of its formula is worked out once for the
# fit, as lm works them out, so that one that draws random numbers has one value

options(mc.cores = 1L)

set.seed(60)
n <- 90L
d <- data.frame(x = rnorm(n, 3), z = runif(n), v = runif(n, 1, 2), tr = rbinom(n, 1L, 0.5), g = gl(6L, 1L, n),
                s = sample(c("a", "b", "c"), n, TRUE))
d$y <- d$x + d$tr + rnorm(6L)[d$g] + rnorm(n, 0, 0.3)

short <- function(formula, data = d, ...)
  do.call(stan4bart, list(formula, data, ..., chains = 1L, cores = 1L, warmup = 5L, iter = 15L, verbose = -1L,
                          seed = 3L, bart_args = list(n.trees = 4L, keepTrees = TRUE)))
draws <- c("y", "X", "weights", "offset", "parametric", "bart_train")
expect_same_fit <- function(fit, other, parts = draws, info = NA_character_)
  for (part in parts) expect_identical(fit[[part]], other[[part]], info = paste(info, part))

# a function of the user's runs once for the fit, as in lm()
runs <- 0L
f <- function(x) { runs <<- runs + 1L; x }
count <- function(...) { runs <<- 0L; short(...); runs }
expect_identical(count(y ~ x + (1 | g) + bart(z), subset = quote(f(v) > 1.2)), 1L)
expect_identical(count(y ~ x + (1 | g) + bart(z), weights = quote(f(v))), 1L)
for (weights in list(quote(f(d$v)), quote(f(rep(2, 90)))))
  expect_identical(count(y ~ x + (1 | g) + bart(z), weights = weights), 1L, info = deparse1(weights))
expect_identical(count(f(y) ~ x + (1 | g) + bart(z)), 1L)
# and four times more, in an offset or a term, to see that a row's value does not
# depend on the other rows
expect_identical(count(y ~ x + (1 | g) + bart(z), offset = quote(f(v))), 5L)
for (formula in list(y ~ f(x) + bart(z), y ~ x + bart(z + f(v)), y ~ x + (f(x) | g) + bart(z), y ~ x + (1 | f(g)) + bart(z),
                     y ~ f(x) + (f(x) | g) + bart(z + f(x)), y ~ x + offset(f(v)) + bart(z)))
  expect_identical(count(formula), 5L, info = deparse1(formula))
# a missing weight, which has the rows' own values looked at, and a treatment,
# whose fit has to know what subset, weights and response hold just once as well
expect_identical(count(y ~ x + (1 | g) + bart(z), transform(d, x = replace(x, 2L, NA), v = replace(v, 2L, NA)),
                       weights = quote(f(v)), subset = quote(z > 0.1 | f(v) > 0)), 2L)
expect_identical(count(f(y) ~ x + tr + bart(z), treatment = quote(tr), subset = quote(f(v) > 1.2)), 2L)
# on test rows once, those with a missing offset, which are dropped, included
runs <- 0L
on_test <- function(x) { if (length(x) == 20L) runs <<- runs + 1L; x }
fit <- short(y ~ on_test(x) + bart(z + on_test(x)) + offset(v), test = transform(d, v = replace(v, 3L, NA))[1:20, ],
             na.action = na.omit)
expect_identical(runs, 1L)
expect_identical(nrow(fit$test$X), 19L)

# a random subset, plain, is that of the same rows chosen beforehand
with_seed <- function(expr) { set.seed(4); expr }
set.seed(4)
picked <- runif(n) < 0.8
holes <- transform(d, z = replace(z, c(5L, 40L), NA), x = replace(x, 8:9, NA))
for (na.action in list(dbarts::na.keepPredictors, na.omit, na.exclude, function(object) na.omit(object))) {
  random <- with_seed(short(y ~ x + s + (1 + x | g) + bart(z + v), holes, na.action = na.action,
                            subset = quote(runif(90) < 0.8)))
  chosen <- short(y ~ x + s + (1 + x | g) + bart(z + v), holes, na.action = na.action, subset = picked)
  expect_same_fit(random, chosen)
  expect_identical(row.names(random$frame), row.names(chosen$frame))
}
random <- with_seed(stan4bart(y ~ x + tr + bart(z), d, subset = runif(n) < 0.8, treatment = tr, chains = 1L, cores = 1L,
                              warmup = 5L, iter = 15L, verbose = -1L, seed = 3L, bart_args = list(n.trees = 4L)))
chosen <- stan4bart(y ~ x + tr + bart(z), d, subset = picked, treatment = tr, chains = 1L, cores = 1L,
                    warmup = 5L, iter = 15L, verbose = -1L, seed = 3L, bart_args = list(n.trees = 4L))
expect_same_fit(random, chosen, c(draws, "bart_test"))
expect_equal(unname(random$test$X[, "tr"]), 1 - d$tr[picked])
# a random offset keeps the fit's values in the counterfactual rows
for (na.action in list(na.omit, function(object) na.omit(object))) {
  fit <- short(y ~ x + tr + offset(rnorm(90)) + bart(z), holes, offset = quote(v + rnorm(90)), treatment = quote(tr),
               na.action = na.action)
  expect_equal(as.vector(fit$test$offset), as.vector(fit$offset))
}
# an offset with a value for each row of the data is not cut to the fewer rows
# that a function of the user's for 'na.action' returns
v_fit <- lm(y ~ v, d)
own <- function(object) na.omit(object)
halved <- transform(d, x = replace(x, seq(1L, n, 2L), NA))
for (offset_test in list(NULL, 0))
  expect_error(short(y ~ x + tr + bart(z), halved, offset = quote(tr * fitted(v_fit)), offset_test = offset_test,
                     treatment = quote(tr), na.action = own), "has 90 values for the 45 rows")
fit <- short(y ~ x + tr + bart(z), transform(halved, fv = fitted(v_fit)), offset = quote(tr * fv), offset_test = 0,
             treatment = quote(tr), na.action = own)
expect_equal(as.vector(fit$offset), unname(d$tr * fitted(v_fit))[seq(2L, n, 2L)])
# random weights, a random offset and a random term have one value for all parts
beforehand <- with_seed(transform(d, r = x + rnorm(n), w = runif(n, 1, 2), o = rnorm(n)))
random <- with_seed(short(y ~ I(x + rnorm(90)) + bart(z), weights = quote(runif(90, 1, 2)), offset = quote(rnorm(90))))
chosen <- short(y ~ r + bart(z), beforehand, weights = quote(w), offset = quote(o))
expect_same_fit(random, chosen, setdiff(draws, c("X", "parametric")))
expect_identical(unname(random$parametric), unname(chosen$parametric))
fit <- short(y ~ I(x + rnorm(90)) + bart(z + I(x + rnorm(90))))
expect_identical(as.vector(fit$X), as.vector(as.matrix(fit$bartData@x)[, "I(x + rnorm(90))"]))

# a function of the user's for 'na.action' is given text as text, as lm gives it,
# and every text predictor keeps its values
given <- NULL
gone <- transform(d, x = replace(x, 1:4, NA))
own <- function(object) { given <<- object; na.omit(object) }
as_factor <- transform(gone, s = factor(s))
for (formula in list(y ~ x + s + bart(z), y ~ x + bart(z + s), y ~ x + (1 | s) + bart(z), y ~ x + s + (1 + s | g) + bart(z))) {
  info <- deparse1(formula)
  fit <- short(formula, gone, na.action = own)
  expect_true(is.character(given$s), info = info)
  expect_same_fit(fit, short(formula, as_factor, na.action = na.omit), info = info)
  expect_equal(unname(predict(fit, d[5:n, ])), unname(extract(fit)), info = info)
}
fit <- short(y ~ x + s + bart(z + s), gone, na.action = own, test = gone[1:20, ])
expect_identical(colnames(fit$X), c("x", "sb", "sc"))
expect_equal(unname(extract(fit, sample = "test")), unname(predict(fit, d[5:20, ])))

# a group that a function makes is read from the frame, as any term is, and is
# the group of a column made by hand
by_hand <- transform(d, h = interaction(tr, g))
fit <- short(y ~ x + tr + (1 | interaction(tr, g)) + bart(z), treatment = quote(tr))
hand <- short(y ~ x + tr + (1 | h) + bart(z), by_hand)
expect_identical(unname(fit$parametric), unname(hand$parametric))
expect_identical(unname(fit$bart_train), unname(hand$bart_train))
flipped <- transform(d, tr = 1 - tr)
expect_equal(unname(extract(fit, sample = "test")),
             unname(predict(hand, transform(flipped, h = interaction(tr, g)))))
expect_equal(unname(extract(fit, sample = "test")), unname(predict(fit, flipped)))
expect_identical(names(fit$reTrms$flist), "interaction(tr, g)")
by_hand <- transform(d, cv = cut(v, 3), ft = factor(tr))
for (pair in list(list(y ~ x + (1 | factor(g)) + bart(z), y ~ x + (1 | g) + bart(z)),
                  list(y ~ x + (1 + x | factor(g)) + bart(z), y ~ x + (1 + x | g) + bart(z)),
                  list(y ~ x + (1 | cut(v, 3):g) + bart(z), y ~ x + (1 | cv:g) + bart(z)),
                  list(y ~ x + (1 | g / factor(tr)) + bart(z), y ~ x + (1 | g / ft) + bart(z))))
  expect_identical(unname(short(pair[[1L]])$parametric), unname(short(pair[[2L]], by_hand)$parametric),
                   info = deparse1(pair[[1L]]))
# a level that the fit has not is a new group, whichever way it is written
new <- transform(d[1:12, ], g = factor(c("1", "new"))[rep(1:2, 6L)])
fit <- short(y ~ x + (1 | factor(g)) + bart(z))
for (type in c("ev", "indiv.ranef")) expect_identical(dim(predict(fit, new, type = type)), c(12L, 10L))

# a seeded mvbart() call that fails leaves R's generator as it was
set.seed(1)
before <- .Random.seed
expect_error(mvbart(cbind(y, v) ~ x + z, d, n.samples = 3L, n.burn = 2L, n.chains = 1L, n.trees = 3L, seed = 5L,
                    bart_args = list(k = "none")), "'k' must be coercible")
expect_identical(.Random.seed, before)
