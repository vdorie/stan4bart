# the counterfactual rows of a treatment fit hold what predict() gives for the
# fit's rows with the treatment flipped, whatever reads the treatment

options(mc.cores = 1L)

set.seed(57)
n <- 80L
d <- data.frame(x = rnorm(n, 3, 2), z = runif(n), v = runif(n, 1, 2), tr = rbinom(n, 1L, 0.5), g = gl(4L, n / 4L))
d$y <- d$x + 2 * d$tr * d$x + rnorm(n, 0, 0.3)
flipped <- transform(d, tr = 1 - tr)

# at the workspace, where a user's function and objects are found
fit_trt <- function(formula, data = d, treatment = quote(tr), ...)
  do.call(stan4bart, list(formula, data, treatment = treatment, ..., chains = 1L, cores = 1L, warmup = 5L,
                          iter = 15L, verbose = -1L, seed = 3L, bart_args = list(n.trees = 4L, keepTrees = TRUE)))
stop_of <- function(...) tryCatch({ fit_trt(...); "none" }, error = conditionMessage)
# the largest difference from predict(), and whether the same rows are missing
expect_as_predicted <- function(fit, new = flipped, type = "ev", info)
{
  set.seed(8)
  test <- extract(fit, type, sample = "test")
  set.seed(8)
  expect_equal(unname(test), unname(predict(fit, new, type = type)), tolerance = 1e-10, info = info)
}

times <- function(a, b) a * b
nm <- "tr"
v2 <- d$v
terms <- list(
  y ~ x + tr + tr:x + bart(z),
  y ~ x + tr + I(tr * x) + bart(z),
  y ~ tr + I(tr == 1):x + bart(z),
  y ~ x + tr + ifelse(tr == 1, x, 0) + bart(z),
  y ~ tr + factor(tr):x + bart(z),
  y ~ x + tr + poly(tr * x, 2) + bart(z),
  y ~ x + tr + scale(tr * x) + bart(z),
  y ~ x + tr + times(tr, x) + bart(z),
  y ~ x + tr + I(get(nm) * x) + bart(z),
  y ~ x + tr + I(tr * v2) + bart(z),
  y ~ x + tr + I(tr * x - mean(d$tr * d$x)) + bart(z),
  y ~ x + paste(tr, x > 3) + bart(z),
  y ~ x + tr + (I(tr * x) | g) + bart(z),
  y ~ x + tr + us(1 + scale(tr * x) | g) + bart(z),
  y ~ x + tr + diag(1 + I(tr * x) | g) + bart(z),
  y ~ x + tr + bart(z + I(tr * x)),
  y ~ x + tr + bart(z + factor(tr) + scale(tr * x)),
  y ~ x + tr + I(tr * x) + offset(tr * x) + bart(z),
  # the treatment in no term by itself
  y ~ x + I(tr * x) + bart(z),
  y ~ factor(tr) * x + bart(z),
  y ~ x + offset(2 * tr * x) + bart(z))
with_v2 <- cbind(flipped, v2 = v2)
for (formula in terms) expect_as_predicted(fit_trt(formula), with_v2, info = deparse1(formula))

# the columns themselves, a center being the training rows'
fit <- fit_trt(y ~ x + tr + I(tr * x) + scale(tr * v) + bart(z + I(tr * z)))
expect_equal(unname(fit$test$X[, "I(tr * x)"]), (1 - d$tr) * d$x)
expect_equal(unname(fit$test$X[, "scale(tr * v)"]), ((1 - d$tr) * d$v - mean(d$tr * d$v)) / sd(d$tr * d$v))
expect_equal(unname(as.matrix(fit$bartData@x.test)[, "I(tr * z)"]), (1 - d$tr) * d$z)
expect_equal(unname(fit$X[, "I(tr * x)"]), d$tr * d$x)
for (type in c("indiv.fixef", "indiv.bart", "ppd")) expect_as_predicted(fit, type = type, info = type)
expect_equal(unname(fitted(fit, sample = "test")), unname(rowMeans(extract(fit, sample = "test"))))

# the training draws are those of the fit without 'treatment'
plain <- fit_trt(y ~ x + tr + I(tr * x) + scale(tr * v) + bart(z + I(tr * z)), treatment = NULL)
for (part in c("parametric", "bart_train", "X", "y")) expect_identical(fit[[part]], plain[[part]], info = part)

# a logical treatment, contrasts, a subset that reads the treatment, stored trees
# and a binary response
logical <- transform(d, tr = tr == 1)
expect_as_predicted(fit_trt(y ~ x + tr + I(tr * x) + bart(z), logical), transform(logical, tr = !tr), info = "logical")
expect_as_predicted(fit_trt(y ~ tr + factor(tr):x + bart(z), contrasts = list("factor(tr)" = "contr.sum")),
                    info = "contrasts")
picked <- d$z > 0.6 | d$tr == 1
expect_as_predicted(fit_trt(y ~ x + tr + I(tr * x) + bart(z), subset = quote(z > 0.6 | tr == 1)), flipped[picked, ],
                    info = "subset")
expect_as_predicted(fit_trt(y ~ x + tr + bart(z + I(tr * x)), store = "trees"), info = "trees")
expect_as_predicted(fit_trt(b ~ x + tr + I(tr * x) + bart(z), transform(d, b = as.numeric(y > 6))),
                    info = "binary")

# without 'data', the treatment and the rest are in the formula's environment
local({
  y <- setNames(d$y, paste0("r", seq_len(n))); x <- d$x; z <- d$z; tr <- d$tr
  fit <- fit_trt(y ~ x + tr + I(tr * x) + bart(z), NULL, subset = d$z > 0.3)
  expect_equal(unname(fit$test$X[, "I(tr * x)"]), ((1 - tr) * x)[z > 0.3])
})

# weights written with the treatment are those of the other one, which
# predictive draws read; other weights are the fit's
fit <- fit_trt(y ~ x + tr + bart(z), weights = quote(ifelse(tr == 1, v, 1)))
expect_equal(as.vector(fit$test$frame[["(weights)"]]), ifelse(d$tr == 0, d$v, 1))
expect_equal(as.vector(fit$weights), ifelse(d$tr == 1, d$v, 1))
expect_as_predicted(fit, type = "ppd", info = "weights")
fit <- fit_trt(y ~ x + tr + I(tr * x) + bart(z), weights = quote(sqrt(v)))
expect_identical(fit$test$frame[["(weights)"]], fit$frame[["(weights)"]])
expect_as_predicted(fit, type = "ppd", info = "other weights")
treated <- d$tr
expect_equal(as.vector(fit_trt(y ~ x + tr + bart(z), weights = quote(treated))$test$frame[["(weights)"]]), treated)
expect_true(grepl("the weights (ifelse(tr == 1, m, 1)) at the other treatment are missing in rows",
                  stop_of(y ~ x + tr + bart(z), transform(d, m = ifelse(tr == 1, v, NA)),
                          weights = quote(ifelse(tr == 1, m, 1))), fixed = TRUE))

# missing values: a row the fit drops stays dropped
holes <- d
holes$x[5:7] <- NA
for (action in list(na.exclude, dbarts::na.keepPredictors)) {
  fit <- fit_trt(y ~ x + tr + I(tr * x) + bart(z), holes, na.action = action)
  expect_identical(which(is.na(extract(fit, sample = "test")[, 1L])), 5:7)
}
fit <- fit_trt(y ~ x + tr + I(tr * x) + bart(z), holes, na.action = na.omit)
expect_equal(unname(fit$test$X[, "I(tr * x)"]), ((1 - d$tr) * d$x)[-(5:7)])
expect_as_predicted(fit_trt(y ~ v + tr + bart(z + I(tr * x)), holes), transform(holes, tr = 1 - tr), info = "routed")
# one missing at the other treatment alone is reported as predict() reports it,
# or stops the fit where the sample would lose its row
dose <- transform(d, m = replace(x, which(tr == 0)[1:2], NA))
control <- which(d$tr == 0)[1:2]
fit <- fit_trt(y ~ x + tr + ifelse(tr == 1, m, 0) + bart(z), dose)
expect_identical(which(is.na(extract(fit, sample = "test")[, 1L])), control)
expect_false(anyNA(extract(fit)))
lost <- paste0("'ifelse(tr == 1, m, 0)' is missing at the other treatment in rows ", paste(control, collapse = ", "))
expect_true(startsWith(stop_of(y ~ x + tr + ifelse(tr == 1, m, 0) + bart(z), dose, na.action = na.omit), lost))
expect_true(startsWith(stop_of(y ~ x + tr + bart(z + ifelse(tr == 1, m, 0)), dose), lost))

# a na.action of the user's: the terms are read from the values it returned
fill <- function(object, ...) { for (name in c("x", "I(tr * x)")) object[[name]][is.na(object[[name]])] <- 1; object }
fit <- fit_trt(y ~ x + tr + I(tr * x) + bart(z), holes, na.action = fill)
expect_equal(as.vector(fit$test$X[, "I(tr * x)"]), (1 - d$tr) * replace(d$x, 5:7, 1))
first_out <- function(object, ...) object[-(1:4), ]
for (formula in list(y ~ x + I(tr * x) + bart(z), y ~ x + offset(2 * tr * x) + bart(z)))
  expect_as_predicted(fit_trt(formula, na.action = first_out), flipped[-(1:4), ], info = deparse1(formula))
turn <- function(object, ...) object[rev(seq_len(nrow(object))), ]
expect_as_predicted(fit_trt(y ~ x + tr + I(tr * x) + bart(z), na.action = turn), flipped[n:1, ], info = "turned")
expect_true(grepl("'na.action' returned rows that cannot be matched to those of the data",
                  stop_of(y ~ tr + I(tr * x) + bart(z), na.action = turn), fixed = TRUE))

# what cannot be worked out at the other treatment stops and says why
beyond <- " cannot be worked out at the other treatment: "
elsewhere <- "'tr' is read from 'd' there, not from the data; write 'tr' by itself"
expect_identical(stop_of(y ~ x + tr + I(d$tr * x) + bart(z)), paste0("'I(d$tr * x)'", beyond, elsewhere))
expect_identical(stop_of(y ~ x + tr + bart(z + with(d, tr * x))), paste0("'with(d, tr * x)'", beyond, elsewhere))
expect_identical(stop_of(y ~ x + tr + bart(z), offset = quote(2 * d$tr)), paste0("the offset 2 * d$tr", beyond, elsewhere))
expect_identical(stop_of(y ~ x + tr + bart(z), weights = quote(1 + d$tr)),
                 paste0("the weights (1 + d$tr)", beyond, elsewhere))
local({
  tr <- d$tr
  inner <- function(x) x * tr
  outer <- function(x) inner(x) + 1
  environment(inner) <- environment(outer) <- environment()
  formula <- y ~ x + tr + outer(x) + bart(z)
  expect_identical(stop_of(formula),
                   paste0("'outer(x)'", beyond, "the function 'outer' reads 'tr' from outside the data; ",
                          "give it 'tr' as an argument"))
  # a 'tr' of the function's own is none of the data's
  own <- function(x) { tr <- 2; tr * sqrt(abs(x)) }
  expect_equal(stop_of(y ~ x + tr + own(x) + bart(z)), "none")
})
expect_true(startsWith(stop_of(y ~ x + tr + cut(tr * x, 3) + bart(z)),
                       paste0("'cut(tr * x, 3)'", beyond, "it has values there that no row of the fit has, ")))
few <- function(tr, x) if (sum(tr) == sum(d$tr)) tr * x else stop("too many treated")
if (sum(d$tr) != n / 2)
  expect_identical(stop_of(y ~ x + tr + few(tr, x) + bart(z)),
                   "'few(tr, x)' could not be worked out at the other treatment: too many treated")

# a treatment that is not 0 and 1 or a logical is told what it is
for (case in list(list(factor(d$tr), "is a factor"), list(c("a", "b")[d$tr + 1], "holds text"),
                  list(d$tr + 1, "holds other values"), list(rep(1, n), "is 1 in every row")))
  expect_true(endsWith(stop_of(y ~ x + s + bart(z), cbind(d, s = case[[1L]]), quote(s)),
                       paste0("and both of them; 's' ", case[[2L]])), info = case[[2L]])
