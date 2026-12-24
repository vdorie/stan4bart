# '.' is what lm reads it as: the columns of 'data' that no variable of the
# response's side names, whatever the response is written as.

set.seed(1)
n <- 60L
d <- data.frame(y = exp(rnorm(n)), x = rnorm(n), w = rnorm(n), u = rnorm(n),
                g = factor(rep(1:4, n / 4)))

fit <- function(formula, data = d, ...)
  stan4bart(formula, data, chains = 1L, cores = 1L, iter = 8L, warmup = 4L, seed = 2L,
            verbose = -1L, bart_args = list(n.trees = 5L, keepTrees = TRUE), ...)

# one fit as written with '.' and as written out: the same draws, at the fit's
# rows, at test rows and at new rows
expect_same_fit <- function(dotted, written, data = d, ...) {
  new <- data[c(2L, 5L, 7L), ]
  one <- fit(dotted, data, test = new, ...)
  other <- fit(written, data, test = new, ...)
  expect_identical(rownames(extract(one, "fixef")), rownames(extract(other, "fixef")))
  expect_equal(extract(one, "ev"), extract(other, "ev"))
  expect_equal(extract(one, "ev", sample = "test"), extract(other, "ev", sample = "test"))
  expect_equal(predict(one, new, type = "ev"), predict(other, new, type = "ev"))
}

# the fixed part
expect_same_fit(y ~ . - g - u + (1 | g) + bart(u),
                y ~ x + w + (1 | g) + bart(u))
expect_same_fit(log(y) ~ . - g - u + (1 | g) + bart(u),
                log(y) ~ x + w + (1 | g) + bart(u))
expect_same_fit(scale(y) ~ . - g - u + (1 | g) + bart(u),
                scale(y) ~ x + w + (1 | g) + bart(u))
expect_same_fit(I(y + u) ~ . - g + (1 | g) + bart(u),
                I(y + u) ~ x + w + (1 | g) + bart(u))

# a variable written by name on the right still goes in
expect_same_fit(log(y) ~ . - g - u + y + (1 | g) + bart(u),
                log(y) ~ x + w + y + (1 | g) + bart(u))

# a random term
expect_same_fit(log(y) ~ x + (. - g - x - u | g) + bart(u),
                log(y) ~ x + (w | g) + bart(u))

# bart()
expect_same_fit(log(y) ~ x + (1 | g) + bart(. - g - x),
                log(y) ~ x + (1 | g) + bart(w + u))

# rows left out for a missing value, whose designs are read again
holes <- d
holes$u[3L] <- NA
one <- fit(log(y) ~ . - g - u + (1 | g) + bart(u), holes, na.action = na.exclude)
other <- fit(log(y) ~ x + w + (1 | g) + bart(u), holes, na.action = na.exclude)
expect_equal(extract(one, "ev"), extract(other, "ev"))
expect_equal(fitted(one), fitted(other))

# mvbart's predictors, beside outcomes named in cbind() and transformed
set.seed(2)
two <- data.frame(a = exp(rnorm(n)), b = rnorm(n), x = rnorm(n), w = rnorm(n))
mv <- function(formula)
  mvbart(formula, two, n.samples = 4L, n.burn = 2L, n.trees = 5L, n.chains = 1L, seed = 2L,
         verbose = FALSE, bart_args = list(keepTrees = TRUE))
one <- mv(cbind(log(a), b) ~ .)
other <- mv(cbind(log(a), b) ~ x + w)
expect_identical(dimnames(extract(one, "varcount")), dimnames(extract(other, "varcount")))
expect_equal(predict(one, two[1:5, ]), predict(other, two[1:5, ]))

# a variable '.' brought in and the formula took back out is no predictor, and
# an interaction's variables both are
for (formula in c(cbind(log(a), b) ~ . - w, cbind(log(a), b) ~ x + w - w,
                  cbind(log(a), b) ~ . - x:w - w, cbind(log(a), b) ~ x - 1)) {
  fitted_mv <- mv(formula)
  expect_identical(dimnames(extract(fitted_mv, "varcount"))$predictor, "x")
  expect_equal(predict(fitted_mv, two[1:5, ]), predict(mv(cbind(log(a), b) ~ x), two[1:5, ]))
}
expect_identical(dimnames(extract(mv(cbind(log(a), b) ~ x:w), "varcount"))$predictor,
                 c("x", "w"))
expect_error(mv(cbind(log(a), b) ~ x + offset(w)), "does not take an offset() term",
             fixed = TRUE)

# the response subtracted is dropped, as lm drops it
expect_same_fit(y ~ . - y - g - u + (1 | g) + bart(u),
                y ~ x + w + (1 | g) + bart(u))
expect_same_fit(y ~ x - y + (1 | g) + bart(. - y - g - x - w),
                y ~ x + (1 | g) + bart(u))
expect_same_fit(log(y) ~ x - y + (1 | g) + bart(u),
                log(y) ~ x + (1 | g) + bart(u))

# '.' is written out as lm writes it, its columns in parentheses
for (formula in c(y ~ . - g, y ~ .:x, y ~ w - ., y ~ .^2)) {
  expect_identical(deparse(stan4bart:::write_out_dot(formula, d)),
                   deparse(formula(terms(formula, data = d))))
}

# formula() writes '.' out, as lm's does; print() and summary() show what was
# written
dotted <- fit(y ~ . - g - u + (1 | g) + bart(u))
expect_false("." %in% all.names(formula(dotted)))
shown <- "formula: y ~ . - g - u + (1 | g) + bart(u)"
expect_true(shown %in% capture.output(print(dotted)))
expect_true(shown %in% capture.output(print(summary(dotted))))
# a fit saved without the written formula shows the one it holds
dotted$formula_written <- NULL
expect_false(shown %in% capture.output(print(dotted)))
