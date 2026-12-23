# A column whose name needs backticks fits as the same column under a plain name
# does, wherever a formula or an argument names it.

set.seed(1)
n <- 60L
d <- data.frame(y = rnorm(n), z = rep(0:1, n / 2), x = rnorm(n), w = rnorm(n), v = abs(rnorm(n)) + 1,
                g = factor(rep(1:4, n / 4)), f = factor(rep(c("a", "b", "c"), n / 3)))
# the same columns, each but 'keep' under a name that needs backticks
spaced <- function(data, keep = "y") {
  names(data) <- ifelse(names(data) %in% keep, names(data), paste("the", names(data)))
  data
}

# the call is written out and made where the test stands, so that 'weights',
# 'offset' and 'treatment' are read as a user's call reads them
fit <- function(formula, data, ...) {
  call <- match.call()
  call[[1L]] <- quote(stan4bart)
  settings <- list(chains = 1L, cores = 1L, iter = 8L, warmup = 4L, seed = 2L, verbose = -1L,
                   bart_args = quote(list(n.trees = 5L, keepTrees = TRUE)))
  call[names(settings)] <- settings
  eval(call, parent.frame())
}
ev <- function(object, ...) unname(extract(object, "ev", ...))

# the response
expect_equal(ev(fit(`the y` ~ x + (1 | g) + bart(f + w), spaced(d, setdiff(names(d), "y")))),
             ev(fit(y ~ x + (1 | g) + bart(f + w), d)))

# bart() terms, a factor among them, and new data with one of its levels
plain <- fit(y ~ w + (1 | g) + bart(x + f), d)
other <- fit(y ~ `the w` + (1 | `the g`) + bart(`the x` + `the f`), spaced(d))
expect_equal(ev(other), ev(plain))
new <- d[c(1L, 1L), ]
expect_equal(unname(predict(other, spaced(new), type = "ev")),
             unname(predict(plain, new, type = "ev")))

# '.' in bart(), with a term taken out of it
expect_equal(ev(fit(y ~ `the w` + (1 | `the g`) + bart(. - `the g` - y - `the w`), spaced(d))),
             ev(fit(y ~ w + (1 | g) + bart(. - g - y - w), d)))

# fixed effects: a term, a factor, a transformation, an interaction and '.'
expect_equal(ev(fit(y ~ `the x` + `the f` + log(`the v`) + `the x`:`the w` + (1 | `the g`) +
                      bart(`the z`), spaced(d))),
             ev(fit(y ~ x + f + log(v) + x:w + (1 | g) + bart(z), d)))
expect_equal(ev(fit(y ~ . - `the g` + (1 | `the g`) + bart(`the z`), spaced(d))),
             ev(fit(y ~ . - g + (1 | g) + bart(z), d)))

# grouping factors: nested ones, and a slope, at new data as well
expect_equal(ev(fit(y ~ (1 | `the g`/`the f`) + bart(`the x`), spaced(d))),
             ev(fit(y ~ (1 | g/f) + bart(x), d)))
plain <- fit(y ~ (1 + x | g) + bart(w), d)
other <- fit(y ~ (1 + `the x` | `the g`) + bart(`the w`), spaced(d))
expect_equal(unname(predict(other, spaced(d[1:10, ]), type = "ev")),
             unname(predict(plain, d[1:10, ], type = "ev")))

# the treatment, as a symbol and as a string, with weights named by a column
plain <- fit(y ~ w + (1 | g) + bart(x + z), d, treatment = z, weights = v)
counterfactual <- ev(plain, sample = "test")
other <- fit(y ~ `the w` + (1 | `the g`) + bart(`the x` + `the z`), spaced(d),
             treatment = `the z`, weights = `the v`)
expect_equal(ev(other, sample = "test"), counterfactual)
other <- fit(y ~ `the w` + (1 | `the g`) + bart(`the x` + `the z`), spaced(d),
             treatment = "the z", weights = `the v`)
expect_equal(ev(other, sample = "test"), counterfactual)
# and the weights read again from new data
expect_equal(unname(predict(other, spaced(d[1:10, ]), type = "ev")),
             unname(predict(plain, d[1:10, ], type = "ev")))

# an offset named by a column, and an offset() term whose missing test value
# stands in a row that lacks a predictor as well
expect_equal(ev(fit(y ~ `the x` + (1 | `the g`) + bart(`the z`), spaced(d), offset = `the w`)),
             ev(fit(y ~ x + (1 | g) + bart(z), d, offset = w)))
test <- d[1:10, ]
test$w[1L] <- NA
test$x[1L] <- NA
expect_equal(
  ev(fit(y ~ offset(`the w`) + `the x` + (1 | `the g`) + bart(`the z`), spaced(d),
         test = spaced(test)), sample = "test"),
  ev(fit(y ~ offset(w) + x + (1 | g) + bart(z), d, test = test), sample = "test"))

# a transformation inside bart() beside a column the model frame holds apart
# from the formula's terms, the weights
expect_equal(ev(fit(y ~ (1 | g) + bart(scale(x) + w), d, weights = v)),
             ev(fit(y ~ (1 | g) + bart(sx + w), cbind(d, sx = as.vector(scale(d$x))), weights = v)))

# a level new data holds and the fit does not is refused as under a plain name
said <- function(expr) tryCatch({ expr; "" }, error = conditionMessage)
plain <- fit(y ~ w + (1 | g) + bart(x + f), d)
other <- fit(y ~ `the w` + (1 | `the g`) + bart(`the x` + `the f`), spaced(d))
new <- d[1:3, ]
new$f <- factor("unseen")
expect_true(grepl("unseen", said(predict(plain, new, type = "ev")), fixed = TRUE))
expect_equal(said(predict(other, spaced(new), type = "ev")),
             sub("factor f", "factor the f", said(predict(plain, new, type = "ev")), fixed = TRUE))

# a variable in both parts is named as its column is
warned <- character()
withCallingHandlers(
  stan4bart(y ~ `the x` + (1 | `the g`) + bart(`the x` + `the w`), spaced(d), chains = 1L,
            cores = 1L, iter = 4L, warmup = 2L, seed = 2L, verbose = 0L,
            bart_args = list(n.trees = 5L)),
  warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
expect_true(any(grepl("variable(s) 'the x' that appear", warned, fixed = TRUE)))

# a transformation that keeps something of the fit's rows, scale's center or
# poly's coefficients, means at new rows what it meant at those: each fit
# predicts as one of the columns made beforehand does
basis <- poly(d$x, 2)
made <- function(data) {
  data$sx <- (data$x - mean(d$x)) / sd(d$x)
  data[c("p1", "p2")] <- as.data.frame(unclass(predict(basis, data$x)))
  data$sy <- (data$y - mean(d$y)) / sd(d$y)
  data
}
new <- d[1:10, ]
new$x <- new$x + 0.5
new$y <- NULL
expect_same_at_new_rows <- function(written, columns, ...) {
  one <- fit(written, d, test = new, ...)
  other <- fit(columns, made(d), test = made(cbind(new, y = 0)), ...)
  expect_equal(ev(one), ev(other))
  expect_equal(ev(one, sample = "test"), ev(other, sample = "test"))
  expect_equal(unname(predict(one, new, type = "ev")),
               unname(predict(other, made(cbind(new, y = 0)), type = "ev")))
}
expect_same_at_new_rows(y ~ (1 | g) + bart(scale(x)), y ~ (1 | g) + bart(sx))
expect_same_at_new_rows(y ~ (1 | g) + bart(scale(x) + w), y ~ (1 | g) + bart(sx + w))
expect_same_at_new_rows(y ~ (1 | g) + bart(poly(x, 2) + w), y ~ (1 | g) + bart(p1 + p2 + w))
expect_same_at_new_rows(scale(y) ~ (1 | g) + bart(x + w), sy ~ (1 | g) + bart(x + w))
one <- fit(y ~ w + (1 | g) + bart(scale(x) + z), d, treatment = z)
other <- fit(y ~ w + (1 | g) + bart(sx + z), made(d), treatment = z)
expect_equal(ev(one, sample = "test"), ev(other, sample = "test"))
# and in the fixed part, beside a factor
expect_same_at_new_rows(y ~ scale(x) + f + (1 | g) + bart(w), y ~ sx + f + (1 | g) + bart(w))

# under a name that needs backticks, inside bart() as well
for (name in c("the x", "a`b", "a\\b")) {
  named <- d
  names(named)[names(named) == "x"] <- name
  call <- y ~ (1 | g) + bart(scale(X) + log(Y) + w)
  one <- eval(substitute(fit(F, named), list(F = do.call(substitute, list(call, list(
    X = as.name(name), Y = quote(v)))))))
  other <- fit(y ~ (1 | g) + bart(scale(x) + log(v) + w), d)
  expect_equal(ev(one), ev(other), info = name)
  expect_equal(unname(predict(one, named[1:5, ], type = "ev")),
               unname(predict(other, d[1:5, ], type = "ev")), info = name)
}

# a response that needs backticks, taken out of '.' in bart(), predicts as a
# plain one does
ys <- d
names(ys)[1L] <- "the y"
one <- fit(`the y` ~ (1 | g) + bart(. - g - `the y`), ys, test = ys[1:5, ])
other <- fit(y ~ (1 | g) + bart(. - g - y), d, test = d[1:5, ])
expect_equal(ev(one, sample = "test"), ev(other, sample = "test"))
expect_equal(unname(predict(one, ys[1:5, ], type = "ev")),
             unname(predict(other, d[1:5, ], type = "ev")))

# a test row lacking both an offset() value and a grouping factor that no fixed
# term reads is dropped, not refused for its offset
test <- d[1:10, ]
test$w[1L] <- NA
test$g[1L] <- NA
expect_equal(
  ev(fit(y ~ offset(`the w`) + `the x` + (1 | `the g`) + bart(`the z`), spaced(d),
         test = spaced(test)), sample = "test"),
  ev(fit(y ~ offset(w) + x + (1 | g) + bart(z), d, test = test), sample = "test"))
