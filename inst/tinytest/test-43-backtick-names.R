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
