# the counterfactual rows of a treatment of two values, whatever they are, hold
# what predict() gives for the fit's rows with the other value, and the training
# rows are those of the fit without 'treatment'

options(mc.cores = 1L)

set.seed(59)
n <- 90L
d <- data.frame(x = rnorm(n), z = runif(n), tr = rbinom(n, 1L, 0.5), g = gl(3L, 1L, n))
d$y <- d$x + d$tr * (1 + d$x) + rnorm(n, 0, 0.3)
two <- c("no", "yes")[d$tr + 1]

fit_trt <- function(formula, data, treatment = quote(tr), ...)
  do.call(stan4bart, list(formula, data, treatment = treatment, ..., chains = 1L, cores = 1L, warmup = 5L,
                          iter = 12L, verbose = -1L, seed = 3L, bart_args = list(n.trees = 4L, keepTrees = TRUE)))
stop_of <- function(...) tryCatch({ fit_trt(...); "none" }, error = conditionMessage)

# 'tr' with each of its two values in place of the other, written out
swapped <- function(data, values) {
  tr <- data$tr
  at <- tr == values[1L]
  if (is.factor(tr)) {
    tr[which(at)] <- values[2L]
    tr[which(!at)] <- values[1L]
  } else tr <- ifelse(at, values[2L], values[1L])
  data$tr <- tr
  data
}
expect_counterfactual <- function(formula, data, values, info, ..., rows = seq_len(nrow(data))) {
  fit <- fit_trt(formula, data, ...)
  plain <- fit_trt(formula, data, NULL, ...)
  for (part in c("parametric", "bart_train", "X", "y"))
    expect_identical(fit[[part]], plain[[part]], info = paste(info, part))
  new <- swapped(data, values)[rows, ]
  for (type in c("ev", "ppd")) {
    set.seed(8)
    test <- extract(fit, type, sample = "test")
    set.seed(8)
    expect_equal(unname(test), unname(predict(fit, new, type = type)), tolerance = 1e-10, info = paste(info, type))
  }
  invisible(fit)
}

kinds <- list(
  factor = list(factor(two), c("no", "yes")),
  ordered = list(factor(two, ordered = TRUE), c("no", "yes")),
  text = list(two, c("no", "yes")),
  "1 and 2" = list(d$tr + 1L, 1:2),
  "any two numbers" = list(c(-3, 10.5)[d$tr + 1], c(-3, 10.5)),
  "a level no row takes" = list(factor(two, levels = c("never", "no", "yes")), c("no", "yes")),
  "levels in another order" = list(factor(two, levels = c("yes", "no")), c("no", "yes")))
w <- runif(n, 0.5, 2)
for (kind in names(kinds)) {
  data <- transform(d, tr = kinds[[kind]][[1L]])
  values <- kinds[[kind]][[2L]]
  high <- values[2L]
  formulas <- list(
    y ~ x + tr + tr:x + bart(z),
    y ~ x + tr + bart(z + tr) + (1 + tr | g),
    y ~ x + tr + us(1 + tr | g) + bart(z),
    y ~ x + bart(tr),
    eval(bquote(y ~ x + I(tr == .(high)) + bart(z))),
    y ~ x + factor(tr):x + tr + bart(z),
    eval(bquote(y ~ x + tr + offset(2 * (tr == .(high))) + bart(z))),
    eval(bquote(y ~ x + tr + I((get("tr") == .(high)) * x) + bart(z))))
  for (formula in formulas)
    expect_counterfactual(formula, data, values, paste(kind, deparse1(formula)))
  # an offset and weights that read it
  fit <- eval(bquote(expect_counterfactual(y ~ x + tr + bart(z), data, values, kind,
                                           offset = quote(z * (tr == .(high))),
                                           weights = quote(1 + (tr == .(high))))))
  expect_equal(unname(fit$test$frame[["(weights)"]]), 1 + (data$tr != high), info = kind)
}

# outside bart(), which has a factor as a predictor of its own kind, a factor or
# text is the column of 0 and 1
zero <- fit_trt(y ~ x + tr + tr:x + bart(z) + (1 + tr | g), d)
for (value in list(factor(two), two)) {
  fit <- fit_trt(y ~ x + tr + tr:x + bart(z) + (1 + tr | g), transform(d, tr = value))
  for (sample in c("train", "test"))
    expect_equal(unname(extract(fit, "ev", sample = sample)), unname(extract(zero, "ev", sample = sample)),
                 info = sample)
}

numbers <- transform(d, tr = tr + 1)
expect_counterfactual(y ~ x + poly(tr, 1) + bart(z), numbers, 1:2, "poly")

# missing values, in the parametric part and in bart() alone, under each action
holes <- transform(d, tr = replace(two, c(3L, 20L), NA))
expect_counterfactual(y ~ x + bart(z + tr), holes, c("no", "yes"), "missing in bart")
fit <- fit_trt(y ~ x + tr + bart(z), holes, na.action = na.omit)
expect_equal(unname(extract(fit, "ev", sample = "test")),
             unname(predict(fit, swapped(holes, c("no", "yes"))[-c(3L, 20L), ], type = "ev")), tolerance = 1e-10)

# a na.action of the user's, with an offset that reads the treatment
text <- transform(d, tr = two)
drop_first <- function(x) x[-1L, ]
formula <- y ~ x + tr + offset(2 * (tr == "yes")) + bart(z)
expect_counterfactual(formula, transform(d, tr = factor(two)), c("no", "yes"), "na.action",
                      na.action = drop_first, rows = -1L)
# text the function is given as a factor keeps its own names, so that predict()
# reads it
fit <- fit_trt(formula, text, na.action = drop_first)
expect_identical(colnames(fit$X), c("x", "tryes"))
expect_equal(unname(extract(fit, "ev", sample = "test")),
             unname(predict(fit, swapped(text, c("no", "yes"))[-1L, ], type = "ev")), tolerance = 1e-10)

# 'subset' may leave two of three values
three <- transform(d, tr = c("no", "yes", "other")[ifelse(seq_len(n) %% 5L == 0L, 3L, d$tr + 1L)])
kept <- which(three$tr != "other")
for (value in list(three$tr, factor(three$tr, c("no", "other", "yes")))) {
  data <- transform(three, tr = value)
  for (formula in list(y ~ x + tr + bart(z), y ~ x + I(tr == "yes") + bart(z)))
    expect_counterfactual(formula, data, c("no", "yes"), "subset", subset = quote(tr != "other"), rows = kept)
}

# three values, or one, stop
expect_true(grepl("'tr' holds 3 values", stop_of(y ~ x + tr + bart(z), three), fixed = TRUE))
expect_true(grepl("'tr' holds one value in every row", stop_of(y ~ x + tr + bart(z), transform(d, tr = 2)),
                  fixed = TRUE))
# one value of a factor or text stops where the model matrix is made
expect_error(fit_trt(y ~ x + tr + bart(z), transform(d, tr = factor("no"))), "2 or more levels")

# the values read from outside the data are matched as the column was given,
# and swapped
text_outside <- two
for (copy in list(two, rev(c("no", "yes"))[d$tr + 1], factor(two))) {
  text_outside <- copy
  expect_true(grepl("'text_outside' holds the values of 'tr', or of tr swapped",
                    stop_of(y ~ x + tr + tr:text_outside + bart(z), text), fixed = TRUE))
}
