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
expect_counterfactual <- function(formula, data, values, info, ..., rows = seq_len(nrow(data)),
                                  parts = c("parametric", "bart_train", "X", "y")) {
  fit <- fit_trt(formula, data, ...)
  plain <- fit_trt(formula, data, NULL, ...)
  for (part in parts)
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
for (value in list(factor("no"), "no"))
  expect_true(grepl("'tr' holds one value in every row", stop_of(y ~ x + tr + bart(z), transform(d, tr = value)),
                    fixed = TRUE))

# classes whose values are numbers, which match() may read as text
classed <- list(as.Date(c(0, 1), origin = "1970-01-01"), as.difftime(c(0, 1), units = "days"),
                as.Date(c("2020-01-01", "2021-01-01")), as.POSIXct(c(1e9, 1.1e9), tz = "UTC", origin = "1970-01-01"))
for (values in classed)
  expect_counterfactual(y ~ x + tr + bart(z), transform(d, tr = values[d$tr + 1L]), values, class(values)[1L])

# a function of the user's and a 'subset' that leaves two of three values, with
# an offset that finds the treatment by get()
three <- transform(d, tr = c("no", "yes", "other")[ifelse(seq_len(n) %% 5L == 0L, 3L, d$tr + 1L)])
formula <- y ~ x + tr + offset(2 * (get("tr") == "yes")) + bart(z)
for (value in list(three$tr, factor(three$tr)))
  expect_counterfactual(formula, transform(three, tr = value), c("no", "yes"), "own na.action and subset",
                        na.action = drop_first, subset = quote(tr != "other"), rows = kept[-1L],
                        parts = c("bart_train", "y"))
# one that returns rows of its own, none holding the third value
new_rows <- function(x) {
  x <- x[x$tr != "other", ]
  x <- x[c(seq_len(nrow(x)), 1L, 1L), ]
  rownames(x) <- NULL
  x
}
expect_counterfactual(y ~ x + tr + offset(2 * (tr == "yes")) + bart(z), three, c("no", "yes"), "new rows",
                      na.action = new_rows, rows = kept[c(seq_along(kept), 1L, 1L)], parts = c("bart_train", "y"))

# a missing value in a factor beside a group slope of it, or of another factor
slope <- y ~ x + bart(z) + (1 + tr | g)
gaps <- transform(d, tr = factor(replace(two, c(3L, 20L), NA)))
for (action in list(NULL, na.omit, na.exclude)) {
  fit <- do.call(fit_trt, c(list(slope, gaps), if (!is.null(action)) list(na.action = action)))
  test <- extract(fit, "ev", sample = "test")
  if (nrow(test) == n) test <- test[-c(3L, 20L), ]
  expect_equal(unname(test), unname(predict(fit, swapped(gaps, c("no", "yes"))[-c(3L, 20L), ], type = "ev")),
               tolerance = 1e-10)
}
expect_counterfactual(slope, transform(d, tr = factor(two)), c("no", "yes"), "own na.action and slope",
                      na.action = drop_first, rows = -1L)
other <- transform(d, h = factor(replace(two, 3L, NA)))
fit <- fit_trt(y ~ x + tr + bart(z) + (1 + h | g), other)
expect_equal(nrow(extract(fit, "ev", sample = "test")), n)
expect_equal(length(predict(fit, other, type = "ev")[, 1L]), n)

# only the rows that are fit decide the two values
gone <- transform(d, x = replace(x, c(3L, 20L), NA))
for (values in list(factor(replace(two, c(3L, 20L), "other")), replace(d$tr + 1, c(3L, 20L), 3),
                    replace(d$tr, c(3L, 20L), 2L))) {
  data <- transform(gone, tr = values)
  for (formula in list(y ~ x + tr + bart(z), y ~ x + factor(tr) + bart(z))) {
    fit <- fit_trt(formula, data, na.action = na.omit)
    expect_equal(nrow(extract(fit, "ev", sample = "test")), n - 2L)
  }
}
one <- transform(d, x = replace(x, d$tr == 1, NA))
for (data in list(one, transform(one, tr = factor(two))))
  for (formula in list(y ~ x + tr + bart(z), y ~ x + bart(z + tr)))
    expect_true(grepl("'tr' holds one value in every row", stop_of(formula, data, na.action = na.omit), fixed = TRUE),
                info = deparse1(formula))

# a copy outside the data divides the rows as the treatment does, whatever its
# values
text <- transform(d, tr = two)
for (copy in list(d$tr, 1 - d$tr, 2 * d$tr, c(7, 5)[d$tr + 1], factor(c("p", "q")[d$tr + 1]))) {
  outside <- copy
  for (data in list(d, text))
    expect_true(grepl("'outside' holds the values of 'tr'", stop_of(y ~ x + tr + tr:outside + bart(z), data),
                      fixed = TRUE), info = paste(head(copy), collapse = " "))
}
outside <- rev(d$tr)
expect_identical(stop_of(y ~ x + tr + tr:outside + bart(z), d), "none")

# under a function of the user's, which is given outside variables too, a copy
# that is a term by itself is noticed
copy <- d$tr
other_arm <- rep_len(0:1, n)
for (formula in list(y ~ x + tr + x:copy + bart(z), y ~ x + tr + bart(z + copy), y ~ x + tr + bart(z) + (1 | copy),
                     y ~ x + tr + bart(z) + (1 + copy | g)))
  expect_true(grepl("'copy' holds the values of 'tr'", stop_of(formula, d, na.action = function(x) x), fixed = TRUE),
              info = deparse1(formula))
expect_identical(stop_of(y ~ x + tr + x:other_arm + bart(z), d, na.action = function(x) x), "none")

# a function of the user's that changes what the column is
recode <- function(x) { x$tr <- as.numeric(x$tr == "yes"); x }
for (value in list(two, factor(two))) {
  fit <- fit_trt(y ~ x + tr + bart(z), transform(d, tr = value), na.action = recode)
  expect_identical(colnames(fit$X), c("x", "tr"))
  expect_equal(unname(extract(fit, "ev", sample = "test")), unname(predict(fit, transform(d, tr = 1 - tr), type = "ev")),
               tolerance = 1e-10)
}
# text found outside the data keeps its names as well
arm <- two
fit <- fit_trt(y ~ x + arm + bart(z), d[names(d) != "tr"], quote(arm), na.action = identity)
expect_identical(colnames(fit$X), c("x", "armyes"))
expect_equal(nrow(extract(fit, "ev", sample = "test")), n)

# many values are not told to be made 0 and 1
expect_true(grepl(paste0("'tr' holds ", n, " values$"), stop_of(y ~ x + tr + bart(z), transform(d, tr = seq_len(n)))))

# the values read from outside the data are matched as the column was given,
# and swapped
for (copy in list(two, rev(c("no", "yes"))[d$tr + 1], factor(two))) {
  outside <- copy
  expect_true(grepl("'outside' holds the values of 'tr', or of 'tr' with its two values swapped,",
                    stop_of(y ~ x + tr + tr:outside + bart(z), text), fixed = TRUE))
}
