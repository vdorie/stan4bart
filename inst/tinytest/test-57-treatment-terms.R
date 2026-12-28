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
fit <- fit_trt(y ~ x + tr + bart(z), weights = quote(v / ave(v, tr)))
expect_equal(as.vector(fit$test$frame[["(weights)"]]), d$v / ave(d$v, d$tr))
# weights that are missing or cannot be worked out there stop "ppd" alone
by_arm <- transform(d, w1 = ifelse(tr == 1, v, NA), w0 = ifelse(tr == 0, v, NA))
refused <- "type = \"ppd\" needs the weights of the test sample, and the weights ("
for (case in list(list(quote(ifelse(tr == 1, w1, w0)), " at the other treatment are missing in rows 1, 2, 3, 4, 5 and"),
                  list(quote(1 + d$tr), " cannot be worked out at the other treatment: 'd' holds the values of 'tr'"),
                  list(quote(if (all(tr == d$tr)) v else stop("no such rows")),
                       " could not be worked out at the other treatment: no such rows"))) {
  fit <- fit_trt(y ~ x + tr + bart(z), by_arm, weights = case[[1L]])
  file <- tempfile(fileext = ".rds")
  saveRDS(fit, file)
  for (object in list(fit, readRDS(file))) {
    expect_as_predicted(object, transform(by_arm, tr = 1 - tr), info = deparse1(case[[1L]]))
    expect_false(anyNA(fitted(object, sample = "test")))
    expect_false(anyNA(extract(object, "ppd")))
    for (read in list(extract, fitted))
      expect_true(startsWith(tryCatch(read(object, "ppd", sample = "test"), error = conditionMessage),
                             paste0(refused, deparse1(case[[1L]]), ")", case[[2L]])), info = deparse1(case[[1L]]))
    expect_false(anyNA(predict(object, transform(by_arm, tr = 1 - tr), type = "ppd", weights = d$v)))
  }
}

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

# the rows are those of the names, unless they are a new count of the rows; then
# those whose values were kept, and where neither says, they are not told. dbarts and bartCause test the same functions.
# 'v' is not given to the function, so its rows have to be found
local({
  complete <- function(object) object[complete.cases(object), ]
  unnamed <- function(object) { row.names(object) <- NULL; object }
  as_text <- function(object) { row.names(object) <- as.character(seq_len(nrow(object))); object }
  backwards <- function(object) object[rev(seq_len(nrow(object))), ]
  double <- function(object) { object$x <- 2 * object$x; object }
  recorded <- function(object, rows) structure(object, na.action = structure(rows, class = "exclude"))
  kept <- setdiff(seq_len(n), 5:7)
  placed <- list(
    "complete" = list(complete, kept),
    "recorded, unnamed" = list(function(object) unnamed(na.exclude(object)), kept),
    "recorded, as text" = list(function(object) as_text(na.exclude(object)), kept),
    "own record, unnamed" = list(function(object) recorded(unnamed(complete(object)), 7:5), kept),
    "wrong record, named" = list(function(object) recorded(complete(object), 1:3), kept),
    "recorded, more gone" = list(function(object) na.exclude(object)[5:60, ], kept[5:60]),
    "recorded, backwards" = list(function(object) backwards(na.exclude(object)), rev(kept)),
    "recorded, changed" = list(function(object) double(na.exclude(object)), kept),
    "as text" = list(function(object) as_text(complete(object)), NULL),
    "recorded, backwards, as text" = list(function(object) as_text(backwards(na.exclude(object))), NULL),
    "recorded, backwards, unnamed" = list(function(object) unnamed(backwards(na.exclude(object))), NULL),
    "wrong record, unnamed" = list(function(object) recorded(unnamed(complete(object)), 1:3), NULL),
    "sorted, as text" = list(function(object) as_text(complete(object)[order(complete(object)$x), ]), NULL),
    "repeated" = list(function(object) complete(object)[c(1L, 1:50), ], NULL))
  for (name in names(placed)) {
    change <- placed[[name]][[1L]]
    rows <- placed[[name]][[2L]]
    if (is.null(rows)) {
      expect_true(grepl("'na.action' returned rows that cannot be matched to those of the data",
                        stop_of(y ~ x + tr + I(tr * v) + bart(z), holes, na.action = change), fixed = TRUE), info = name)
      next
    }
    fit <- fit_trt(y ~ x + tr + I(tr * v) + bart(z), holes, na.action = change)
    expect_equal(unname(fit$X[, "I(tr * v)"]), (d$tr * d$v)[rows], info = name)
    # under na.exclude the design at the other treatment holds each complete row
    at_other <- unname(fit$test$X[, "I(tr * v)"])
    if (length(at_other) > length(rows)) at_other <- at_other[match(rows, kept)]
    expect_equal(at_other, ((1 - d$tr) * d$v)[rows], info = name)
    gone <- if (name == "complete") integer() else setdiff(seq_len(n), rows)
    expect_identical(which(is.na(unname(fitted(fit)))), gone, info = name)
    # test rows have to keep their order as well
    on_test <- function() fit_trt(y ~ x + tr + bart(z), d, treatment = NULL, test = holes[1:20, ], na.action = function(object)
      if (nrow(object) == n) object else change(object))
    if (name == "recorded, backwards")
      expect_error(on_test(), "must return rows of 'test' in their order")
    else if (name != "recorded, more gone")
      expect_equal(unname(on_test()$test$X[, "tr"]), d$tr[setdiff(1:20, 5:7)], info = name)
  }
  # a function that changes values and leaves out the last rows cannot be told from
  # one that numbered them again, unless na.omit() left them out
  last <- replace(d, "x", list(replace(d$x, 78:80, NA)))
  expect_true(grepl("cannot be matched", stop_of(y ~ x + tr + I(tr * v) + bart(z), last,
                                                 na.action = function(object) double(complete(object)))))
  fit <- fit_trt(y ~ x + tr + I(tr * v) + bart(z), last, na.action = function(object) double(na.omit(object)))
  expect_equal(unname(fit$X[, "I(tr * v)"]), (d$tr * d$v)[1:77])
})

# what cannot be worked out at the other treatment stops and says why
beyond <- " cannot be worked out at the other treatment: "
swapped <- " the values of 'tr', or of 'tr' with its two values swapped,"
elsewhere <- paste0("'d' holds", swapped, " outside the data; write 'tr' in place of what is read from it",
                    "; if it is not the treatment, make it a column of 'data'")
expect_identical(stop_of(y ~ x + tr + I(d$tr * x) + bart(z)), paste0("'I(d$tr * x)'", beyond, elsewhere))
expect_identical(stop_of(y ~ x + tr + bart(z + with(d, tr * x))), paste0("'with(d, tr * x)'", beyond, elsewhere))
expect_identical(stop_of(y ~ x + tr + bart(z), offset = quote(2 * d$tr)), paste0("the offset 2 * d$tr", beyond, elsewhere))
# whatever its name, its type and what holds it
treated <- d$tr
as_logical <- d$tr == 1
kept <- new.env()
kept$itself <- kept
kept$arm <- as.integer(d$tr)
kept$other <- d$v
nested <- list(1, list(d))
both <- cbind(d$v, d$tr)
setClass("ArmSlot", representation(arm = "numeric", v = "numeric"))
slots <- new("ArmSlot", arm = as.numeric(d$tr), v = d$v)
control <- 1 - d$tr
not_treated <- !as_logical
with_control <- cbind(d, control)
for (case in list(list(quote(treated), "treated"), list(quote(as_logical), "as_logical"), list(quote(kept$arm), "kept"),
                  list(quote(nested[[2]][[1]]$tr), "nested"), list(quote(both[, 2]), "both"),
                  list(quote(slots@arm), "slots"), list(quote(control), "control"),
                  list(quote(not_treated), "not_treated"), list(quote(with_control$control), "with_control")))
  expect_true(startsWith(stop_of(eval(bquote(y ~ x + tr + I(.(case[[1L]]) * x) + bart(z)))),
                         paste0("'I(", deparse1(case[[1L]]), " * x)'", beyond, "'", case[[2L]],
                                "' holds the values of 'tr'")),
              info = case[[2L]])
for (formula in list(y ~ x + tr + treated:x + bart(z), y ~ x + tr + bart(z + treated),
                     y ~ x + tr + (1 + treated | g) + bart(z), y ~ x + tr + offset(2 * treated) + bart(z)))
  expect_true(grepl("'treated' holds the values of 'tr'", stop_of(formula), fixed = TRUE), info = deparse1(formula))
# another part of what holds it is read as it is, among many parts and beside one
# that fails when it is read
many <- list(v = d$v, rest = lapply(seq_len(8000L), function(i) list(a = i, b = "u")))
delayedAssign("broken", stop("this value fails"), assign.env = kept)
for (formula in list(y ~ x + tr + I(d$v * x) + bart(z), y ~ x + tr + I(kept$other * x) + bart(z),
                     y ~ x + tr + I(many$v * x) + bart(z), y ~ x + tr + I(with_control$v * x) + bart(z),
                     y ~ x + tr + I(slots@v * x) + bart(z)))
  expect_identical(stop_of(formula), "none", info = deparse1(formula))
local({
  tr <- d$tr
  inner <- function(x) x * tr
  outer <- function(x) inner(x) + 1
  environment(inner) <- environment(outer) <- environment()
  formula <- y ~ x + tr + outer(x) + bart(z)
  expect_identical(stop_of(formula),
                   paste0("'outer(x)'", beyond, "the function 'outer' reads", swapped, " from outside the data; ",
                          "give it 'tr' as an argument; if it is not the treatment, make it a column of 'data'"))
  by_default <- function(x, w = d$tr) x * w
  expect_true(grepl("the function 'by_default' reads", stop_of(y ~ x + tr + by_default(x) + bart(z)), fixed = TRUE))
  # a 'tr' of the function's own is none of the data's
  own <- function(x) { tr <- 2; tr * sqrt(abs(x)) }
  expect_equal(stop_of(y ~ x + tr + own(x) + bart(z)), "none")
})
# no control has x over 3
low <- transform(d, x = ifelse(tr == 1, x, pmin(x, 3)))
expect_true(startsWith(stop_of(y ~ x + paste(tr, x > 3) + bart(z), low),
                       paste0("'paste(tr, x > 3)'", beyond, "it has values there that no row of the fit has, ")))

# a value that depends on the treatment of other rows stops, in every part of
# the model and with one treated row, and a center worked out beforehand does not
others <- "its value in a row depends on the treatment of other rows, as mean(tr) does"
lone <- transform(d, tr = as.numeric(seq_len(n) == 7L))
for (formula in list(y ~ x + I(tr - mean(tr)) + bart(z), y ~ x + tr + I(tr * (x - mean(x[tr == 1]))) + bart(z),
                     y ~ x + tr + ave(x, tr) + bart(z), y ~ x + tr + rank(tr * x) + bart(z),
                     y ~ x + tr + cut(tr * x, 3) + bart(z), y ~ x + tr + (1 + I(tr - mean(tr)) | g) + bart(z),
                     y ~ x + bart(z + I(tr - mean(tr))), y ~ x + tr + offset(3 * (tr - mean(tr))) + bart(z),
                     y ~ x + I(tr - mean(tr) + rnorm(80)) + bart(z)))
  expect_true(grepl(others, stop_of(formula), fixed = TRUE), info = deparse1(formula))
for (data in list(d, lone, transform(lone, tr = 1 - tr))) {
  expect_true(grepl(others, stop_of(y ~ x + I(tr - mean(tr)) + bart(z), data), fixed = TRUE))
  expect_true(startsWith(stop_of(y ~ x + tr + bart(z), data, offset = quote(3 * (tr - mean(tr)))),
                         paste0("the offset 3 * (tr - mean(tr))", beyond, others)))
}
expect_true(grepl(others, stop_of(y ~ x + tr + offset(3 * (tr - mean(tr))) + bart(z),
                                  na.action = first_out), fixed = TRUE))
# an offset argument that 'offset_test' replaces is not worked out there
for (action in list(na.exclude, first_out)) {
  fit <- fit_trt(y ~ x + tr + bart(z), offset = quote(3 * (tr - mean(tr))), offset_test = 1, na.action = action)
  expect_equal(as.vector(fit$test$offset), rep(1, NROW(fit$test$X)))
}
m <- mean(d$tr)
expect_equal(as.vector(fit_trt(y ~ x + I(tr - m) + bart(z))$test$X[, "I(tr - m)"]), 1 - d$tr - m)
expect_equal(as.vector(fit_trt(y ~ x + scale(tr, scale = FALSE) + bart(z))$test$X[, "scale(tr, scale = FALSE)"]),
             1 - d$tr - m)
# random numbers alone are no such value, and the check draws none of the user's
for (formula in list(y ~ x + tr + I(tr * x + rnorm(80)) + bart(z),
                     y ~ x + tr + I(x + rnorm(80)[rank(tr, ties.method = "first")]) + bart(z)))
  expect_identical(stop_of(formula), "none", info = deparse1(formula))
set.seed(5)
state <- .Random.seed
fit <- fit_trt(y ~ x + tr + I(tr * x) + bart(z), offset = quote(tr * x))
expect_identical(.Random.seed, state)
few <- function(tr, x) if (sum(tr) == sum(d$tr)) tr * x else stop("too many treated")
if (sum(d$tr) != n / 2)
  expect_identical(stop_of(y ~ x + tr + few(tr, x) + bart(z)),
                   "'few(tr, x)' could not be worked out at the other treatment: too many treated")

# a treatment of more or fewer than two values is told what it holds
three <- c("a", "b", "c")[1L + seq_len(n) %% 3L]
for (case in list(list(factor(three), "3 values; make it 0 and 1, as in as.numeric(s == \"c\")"),
                  list(three, "3 values; make it 0 and 1, as in as.numeric(s == \"c\")"),
                  list(d$tr + seq_len(n) %% 2L, "3 values; make it 0 and 1, as in as.numeric(s == 2)"),
                  list(rep(1, n), "one value in every row")))
  expect_true(endsWith(stop_of(y ~ x + s + bart(z), cbind(d, s = case[[1L]]), quote(s)),
                       paste0("such as 0 and 1; 's' holds ", case[[2L]])), info = case[[2L]])
