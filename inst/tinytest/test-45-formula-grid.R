# Formulas made by combining + - * : ^ '.', parentheses, -1 and transformed
# responses, each against lm's reading of it: the fixed part's columns, bart()'s
# and mvbart()'s predictors, new rows against the fit's own, and no warning.

set.seed(1); n <- 40L
d <- data.frame(y = exp(rnorm(n)), x = rnorm(n), u = rnorm(n), w = rnorm(n), z = rnorm(n), g = gl(4L, 10L), g2 = gl(2L, 1L, 40L))
d$u <- exp(d$u)
d$`v 1` <- rnorm(n)
# a plain response and one written from two variables; the other transformed
# responses at home
responses <- c("y", "log(y/u)")
if (at_home()) responses <- c(responses, "log(y)", "I(y + x)")
fixed <- c("x", "x + u - u", "x + y - y", "x*u - u", "x - y", "x + u - y", "x:u - y", "(x + u)^2 - u",
           "(x + y)^2 - y", "-1 + x", "x - 1 + u - u", "(x + u - u)*z", ". - w - z - g", ". - y - w - z - g",
           ". - w - z - g + u - u", "x + (u - u)", "x - (u + y)", "x*y - y - x:y", "x + u:y - y",
           "y - y + x", "x + x - x + u", "-y + x", "x + (y - y) + u", ". - . + x")
placed <- c(function(p, b) paste0(p, " + bart(", b, ")"), function(p, b) paste0("bart(", b, ") + ", p))
forest <- c("w", "w + z - z", "w*z - w:z", "w + y - y", ". - x - u - g", "w - y")
cases <- list()
for (r in responses) for (p in fixed) cases[[length(cases) + 1L]] <- list(r, p, "w", 1L, paste0(p, " + bart(w)"))
for (r in responses) for (b in forest) for (i in 1:2) cases[[length(cases) + 1L]] <- list(r, "x", b, i, placed[[i]]("x", b))
for (r in responses) for (v in c("y", "x", "1", "u", "w")) {
  # a subtraction written after bart()
  cases[[length(cases) + 1L]] <- list(r, paste("x + u -", v), "w", 3L, paste("x + u + bart(w) -", v))
  cases[[length(cases) + 1L]] <- list(r, paste("-", v, "+ x"), "w", 4L, paste("bart(w) -", v, "+ x"))
}
for (r in responses) for (v in c("y", "u", "1")) {
  cases[[length(cases) + 1L]] <- list(r, paste("-", v, "+ g2"), "w", 4L, paste("bart(w) -", v, "+ g2"))
  cases[[length(cases) + 1L]] <- list(r, paste("x + g2 -", v), "w", 3L, paste("x + bart(w) + g2 -", v))
  cases[[length(cases) + 1L]] <- list(r, paste("x +", v, "-", v), "w", 3L, paste("x + (bart(w) +", v, ") -", v))
}
for (r in responses) {
  # a name that needs backticks, an offset() term, and a term removed after the
  # random effect
  cases[[length(cases) + 1L]] <- list(r, "x + `v 1`", "`v 1` + w", 1L, "x + `v 1` + bart(`v 1` + w)")
  cases[[length(cases) + 1L]] <- list(r, "x + offset(z)", "w", 1L, "x + offset(z) + bart(w)")
  cases[[length(cases) + 1L]] <- list(r, "x + u - u", "w", 1L, "x + u + bart(w)", "- u")
}
formulaOf <- function(r, rhs) as.formula(paste(r, "~", rhs), env = globalenv())
predictorsOf <- function(tt) {
  f <- attr(tt, "factors")
  if (length(f) == 0L) return(character())
  sort(gsub("`", "", rownames(f)[rowSums(f) > 0L]))
}
differing <- character()
for (case in cases) {
  r <- case[[1L]]; p <- case[[2L]]; b <- case[[3L]]
  formula <- formulaOf(r, paste(case[[5L]], "+ (1 | g)", if (length(case) > 5L) case[[6L]]))
  # terms() itself warns where the response is subtracted from a written sum
  wantFixed <- suppressWarnings(terms(formulaOf(r, p), data = d))
  wantBart <- predictorsOf(suppressWarnings(terms(formulaOf(r, b), data = d)))
  # a term that holds the response is left to lm, which warns of it
  f <- attr(wantFixed, "factors")
  response <- if (length(f)) rownames(f)[1L]
  if (length(f) && any(colSums(f[rownames(f) %in% all.vars(formulaOf(r, p)[[2L]]), , drop = FALSE]) > 0)) next
  mf <- model.frame(delete.response(wantFixed), d)
  tt <- delete.response(wantFixed); attr(tt, "intercept") <- 1L
  wantX <- colnames(suppressWarnings(model.matrix(tt, mf)))[-1L]
  warned <- character()
  got <- tryCatch(suppressMessages(withCallingHandlers({
    fit <- stan4bart(formula, d, chains = 1L, cores = 1L, iter = 4L, warmup = 2L, seed = 2L, verbose = -1L,
                     test = d[1:3, ], bart_args = list(n.trees = 2L, keepTrees = TRUE),
                     # the range a mixed model gives is lme4's, and its absence warns
                     bart_range = "response")
    ev <- extract(fit, "ev")
    problems <- c(
      if (!identical(as.character(colnames(fit$X)), as.character(wantX))) paste("fixed", toString(colnames(fit$X)), "want", toString(wantX)),
      if (!identical(sort(colnames(fit$bartData@x)), wantBart)) paste("bart", toString(colnames(fit$bartData@x)), "want", toString(wantBart)),
      if (!isTRUE(all.equal(unname(predict(fit, d[1:3, ], type = "ev")), unname(ev[1:3, ])))) "predict differs",
      if (identical(formula[[2L]], quote(y)) && !any(grepl("\\by\\b", c(attr(wantFixed, "term.labels"), wantBart))) &&
          !isTRUE(all.equal(unname(predict(fit, d[1:3, names(d) != "y"], type = "ev")), unname(ev[1:3, ])))) "predict without y differs",
      if (!isTRUE(all.equal(unname(extract(fit, "ev", sample = "test")), unname(ev[1:3, ])))) "test differs")
    problems
  }, warning = function(w) {
    if (!grepl("leapfrog|not identifiable|parametric sampler|divergent|treedepth|Rhat|Bulk|Tail|E-BFMI", conditionMessage(w)))
      warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })), error = function(e) paste("ERROR", conditionMessage(e)))
  if (length(wantBart) == 0L && any(grepl("no bart component", got))) got <- NULL
  problems <- c(got, unique(warned))
  if (length(problems) > 0L)
    differing <- c(differing, paste(deparse(formula), "|", paste(problems, collapse = " ; ")))
}
expect_identical(differing, character(), info = paste(head(differing, 5L), collapse = "\n"))

# ---- mvbart ----
set.seed(1); n <- 30L
d <- data.frame(a = exp(rnorm(n)), b = exp(rnorm(n)), x = rnorm(n), u = rnorm(n), w = rnorm(n))
d$`v 1` <- rnorm(n)
responses <- c("cbind(a, b)", "cbind(log(a), b)", "cbind(a/b, b)")
rhs <- c("x", "x + u - u", "x + a - a", "x*u - u", "x - a", "x:u - a", "(x + u)^2 - u", "-1 + x", "x - 1 + u - u",
         "(x + u - u)*w", ".", ". - w", ". - a", ". - w - x:u", "x + (u - u)", "x - (u + a)", "x*a - a - x:a",
         "a - a + x", "x + x - x + u", "`v 1` + x", "-a + x", "x + (a - a) + u", ". - . + x", ". - w + w - u", "x %in% u - x", ".^2 - w", "x/u - x")
differing <- character()
for (r in responses) for (p in rhs) {
  f <- as.formula(paste(r, "~", p), env = globalenv())
  # terms() itself warns where an outcome is subtracted from '.'
  tt <- suppressWarnings(terms(f, data = d))
  factors <- attr(tt, "factors")
  want <- if (length(factors)) gsub("`", "", rownames(factors)[rowSums(factors) > 0L]) else character()
  if (any(want %in% all.vars(f[[2L]]))) next
  warned <- character()
  got <- tryCatch(withCallingHandlers({
    m <- mvbart(f, d, n.samples = 2L, n.burn = 1L, n.chains = 1L, n.trees = 3L, seed = 2L, verbose = FALSE, test = d[1:3, ],
                bart_args = list(keepTrees = TRUE))
    c(if (!identical(sort(dimnames(extract(m, "varcount"))$predictor), sort(want))) paste("predictors", toString(dimnames(extract(m, "varcount"))$predictor), "want", toString(want)),
      if (!is.null(predict(m, d[1:3, ])) && !identical(dim(predict(m, d[1:3, ]))[1L], 3L)) "predict")
  }, warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") }), error = function(e) paste("ERROR", conditionMessage(e)))
  if (length(want) == 0L && any(grepl("no predictors", got))) got <- NULL
  if (any(attr(tt, "order") > 1L))
    got <- if (any(grepl("^ERROR interaction terms", got))) NULL else "interaction not refused"
  problems <- c(got, unique(warned))
  if (length(problems))
    differing <- c(differing, paste(deparse(f), "|", paste(problems, collapse = " ; ")))
}
expect_identical(differing, character(), info = paste(head(differing, 5L), collapse = "\n"))

# ---- formulas given as strings ----
# read where the call is made, so a variable local to the caller is found
local({
  set.seed(1); n <- 30L
  d <- data.frame(y = rnorm(n), v = rnorm(n), w = rnorm(n), g = gl(3L, 10L))
  local({
    scale <- 2
    fit <- stan4bart("y ~ I(scale * v) + bart(w) + (1 | g)", d, iter = 0L)
    expect_identical(colnames(fit$X), "I(scale * v)")
    m <- mvbart("cbind(y, v) ~ I(scale * w)", d, n.samples = 2L, n.burn = 1L, n.chains = 1L, n.trees = 2L)
    expect_identical(dimnames(extract(m, "varcount"))$predictor, "I(scale * w)")
  })
  expect_error(mvbart(cbind(y, v) ~ bart(w), d), "takes no bart\\(\\)")
  expect_error(mvbart(cbind(y, v) ~ bart(w, k = 2), d), "'bart_args'")
  for (f in list(cbind(y, v) ~ w:g, cbind(y, v) ~ w * g, cbind(y, v) ~ w / g))
    expect_error(mvbart(f, d), "interaction terms", info = deparse(f))
})

# a long formula written out term by term is still taken
local({
  set.seed(1)
  d <- as.data.frame(matrix(rnorm(5L * 2002L), 5L))
  f <- reformulate(names(d)[-(1:2)], response = quote(cbind(V1, V2)))
  m <- mvbart(f, d, n.samples = 1L, n.burn = 0L, n.chains = 1L, n.trees = 1L, sigest = c(1, 1), seed = 1L)
  expect_identical(dim(extract(m, "varcount"))[1L], 2000L)
})

# A bar inside a function's arguments is R's "or", so the term is the number it
# makes, a fixed column as lm has it, and not a group term
local({
  set.seed(4); n <- 40L
  d <- data.frame(y = rnorm(n), u = runif(n) < 0.5, v = runif(n) < 0.3, x = runif(n), g = gl(4L, 10L))
  fit <- function(formula)
    stan4bart(formula, d, chains = 1L, cores = 1L, warmup = 2L, iter = 4L, verbose = -1L, seed = 1L,
              bart_args = list(n.trees = 3L, keepTrees = TRUE))
  for (term in c("as.numeric(u | v)", "I(u | v)")) {
    f <- fit(as.formula(paste("y ~", term, "+ bart(x) + (1 | g)")))
    expect_identical(colnames(f$X), colnames(model.matrix(as.formula(paste("y ~", term)), d))[2L], info = term)
    expect_identical(names(extract(f, "ranef")), "g", info = term)
    expect_identical(unname(predict(f, d, type = "indiv.fixef")), unname(extract(f, "indiv.fixef")), info = term)
    alone <- fit(as.formula(paste("y ~", term, "+ bart(x)")))
    expect_identical(length(alone$reTrms), 0L, info = term)
  }
  # group terms inside formula operators stay as they are
  f <- fit(y ~ bart(x) + (x || g))
  expect_identical(names(extract(f, "Sigma")), c("g", "g.1"))
  expect_identical(length(fit(y ~ (u + (1 | g)) + bart(x))$reTrms$cnms), 1L)
})

# lme4's covariance functions are not read: each stops before the fit and says
# what to write. A call without a bar stays R's or the user's own.
local({
  set.seed(5); n <- 40L
  d <- data.frame(y = rnorm(n), x = runif(n), z = runif(n), g = gl(4L, 10L))
  fit <- function(formula, ...)
    stan4bart(formula, d, chains = 1L, cores = 1L, warmup = 2L, iter = 4L, verbose = -1L, seed = 1L,
              bart_args = list(n.trees = 3L, keepTrees = TRUE), ...)
  stops <- function(term, advice) {
    words <- paste0("stan4bart does not read lme4's covariance functions, as in '", term, "'; ", advice)
    for (formula in c(paste("y ~ bart(z) + x +", term), paste("y ~ x + bart(z +", term, ")"),
                      paste0("y ~ bart(z) + x + (", term, ")")))
      expect_error(fit(as.formula(formula)), words, fixed = TRUE, info = formula)
  }
  stops("diag(x | g)", paste("write (x || g) instead, which gives the same model where the predictors are",
                             "numbers; for a factor it does not"))
  stops("us(x | g)", "write (x | g) instead")
  stops("cs(x | g)", "there is no counterpart of cs()")
  stops("ar1(x | g)", "there is no counterpart of ar1()")

  f <- fit(y ~ bart(z) + x + (x | g))
  expect_error(update(f, . ~ . + diag(x | g)), "lme4's covariance functions", fixed = TRUE)
  old <- f
  old$formula <- y ~ bart(z) + x + diag(x | g)
  expect_error(predict(old, d), "lme4's covariance functions", fixed = TRUE)

  m <- diag(2L)
  us <- function(v) 2 * v
  expect_identical(colnames(fit(y ~ bart(z) + us(x))$X), "us(x)")
  expect_identical(colnames(fit(y ~ bart(z) + I(x * sum(diag(m))))$X), "I(x * sum(diag(m)))")
})

# A call of several parts that is no formula operator is one term, as lm has
# it, in the fixed part and in bart(); dbarts::bart() is bart()
local({
  set.seed(6); n <- 40L
  d <- data.frame(y = rnorm(n), x = rnorm(n), u = runif(n), g = gl(4L, 10L))
  d$m <- matrix(rnorm(2L * n), n)
  twice <- function(a, b) a * b
  fit <- function(formula) {
    environment(formula) <- environment()
    stan4bart(formula, d, chains = 1L, cores = 1L, warmup = 2L, iter = 4L, verbose = -1L, seed = 1L,
              bart_args = list(n.trees = 3L, keepTrees = TRUE), bart_range = "response")
  }
  for (term in c("m[, 1]", "m[, 1, drop = TRUE]", "ifelse(x > 0, x, u)", "`if`(TRUE, x, u)", "twice(x, u)",
                 "pmin(x, u, 0.5)")) {
    f <- fit(as.formula(paste("y ~", term, "+ bart(x) + (1 | g)")))
    expect_identical(colnames(f$X), deparse(str2lang(term)), info = term)
    expect_equal(unname(predict(f, d[1:5, ])), unname(extract(f)[1:5, ]), info = term)
    f <- fit(as.formula(paste("y ~ x + bart(", term, ") + (1 | g)")))
    expect_identical(colnames(f$bartData@x), deparse(str2lang(term)), info = term)
    expect_equal(unname(predict(f, d[1:5, ])), unname(extract(f)[1:5, ]), info = term)
  }
  # values with no column behind them belong to the training rows
  for (term in c("x[seq_len(40L)]", "d[['x']]", "d[[\"x\"]]")) {
    f <- fit(as.formula(paste("y ~", term, "+ bart(u) + (1 | g)")))
    expect_identical(length(colnames(f$X)), 1L, info = term)
    expect_error(predict(f, d[1:5, ]), "is not a column of the fit's data", info = term)
  }
  base <- fit(y ~ x + bart(u) + (1 | g))
  for (f in list(y ~ x + dbarts::bart(u) + (1 | g), y ~ x + dbarts:::bart(u) + (1 | g))) {
    other <- fit(f)
    expect_identical(extract(other), extract(base))
    expect_identical(unname(predict(other, d[1:5, ])), unname(predict(base, d[1:5, ])))
  }
  # another fitting function, or another package's bart(), stops before a fit
  for (term in c("dbarts::bart2(u)", "dbarts::dbarts(u)", "BART::bart(u)", "bart2(u)"))
    expect_error(fit(as.formula(paste("y ~ x +", term, "+ (1 | g)"))), "cannot be used in a formula",
                 info = term)
  expect_error(fit(y ~ x + dbarts::bart(u, k = 2) + (1 | g)), "'bart_args'")
  bart2 <- function(x) x
  expect_identical(colnames(fit(y ~ bart2(x) + bart(u) + (1 | g))$X), "bart2(x)")
})

# Splines and polynomials, fit and predicted at new rows: the new rows are read
# by what the fit's rows gave, so a fit on the columns made by hand agrees
local({
  set.seed(7); n <- 50L
  d <- data.frame(y = rnorm(n), x = rnorm(n), u = runif(n), g = gl(5L, 10L))
  new <- data.frame(x = c(-1, 0.3, 1.2), u = c(0.2, 0.5, 0.9), g = gl(5L, 1L, 3L))
  fit <- function(formula, data, ...)
    stan4bart(formula, data, chains = 1L, cores = 1L, warmup = 2L, iter = 4L, verbose = -1L, seed = 1L,
              bart_args = list(n.trees = 3L, keepTrees = TRUE), bart_range = "response", ...)
  for (term in c("splines::ns(x, 3)", "splines::bs(x)", "poly(x, 3)")) {
    basis <- eval(str2lang(term), d)
    newBasis <- predict(basis, new$x)
    colnames(basis) <- colnames(newBasis) <- paste0("b", seq_len(ncol(basis)))
    byHand <- cbind(d, basis); newByHand <- cbind(new, newBasis)
    columns <- paste(colnames(basis), collapse = " + ")
    for (part in c("y ~ %s + bart(u) + (1 | g)", "y ~ u + bart(%s) + (1 | g)")) {
      f <- fit(as.formula(sprintf(part, term)), d, test = new)
      h <- fit(as.formula(sprintf(part, columns)), byHand, test = newByHand)
      info <- sprintf(part, term)
      expect_equal(unname(extract(f)), unname(extract(h)), info = info)
      expect_equal(unname(predict(f, new)), unname(predict(h, newByHand)), info = info)
      expect_equal(unname(extract(f, sample = "test")), unname(extract(h, sample = "test")), info = info)
      expect_equal(unname(predict(f, d[1:4, ])), unname(extract(f)[1:4, ]), info = info)
    }
  }
})

# A wrapper's dots: an offset, weights, subset or treatment is taken as lm takes
# it, evaluated where it was written
local({
  set.seed(8); n <- 40L
  d <- data.frame(y = rnorm(n), x = rnorm(n), trt = rep(0:1, 20L), g = gl(4L, 10L), v = runif(n))
  wrapper <- function(...)
    stan4bart(y ~ x + bart(x + trt) + (1 | g), d, chains = 1L, cores = 1L, warmup = 2L, iter = 4L,
              verbose = -1L, seed = 1L, bart_args = list(n.trees = 3L, keepTrees = TRUE),
              bart_range = "response", ...)
  outer <- function(...) wrapper(...)
  for (w in list(wrapper, outer)) local({
    o <- d$v; wt <- d$v + 1; rows <- 1:30; z <- "trt"
    direct <- wrapper(offset = d$v, weights = d$v + 1, subset = 1:30)
    through <- w(offset = o, weights = wt, subset = rows)
    expect_identical(extract(through), extract(direct))
    expect_error(predict(through, d[1:3, ]), "'o'")
    expect_identical(predict(through, d[1:3, ], offset = o[1:3]), predict(direct, d[1:3, ], offset = o[1:3]))
    for (value in list(quote(trt), "trt", quote(z)))
      expect_identical(eval(bquote(w(treatment = .(value))))$treatment, "trt")
  })
  # a name the wrapper alone holds is not found, as with lm
  only <- function(...) { inner <- d$v; wrapper(...) }
  for (argument in c("offset", "weights", "subset", "treatment"))
    expect_error(do.call("only", setNames(list(as.name("inner")), argument)), "inner", info = argument)
})

# A na.action of the user's is called once, on the frame of every variable, and
# the model is fitted to what it returns
local({
  set.seed(9); n <- 40L
  d <- data.frame(y = rnorm(n), x = rnorm(n), u = runif(n), g = gl(4L, 10L), h = factor(rep(c("a", "b"), 20L)),
                  w = runif(n, 0.5, 2), o = rnorm(n))
  d$m <- matrix(rnorm(2L * n), n)
  whole <- d
  d$x[3L] <- NA; d$u[5L] <- NA; d$m[7L, 2L] <- NA; d$g[9L] <- NA; d$w[11L] <- NA; d$o[13L] <- NA
  d$y[15L] <- NA
  calls <- 0L
  own <- function(object) { calls <<- calls + 1L; object[complete.cases(object), ] }
  fit <- function(data, na.action, ...)
    stan4bart(y ~ x + h + bart(u + m + h) + (1 | g), data, weights = w, offset = o, na.action = na.action,
              chains = 1L, cores = 1L, warmup = 2L, iter = 4L, verbose = -1L, seed = 1L,
              bart_args = list(n.trees = 3L, keepTrees = TRUE), bart_range = "response", ...)
  results <- function(f) list(extract(f), fitted(f), residuals(f))
  rows <- d[c(1L, 2L, 20L, 21L), ]
  a <- fit(d, own, test = rows)
  expect_identical(calls, 2L) # once for the fit's rows and once for the test rows
  b <- fit(d, na.omit, test = rows)
  expect_identical(results(a), results(b))
  expect_identical(extract(a, sample = "test"), extract(b, sample = "test"))
  expect_identical(results(fit(d, function(object) na.exclude(object))), results(fit(d, na.exclude)))
  # values filled in are fitted
  filled <- d
  filled$x[3L] <- median(d$x, na.rm = TRUE)
  fill <- function(object) { object$x[is.na(object$x)] <- median(object$x, na.rm = TRUE); na.omit(object) }
  expect_identical(results(fit(d, fill)), results(fit(filled, na.omit)))
  # as are changed values, with the rows as returned, their names lost or not
  double <- function(object) { object <- na.omit(object); object$x <- 2 * object$x; row.names(object) <- NULL; object }
  doubled <- d
  doubled$x <- 2 * d$x
  expect_equal(unname(results(fit(d, double))[[1L]]), unname(results(fit(doubled, na.omit))[[1L]]))
  repeated <- function(object) { object <- na.omit(object); object[c(1L, seq_len(nrow(object))), ] }
  expect_identical(length(fitted(fit(d, repeated))), nrow(na.omit(d)) + 1L)
  expect_error(fit(d, function(object) object), "only a bart\\(\\) predictor may have")
  expect_error(fit(d, function(object) object[0L, ]), "dropped every row")
  expect_error(fit(d, function(object) 1), "must return a data frame")
  expect_error(fit(d, function(object) object[complete.cases(object), -2L]), "must return the columns")
})

# A one-column matrix or a Matrix package value is an offset or weights, at the
# fit, on test rows and in predict()
local({
  set.seed(10); n <- 30L
  d <- data.frame(y = rnorm(n), x = rnorm(n), g = gl(3L, 10L), w = runif(n, 0.5, 2), o = rnorm(n))
  new <- d[1:4, ]
  # named apart from the data's columns, which would be read in their place
  fit <- function(weightValues, offsetValues, ...)
    stan4bart(y ~ x + bart(x) + (1 | g), d, weights = weightValues, offset = offsetValues, chains = 1L, cores = 1L, warmup = 2L,
              iter = 4L, verbose = -1L, seed = 1L, bart_args = list(n.trees = 3L, keepTrees = TRUE),
              bart_range = "response", ...)
  base <- fit(d$w, d$o, test = new, offset_test = new$o)
  forms <- list(matrix = function(v) matrix(v), row = function(v) t(v), one = function(v) array(v),
                Matrix = function(v) Matrix::Matrix(v, ncol = 1L),
                sparse = function(v) methods::as(v, "sparseVector"))
  draws <- function(expr) { set.seed(2); expr }
  for (name in names(forms)) {
    form <- forms[[name]]
    f <- fit(form(d$w), form(d$o), test = new, offset_test = form(new$o))
    expect_identical(extract(f), extract(base), info = name)
    expect_identical(extract(f, sample = "test"), extract(base, sample = "test"), info = name)
    expect_identical(draws(predict(f, new, type = "ppd", offset = form(new$o), weights = form(new$w))),
                     draws(predict(base, new, type = "ppd", offset = new$o, weights = new$w)), info = name)
    expect_identical(draws(predict(f, type = "ppd", weights = form(d$w))),
                     draws(predict(base, type = "ppd", weights = d$w)), info = name)
  }
  # read on new rows from a matrix column, as the offset argument and offset()
  d$om <- matrix(d$o)
  d$wm <- matrix(d$w)
  new <- d[1:4, ]
  f <- stan4bart(y ~ x + bart(x) + (1 | g), d, weights = wm, offset = om, chains = 1L, cores = 1L, warmup = 2L,
                 iter = 4L, verbose = -1L, seed = 1L, bart_args = list(n.trees = 3L, keepTrees = TRUE),
                 bart_range = "response")
  g <- stan4bart(y ~ x + bart(x) + (1 | g), d, weights = w, offset = o, chains = 1L, cores = 1L, warmup = 2L,
                 iter = 4L, verbose = -1L, seed = 1L, bart_args = list(n.trees = 3L, keepTrees = TRUE),
                 bart_range = "response")
  expect_identical(predict(f, new), predict(g, new))
  f <- stan4bart(y ~ x + offset(om) + bart(x) + (1 | g), d, chains = 1L, cores = 1L, warmup = 2L, iter = 4L,
                 verbose = -1L, seed = 1L, bart_args = list(n.trees = 3L, keepTrees = TRUE), bart_range = "response")
  expect_equal(unname(predict(f, new)), unname(extract(f)[1:4, ]))
})
