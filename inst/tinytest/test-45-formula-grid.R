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

# bart() is a term of its own: inside a function, an interaction, a group term or
# another bart() it stops, and the message quotes the call and says what to write
local({
  set.seed(5); n <- 40L
  d <- data.frame(y = rnorm(n), x = runif(n) + 0.5, z = runif(n), u = runif(n), g = gl(4L, 10L))
  fit <- function(formula)
    stan4bart(formula, d, chains = 1L, cores = 1L, warmup = 2L, iter = 4L, verbose = -1L, seed = 1L,
              bart_args = list(n.trees = 3L, keepTrees = TRUE))
  a_function <- "bart\\(\\) cannot be inside another function, as in '%s'; to transform a predictor, write bart\\(log\\(x\\)\\)"
  an_interaction <- "bart\\(\\) cannot be in an interaction .*, as in '%s'; write bart\\(x1 \\+ x2\\)"
  quoted <- function(call) gsub("([][().*+^|])", "\\\\\\1", call)
  # the formula's term, the call that the message quotes, and the message
  for (case in list(
    c("log(bart(x))", "log(bart(x))", a_function),
    c("scale(bart(x))", "scale(bart(x))", a_function),
    c("pmin(bart(x), 1)", "pmin(bart(x), 1)", a_function),
    c("ifelse(u > .5, bart(x), 0)", "ifelse(u > 0.5, bart(x), 0)", a_function),
    c("I(bart(x)^2)", "I(bart(x)^2)", a_function),
    c("log(bart(x), 2)", "log(bart(x), 2)", a_function),
    c("offset(bart(x))", "offset(bart(x))", a_function),
    c("exp(log(dbarts::bart(x)))", "log(dbarts::bart(x))", a_function),
    c("u:log(bart(x))", "log(bart(x))", a_function),
    c("(log(bart(x)) | g)", "log(bart(x))", a_function),
    c("bart(x):u", "bart(x):u", an_interaction),
    c("u * bart(x)", "u * bart(x)", an_interaction),
    c("u / bart(x)", "u/bart(x)", an_interaction),
    c("(u + bart(x))^2", "(u + bart(x))^2", an_interaction),
    c("u %in% bart(x)", "u %in% bart(x)", an_interaction),
    c("(bart(x) | g)", "bart(x) | g", "cannot be in a group term, as in '%s'"),
    c("diag(bart(x) | g)", "bart(x) | g", "cannot be in a group term, as in '%s'"),
    c("I(us(bart(x) | g))", "bart(x) | g", "cannot be in a group term, as in '%s'"),
    c("u - bart(x)", "z + u - bart(x)", "cannot be subtracted, as in '%s'"),
    c("u - (x + bart(x))", "z + u - (x + bart(x))", "cannot be subtracted, as in '%s'"),
    c("u - bart(x):x", "bart(x):x", an_interaction),
    c("bart(u + bart(x))", "bart(u + bart(x))", "cannot be inside another bart\\(\\), as in '%s'")))
    expect_error(fit(as.formula(paste("y ~ z +", case[1L], "+ (1 | g)"))),
                 sub("%s", quoted(case[2L]), case[3L], fixed = TRUE), info = case[1L])

  expect_error(fit(y ~ -bart(x) + z), "cannot be subtracted, as in '-bart(x)'", fixed = TRUE)

  # update() takes a bart() out before the fit, however it is spelled, and what
  # is subtracted after a bart() is not bart()
  two <- fit(y ~ z + bart(x) + dbarts::bart(u) + (1 | g))
  expect_equal(formula(two), y ~ z + bart(x) + dbarts::bart(u) + (1 | g))
  expect_identical(colnames(update(two, . ~ . - dbarts::bart(u))$bartData@x), "x")
  expect_identical(colnames(update(two, . ~ . - bart(x))$bartData@x), "u")
  expect_identical(colnames(update(two, . ~ . - bart(x) + bart(z))$bartData@x), c("u", "z"))
  expect_equal(unname(predict(two, d[1:5, ])), unname(extract(two)[1:5, ]))
  expect_identical(colnames(fit(y ~ z + u + bart(x) - u)$X), "z")

  # what is written as a sum is read as before, bart() in parentheses included
  base <- fit(y ~ z + bart(log(x)) + (1 | g))
  expect_identical(extract(fit(y ~ (bart(log(x)) + z) + (1 | g))), extract(base))
  expect_error(mvbart(cbind(y, z) ~ x + log(bart2(x)), d), "takes no bart2() in 'formula'", fixed = TRUE)
  expect_error(mvbart(cbind(y, z) ~ dbarts::bart2(x), d), "takes no dbarts::bart2() in 'formula'", fixed = TRUE)
  expect_error(mvbart(cbind(y, z) ~ xbart(x), d), "takes no xbart()", fixed = TRUE)
})

# A column named bart is a term like any other: the fit is that of the same
# formula with the column under another name
local({
  set.seed(6); n <- 40L
  d <- data.frame(y = rnorm(n), x = runif(n) + 0.5, u = runif(n), g = gl(4L, 10L))
  d$bart <- d$other <- runif(n)
  fit <- function(rhs, name)
    stan4bart(as.formula(paste("y ~", gsub("COLUMN", name, rhs))), d, chains = 1L, cores = 1L, warmup = 2L,
              iter = 4L, verbose = -1L, seed = 1L, bart_args = list(n.trees = 3L, keepTrees = TRUE))
  for (rhs in c("x + COLUMN + bart(u) + (1 | g)", "COLUMN + bart(u)", "x + bart(COLUMN)", "x + bart(u + COLUMN)",
                "x * COLUMN + bart(u)", "log(COLUMN) + bart(u)", "x + bart(u) + (COLUMN | g)",
                "bart(u) + . - g - u - COLUMN", "x + COLUMN - COLUMN + bart(u)")) {
    a <- fit(rhs, "bart"); b <- fit(rhs, "other")
    expect_identical(extract(a), extract(b), info = rhs)
    expect_identical(sub("^bart$", "other", colnames(a$bartData@x)), colnames(b$bartData@x), info = rhs)
    expect_identical(predict(a, d[1:5, ]), predict(b, d[1:5, ]), info = rhs)
  }
  m <- function(name)
    mvbart(as.formula(paste("cbind(y, x) ~ u +", name)), d, n.samples = 3L, n.burn = 1L, n.chains = 1L, n.trees = 2L,
           seed = 1L)
  expect_identical(extract(m("bart")), extract(m("other")))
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
  expect_error(fit(d, function(object) object), "only bart\\(\\) predictors may be missing")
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

# A treatment fit's counterfactual rows are the fit's own: a na.action of the
# user's is not called again for them, and an offset written with the treatment
# is computed from what it returned
local({
  set.seed(11); n <- 40L
  d <- data.frame(y = rnorm(n), x = rnorm(n), u = runif(n), z = rep(c(0, 1), 20L), g = gl(4L, 10L),
                  w = runif(n, 0.5, 2), o = rnorm(n))
  d$x[3L] <- NA
  calls <- 0L
  fit <- function(na.action, formula = y ~ x + bart(u + z) + (1 | g), data = d, treatment = "z", ...)
    eval(bquote(stan4bart(formula, data, na.action = na.action, treatment = .(treatment), chains = 1L, cores = 1L,
                          warmup = 2L, iter = 4L, verbose = -1L, seed = 1L,
                          bart_args = list(n.trees = 3L, keepTrees = TRUE), bart_range = "response", ...)))
  double <- function(object) { calls <<- calls + 1L; object <- na.omit(object); object$x <- 2 * object$x; object }
  a <- fit(double)
  expect_identical(calls, 1L)
  expect_identical(a$bartData@x.test[, "u"], a$bartData@x[, "u"])
  expect_identical(a$test$X[, "x"], a$X[, "x"])
  # with a grouping variable and a fixed effect the fit dropped on rows of their own
  e <- d
  e$g[7L] <- NA
  a <- fit(double, data = e)
  expect_identical(a$test$X[, "x"], a$X[, "x"])
  expect_identical(length(fitted(a, sample = "test")), 38L)
  down <- function(object) { object <- na.omit(object); object[object$z == 1 | seq_len(nrow(object)) %% 2L == 0L, ] }
  a <- fit(down)
  expect_identical(length(fitted(a, sample = "test")), length(fitted(a)))
  both <- function(object) { object <- na.omit(object); object[["(offset)"]] <- object[["(offset)"]] + 0; object[object[["(weights)"]] > 0, ] }
  a <- fit(both, weights = d$w, offset = d$o)
  expect_identical(unname(a$test$offset), unname(a$offset))

  # an offset written with the treatment, on the rows and values returned
  kept <- d[!is.na(d$x), ]
  renumber <- function(object) { object <- na.omit(object); row.names(object) <- NULL; object }
  check <- function(f, z, o, info) {
    expect_equal(as.vector(f$offset), z * o, info = info)
    expect_equal(as.vector(f$test$offset), (1 - z) * o, info = info)
  }
  seen <- NULL
  look <- function(object) { seen <<- names(object); na.omit(object) }
  written <- y ~ x + bart(u + z) + offset(z * o) + (1 | g)
  check(fit(look, written), kept$z, kept$o, "term")
  expect_true("o" %in% seen && !any(grepl("offset(", seen, fixed = TRUE)))
  check(fit(renumber, written), kept$z, kept$o, "renumbered")
  nm <- "z"
  check(fit(renumber, y ~ x + bart(u + z) + offset(o * get(nm)) + (1 | g)), kept$z, kept$o, "read by name")
  check(stan4bart(y ~ x + bart(u + z) + (1 | g), d, na.action = renumber, treatment = z, offset = z * o,
                  chains = 1L, cores = 1L, warmup = 2L, iter = 4L, verbose = -1L, seed = 1L,
                  bart_args = list(n.trees = 3L)), kept$z, kept$o, "argument")
  triple <- function(object) { object <- na.omit(object); object$o <- 3 * object$o; object }
  check(fit(triple, written), kept$z, 3 * kept$o, "changed")
  missing <- d
  missing$o[14L] <- NA
  filling <- function(object) { object$o[is.na(object$o)] <- 0; na.omit(object) }
  check(fit(filling, written, missing), kept$z, replace(kept$o, 13L, 0), "filled")
  d$t <- d$z == 1
  check(fit(renumber, y ~ x + bart(u + t) + offset(t * o) + (1 | g), treatment = "t"), kept$z, kept$o, "logical")
  expect_error(fit(renumber, y ~ x + bart(u) + offset(x * o) + (1 | g), treatment = "x"), "treatment must")
})

# test rows with fewer levels than the fit's, or none dropped, are placed by name
local({
  set.seed(12); n <- 40L
  d <- data.frame(y = rnorm(n), x = rnorm(n), u = runif(n), g = gl(4L, 10L), h = factor(rep(c("a", "b"), 20L)))
  d$x[3L] <- NA
  unused <- function(object) droplevels(na.exclude(object))
  fit <- function(na.action, test)
    stan4bart(y ~ x + h + bart(u) + (1 | g), d, na.action = na.action, test = test, chains = 1L, cores = 1L,
              warmup = 2L, iter = 4L, verbose = -1L, seed = 1L, bart_args = list(n.trees = 3L),
              bart_range = "response")
  rows <- d[c(1L, 3L, 5L, 7L), ]
  expect_identical(extract(fit(unused, rows), sample = "test"), extract(fit(na.exclude, rows), sample = "test"))
})

# the record a na.action leaves is kept whatever the values, as lm keeps it
local({
  set.seed(13); n <- 30L
  d <- data.frame(y = rnorm(n), x = rnorm(n), u = runif(n), g = gl(3L, 10L))
  d$x[c(4L, 9L)] <- NA
  fit <- function(na.action, data = d)
    stan4bart(y ~ x + bart(u) + (1 | g), data, na.action = na.action, chains = 1L, cores = 1L, warmup = 2L,
              iter = 4L, verbose = -1L, seed = 1L, bart_args = list(n.trees = 3L), bart_range = "response")
  scale_x <- function(object) { object <- na.exclude(object); object$x <- 2 * object$x; object }
  a <- fit(scale_x)
  expect_identical(length(fitted(a)), n)
  expect_identical(which(is.na(unname(fitted(a)))), c(4L, 9L))
  # rows dropped after na.exclude leave its record stale: every row left out
  # is then padded
  stale <- function(object) na.exclude(object)[-1L, ]
  expect_identical(which(is.na(unname(fitted(fit(stale))))), c(1L, 4L, 9L))
  # the fit's rows have the data's names, or the function's where they are not known
  backwards <- function(object) { object <- na.omit(object); object[rev(seq_len(nrow(object))), ] }
  kept <- as.character(setdiff(seq_len(n), c(4L, 9L)))
  a <- fit(backwards)
  expect_identical(rownames(a$X), rev(kept))
  expect_identical(row.names(a$frame), replace(as.character(seq_len(n)), as.integer(kept), rev(kept)))
  # the record of na.exclude() says which rows those with new names are
  renamed <- function(object) { object <- scale_x(object); row.names(object) <- paste0("r", seq_len(nrow(object))); object }
  a <- fit(renamed)
  expect_identical(rownames(a$X), kept)
  expect_identical(row.names(a$frame), as.character(seq_len(n)))
  expect_identical(which(is.na(unname(fitted(a)))), c(4L, 9L))
  unknown <- function(object) { object <- renamed(object); attr(object, "na.action") <- NULL; object }
  a <- fit(unknown)
  expect_identical(rownames(a$X), paste0("r", 1:28))
  expect_identical(length(fitted(a)), 28L)
})

# through a wrapper's dots, treatment is as in the call itself
local({
  set.seed(14); n <- 20L
  d <- data.frame(y = rnorm(n), x = rnorm(n), z = rep(c(0, 1), 10L), g = gl(2L, 10L))
  wrapper <- function(...)
    stan4bart(y ~ bart(x + z) + (1 | g), d, chains = 1L, cores = 1L, warmup = 1L, iter = 2L, verbose = -1L,
              bart_args = list(n.trees = 2L), ...)
  expect_null(wrapper(treatment = NULL)$treatment)
  expect_error(wrapper(treatment = factor(z)), "naming a column of 'data'")
})

# a fit leaves the workspace, and 'weights' and 'offset' of the user's, alone
local({
  set.seed(15); n <- 20L
  d <- data.frame(y = rnorm(n), x = rnorm(n), g = gl(2L, 10L), w = runif(n, 0.5, 2), o = rnorm(n))
  home <- new.env()
  home$d <- d
  home$weights <- "mine"
  formula <- y ~ bart(x) + (1 | g)
  environment(formula) <- home
  fit <- function() {
    weights <- d$w; offset <- d$o
    stan4bart(formula, d, weights = weights, offset = offset, chains = 1L, cores = 1L, warmup = 1L, iter = 2L,
              verbose = -1L, bart_args = list(n.trees = 2L))
  }
  f <- fit()
  expect_identical(sort(ls(home)), c("d", "weights"))
  expect_identical(home$weights, "mine")
  expect_identical(environment(formula(f)), home)
})
