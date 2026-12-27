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
