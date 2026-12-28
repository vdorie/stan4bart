# The group terms that are not a plain (x | g): lme4's us() and diag(), and a
# term without a column. The checks of diag() need no lme4 that knows it: each
# model is also written with its columns made by hand, under ||.

set.seed(3); n <- 120L
d <- data.frame(x = rnorm(n), v = rnorm(n, 5, 2), z = runif(n), g = gl(6L, 20L), h = gl(3L, 1L, n),
                f = factor(sample(c("a", "b", "c"), n, TRUE)))
d$y <- d$x + rnorm(6L)[d$g] + rnorm(6L)[d$g] * d$x + rnorm(n, 0, 0.5)
d$one <- 1
for (level in levels(d$f)) d[[paste0("f", level)]] <- as.numeric(d$f == level)
d$p1 <- poly(d$x, 2)[, 1L]; d$p2 <- poly(d$x, 2)[, 2L]
d$xfb <- d$x * d$fb; d$xfc <- d$x * d$fc
fit <- function(terms, ...)
  stan4bart(as.formula(paste("y ~ x + bart(z) +", terms)), d, chains = 2L, cores = 1L, warmup = 4L, iter = 12L,
            verbose = -1L, seed = 1L, bart_args = list(n.trees = 3L, keepTrees = TRUE), ...)
dense <- function(fit) unname(as.matrix(fit$reTrms$Zt))

# each term as written, the same model by hand, and its columns
by_hand <- list(
  list("diag(x | g)", "(x || g)", c("(Intercept)", "x")),
  list("diag(0 + x | g)", "(0 + x | g)", "x"),
  list("diag(f | g)", "(fb + fc || g)", c("(Intercept)", "fb", "fc")),
  list("diag(0 + f | g)", "(0 + fa + fb + fc || g)", c("fa", "fb", "fc")),
  list("diag(poly(x, 2) | g)", "(p1 + p2 || g)", c("(Intercept)", "poly(x, 2)1", "poly(x, 2)2")),
  list("diag(x * f | g)", "(x + fb + fc + xfb + xfc || g)", c("(Intercept)", "x", "fb", "fc", "x:fb", "x:fc")),
  list("diag(x | g:h)", "(x || g:h)", c("(Intercept)", "x")))
new <- d[c(1L, 25L, 50L, 51L), ]
new_groups <- new; new_groups$g <- factor(c("1", "new", "6", "new"))
for (case in by_hand) {
  a <- fit(case[[1L]]); b <- fit(case[[2L]])
  info <- case[[1L]]
  expect_identical(dense(a), dense(b), info = info)
  expect_equal(extract(a), extract(b), info = info)
  columns <- case[[3L]]
  expect_identical(unlist(unname(a$reTrms$cnms)), columns, info = info)
  group <- names(a$reTrms$flist)
  # one matrix, zero off its diagonal, with the variances of the terms by hand
  Sigma <- extract(a, "Sigma")
  expect_identical(names(Sigma), group, info = info)
  expect_identical(unname(dimnames(Sigma[[1L]])[1:2]), list(columns, columns), info = info)
  parts <- extract(b, "Sigma")
  for (j in seq_along(columns)) for (k in seq_along(columns))
    expect_equal(c(Sigma[[1L]][j, k, ]), if (j == k) c(parts[[j]]) else double(16L), info = info)
  ranef <- extract(a, "ranef")
  expect_identical(lapply(ranef, function(x) dimnames(x)[[1L]]), setNames(list(columns), group), info = info)
  expect_equal(unname(ranef[[1L]]), unname(extract(b, "ranef")[[1L]]), check.attributes = FALSE, info = info)
  expect_identical(names(a$mixing),
                   c("sigma", paste0(group, " sd", if (length(columns) > 1L) paste0(" ", columns)), "fit", "x coef"),
                   info = info)
  # new rows: the fit's groups, on rows that hold fewer levels of f, and groups
  # it has not seen
  expect_equal(unname(predict(a, new)), unname(extract(a)[c(1L, 25L, 50L, 51L), ]), info = info)
  set.seed(2); of_a <- predict(a, new_groups)
  set.seed(2); of_b <- predict(b, new_groups)
  expect_equal(of_a, of_b, info = info)
}

# us(), I() around a covariance function, a package in front, hom = FALSE and a
# double bar inside are other spellings
same <- function(a, b) expect_identical(extract(fit(a)), extract(fit(b)), info = paste(a, b))
same("us(x | g)", "(x | g)")
same("lme4::us(x | g)", "(x | g)")
same("us(f | g)", "(f | g)")
same("base::diag(x | g)", "diag(x | g)")
same("I(diag(x | g))", "diag(x | g)")
same("(diag((x | g)))", "diag(x | g)")
same("diag(x | g, hom = FALSE)", "diag(x | g)")
same("diag(x || g)", "(x || g)")
same("us(f || g)", "(f || g)")

# nested and crossed groups, two terms on one factor, and update()
Zt <- function(terms) {
  parsed <- fit(terms)$reTrms
  list(names(parsed$cnms), unlist(unname(parsed$cnms)), parsed$term)
}
expect_identical(Zt("diag(x | g/h)"), list(rep(c("h:g", "g"), each = 2L), rep(c("(Intercept)", "x"), 2L), c(1L, 1L, 2L, 2L)))
expect_identical(Zt("(1 | h) + diag(x | g)"), list(c("g", "g", "h"), c("(Intercept)", "x", "(Intercept)"), c(1L, 1L, 2L)))
two <- fit("diag(x | g) + (0 + v | g) + diag(0 + f | h)")
expect_identical(lapply(extract(two, "Sigma"), function(x) dimnames(x)[[1L]]),
                 list(g = c("(Intercept)", "x"), g.1 = "v", h = c("fa", "fb", "fc")))
expect_equal(unname(predict(two, new)), unname(extract(two)[c(1L, 25L, 50L, 51L), ]))
expect_identical(update(fit("(1 | h)"), . ~ . + diag(x | g))$reTrms$term, c(1L, 1L, 2L))

# formula() has each term as written, so update() takes it out, as lmer's does,
# whatever its spelling, and a refit is the fit of the formula without it
plain <- extract(fit("(1 | h)"))
for (term in c("us(x | g)", "diag(x | g)", "I(diag(x | g))", "base::diag(x | g)", "diag(x || g)", "us(x || g)",
               "diag(x | g, hom = FALSE)", "(x | g)")) {
  a <- fit(paste(term, "+ (1 | h)"))
  expect_equal(formula(a), as.formula(paste("y ~ x + bart(z) +", term, "+ (1 | h)")), info = term)
  without <- update(a, as.formula(paste(". ~ . -", term)))
  expect_identical(names(without$reTrms$cnms), "h", info = term)
  expect_identical(extract(without), plain, info = term)
  # the parts are read from the term, from the formula or from what is beside it
  expect_equal(unname(predict(a, new)), unname(extract(a)[c(1L, 25L, 50L, 51L), ]), info = term)
}

# the prior: shape, scale and autoscale take one value for each column, and the
# printed line shows the term as written
shown <- function(fit) {
  lines <- capture.output(print(fit))
  expect_identical(grep("prior on .*decov|predictors used", lines, value = TRUE),
                   grep("prior on .*decov|predictors used", capture.output(print(summary(fit))), value = TRUE))
  grep("^formula|prior on .*decov|predictors used", lines, value = TRUE)
}
used <- paste0("  predictors used: v / ", format(sd(d$v), digits = 3L))
expect_identical(shown(fit("diag(v | g) + (1 | h)")), c(
  "formula: y ~ x + bart(z) + diag(v | g) + (1 | h)",
  "prior on each column of diag(v | g): decov(shape = 1, scale = 1, autoscale = TRUE)", used,
  "prior on (1 | h): decov(shape = 1, scale = 1)"))
expect_identical(shown(fit("diag(v | g)", prior_covariance = decov(shape = c(1, 2), scale = c(3, 4))))[2L],
                 "prior on each column of diag(v | g): decov(shape = c(1, 2), scale = c(3, 4), autoscale = TRUE)")
# the call as printed can be written back: a value for each column where they
# differ, the intercept's too
expect_identical(shown(fit("diag(v | g)", prior_covariance = decov(autoscale = c(FALSE, TRUE))))[2L],
                 "prior on each column of diag(v | g): decov(shape = 1, scale = 1, autoscale = c(FALSE, TRUE))")
expect_error(fit("diag(v | g)", prior_covariance = decov(concentration = 1:2)),
             "2 values of concentration, which only a group term with correlated columns reads", fixed = TRUE)
expect_identical(extract(fit("diag(v | g)", prior_covariance = decov(scale = c(3, 4)))),
                 extract(fit("(v || g)", prior_covariance = decov(scale = c(3, 4)))))
expect_error(fit("diag(v | g)", prior_covariance = decov(scale = 1:3)),
             "3 values of scale for 2 group terms ((Intercept) in diag(v | g), v in diag(v | g))", fixed = TRUE)

# what has no counterpart stops and names itself
expect_error(fit("cs(x | g)"), "no counterpart of lme4's cs(), as in 'cs(x | g)'", fixed = TRUE)
expect_error(fit("I(ar1(x | g))"), "no counterpart of lme4's ar1(), as in 'ar1(x | g)'", fixed = TRUE)
expect_error(fit("diag(x | g, hom = TRUE)"), "no counterpart of 'hom = TRUE'", fixed = TRUE)
expect_error(fit("diag(x | g, 2)"), "diag() takes one group term", fixed = TRUE)
expect_error(fit("us(x | g, hom = TRUE)"), "us() takes one group term", fixed = TRUE)

# a call of one of these names without a bar is R's or the user's own
local({
  m <- diag(2L)
  us <- function(v) 2 * v
  own <- function(formula) stan4bart(formula, d, iter = 0L, verbose = -1L)
  expect_identical(colnames(own(y ~ bart(z) + us(x))$X), "us(x)")
  expect_identical(colnames(own(y ~ bart(z) + I(x * sum(diag(m))))$X), "I(x * sum(diag(m)))")
})

# A fit saved by 0.0-13, which read diag(x | g) as (x | g) and kept no formula as
# written, stops at new rows
old <- fit("(x | g)")
old$formula <- y ~ x + bart(z) + diag(x | g)
old$formula_written <- NULL
expect_error(predict(old, d), "fit the model again", fixed = TRUE)

# A term without a column stops by its name before the sampler, alone or beside
# others
for (term in c("(0 | g)", "(0 + offset(v) | g)", "(x - x + 0 | g)", "(-1 | g)", "(0 | g/h)", "(0 || g)", "diag(0 | g)")) for (beside in c("", " + (1 | h)")) {
  name <- if (term == "(0 | g/h)") "(0 | h:g)" else if (term == "(0 || g)") "(0 || g)" else term
  expect_error(fit(paste0(term, beside)), paste0("group term '", name, "' has no predictor; write (1 | "), fixed = TRUE,
               info = paste(term, beside))
}
