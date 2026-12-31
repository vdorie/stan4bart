# formula(), terms() and model.frame() of a fit, called as a user calls them,
# from outside the package's namespace, whole and for one part of the model.

set.seed(62)
n <- 40L
df <- data.frame(w = runif(n), x = runif(n), z = rnorm(n), v = rnorm(n),
                 g = factor(rep_len(paste0("g", 1:4), n)))
df$y <- with(df, x + z + v + rnorm(n))

fit <- stan4bart(y ~ z + (1 | g) + bart(w + x + offset(v)), df, cores = 1L, chains = 1L, warmup = 3L,
                 iter = 6L, seed = 1L, verbose = -1L)

text_of <- function(...) paste(deparse(formula(fit, ...)), collapse = "")
expect_identical(text_of(), "y ~ z + (1 | g) + bart(w + x) + offset(v)")
expect_identical(text_of(type = "fixed"), "y ~ z + offset(v)")
expect_identical(text_of(type = "random"), "y ~ (1 | g)")
expect_identical(text_of(type = "bart"), "y ~ w + x")

labels_of <- function(...) attr(terms(fit, ...), "term.labels")
expect_identical(labels_of(type = "fixed"), "z")
expect_identical(labels_of(type = "bart"), c("w", "x"))
expect_identical(attr(terms(fit), "response"), 1L)
# the fixed part by default, as lme4's; the whole model when asked
expect_identical(labels_of(), "z")
expect_true(all(c("z", "g", "w", "x") %in% labels_of(type = "all")))

columns_of <- function(...) names(model.frame(fit, ...))
expect_true(all(c("y", "w", "x", "z", "g", "offset(v)") %in% columns_of()))
expect_identical(columns_of(type = "bart"), c("w", "x"))
expect_identical(columns_of(type = "random"), c("y", "g"))
expect_identical(nrow(model.frame(fit)), n)

# 'type' by position
expect_identical(formula(fit, "fixed"), formula(fit, type = "fixed"))
expect_identical(attr(terms(fit, "bart"), "term.labels"), c("w", "x"))
expect_identical(columns_of("random"), c("y", "g"))
expect_error(formula(fit, "other"), "should be one of")

# model.matrix is the fixed design, on the rows that are fit
expect_identical(model.matrix(fit), fit$X)
expect_error(model.matrix(fit, type = "random"), "should be")
df$f <- factor(rep_len(c("a", "b", "c"), n))
df$x[7L] <- NA
df$z[3L] <- NA
fit <- suppressWarnings(
  stan4bart(y ~ z + f + (1 | g) + bart(w + x), df, subset = w > 0.1, na.action = na.exclude, cores = 1L,
            chains = 1L, warmup = 3L, iter = 6L, seed = 1L, verbose = -1L))
expect_identical(nrow(model.matrix(fit)), length(fit$y))
expect_true(nrow(model.matrix(fit)) < nrow(model.frame(fit)))
expect_identical(colnames(model.matrix(fit)), rownames(extract(fit, "fixef")))

# 'assign' and 'contrasts' as lm's, and pointing into the terms of the fit;
# a design at new rows from those terms gives the fixed part that predict() does
df$x <- runif(n)
df$z <- rnorm(n)
df$h <- factor(rep_len(c("p", "p", "q"), n))
new <- df[c(2L, 8L, 33L), ]
for (fixed in c("f * h + poly(z, 2)", "0 + f + v + z:h", "z + I(2 * z) + v")) {
  formula <- as.formula(paste("y ~", fixed, "+ (1 | g) + bart(w + x)"))
  fit <- suppressMessages(suppressWarnings(
    stan4bart(formula, df, cores = 1L, chains = 1L, warmup = 3L, iter = 6L, seed = 1L, verbose = -1L,
              bart_args = list(keepTrees = TRUE, n.trees = 5L))))
  X <- model.matrix(fit)
  term_of <- function(design)
    setNames(c("(Intercept)", attr(terms(fit), "term.labels"))[attr(design, "assign") + 1L], colnames(design))
  design <- model.matrix(delete.response(terms(fit)), new)
  expect_identical(term_of(X), term_of(design)[colnames(X)], info = fixed)
  held <- lm(formula(fit, "fixed"), df)
  expect_identical(attr(X, "contrasts"), attr(model.matrix(held), "contrasts"), info = fixed)
  beta <- extract(fit, "fixef")
  centered <- sweep(design[, colnames(X), drop = FALSE], 2L, colMeans(X))
  expect_equal(unname(centered %*% beta), unname(predict(fit, new, type = "indiv.fixef")), info = fixed)
  expect_equal(unname(sweep(X, 2L, colMeans(X)) %*% beta), unname(extract(fit, "indiv.fixef")), info = fixed)
}

# a message from a user's function in a term is shown once in a fit with
# 'treatment'; one that names the treatment is run for both sets of rows
noisy_62 <- function(a) { message("noisy"); a }
df$t <- rep_len(c(0, 1), n)
messages_of <- function(formula) {
  count <- 0L
  withCallingHandlers(
    stan4bart(formula, df, treatment = t, cores = 1L, chains = 1L, warmup = 3L, iter = 6L, seed = 1L,
              verbose = -1L),
    message = function(m) {
      if (conditionMessage(m) == "noisy\n") count <<- count + 1L
      invokeRestart("muffleMessage")
    })
  count
}
expect_identical(messages_of(y ~ t + noisy_62(v) + bart(w)), 1L)
expect_identical(messages_of(y ~ t + bart(w + noisy_62(x))), 1L)
expect_identical(messages_of(y ~ noisy_62(t) + bart(w)), 2L)
