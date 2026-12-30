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
