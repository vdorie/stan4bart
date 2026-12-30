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
