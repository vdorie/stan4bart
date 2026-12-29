# Terms that read a variable with a value for each training row by a way that
# does not name it: at new rows each stops, and gives no training row's value.
# A term that reads one number by the same way predicts.

set.seed(58)
n <- 40L
df <- data.frame(x = rnorm(n), z = rnorm(n), h = gl(5L, 8L))
df$y <- df$x + rnorm(n)
new <- data.frame(x = rnorm(7L), z = rnorm(7L), h = gl(5L, 8L)[1:7])

# read from the global environment, as a user's are
values_58 <- rnorm(n)
outside <- list(
  values_58 = values_58,
  number_58 = 2,
  # tables with the names of functions
  t = data.frame(values_58 = values_58),
  dt = data.frame(values_58 = values_58, number_58 = 2)
)
for (name in names(outside)) assign(name, outside[[name]], envir = globalenv())
old_options <- base::options(stan4bart.values_58 = values_58, stan4bart.number_58 = 2)

parts <- c(
  bart = "y ~ x + bart(z + %s)",
  fixed = "y ~ %s + bart(z)",
  slope = "y ~ x + bart(z) + (0 + %s | h)",
  offset = "y ~ x + bart(z) + offset(%s)"
)
fit_term <- function(part, term, test = NULL) {
  formula <- as.formula(sprintf(parts[[part]], term), env = globalenv())
  suppressWarnings(stan4bart(formula, df, test = test, chains = 1L, cores = 1L, iter = 12L, warmup = 6L, seed = 57L,
                             verbose = -1L, bart_args = list(n.trees = 5L, keepTrees = TRUE)))
}

stopping <- c(
  "ifelse(x > 0, with(t, values_58), 0)",
  "ifelse(x > 0, with(dt, values_58), 0)",
  "ifelse(x > 0, eval(quote(values_58), dt), 0)",
  "ifelse(x > 0, base::options()['stan4bart.values_58'][[1]], 0)"
)
right <- c("I(x * with(dt, number_58[1]))", "I(x * nrow(dt) / 20)", "I(x * base::options('stan4bart.number_58')[[1]])")
for (part in names(parts)) {
  for (term in stopping) {
    fit <- fit_term(part, term)
    for (rows in list(new, new[1L, ]))
      expect_error(predict(fit, rows), "has one value for each training row and none for new rows", info = paste(part, term))
    expect_error(fit_term(part, term, test = new), "has one value for each training row and none for new rows",
                 info = paste(part, term))
  }
  want <- predict(fit_term(part, "I(x * 2)"), new)
  for (term in right)
    expect_equal(predict(fit_term(part, term), new), want, check.attributes = FALSE, info = paste(part, term))
}

base::options(old_options)
rm(list = names(outside), envir = globalenv())
