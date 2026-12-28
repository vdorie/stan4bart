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
  dt = data.frame(values_58 = values_58, number_58 = 2),
  name_58 = "values_58",
  number_name_58 = "number_58",
  by_name_58 = function(x) ifelse(x > 0, get(name_58), 0),
  by_text_58 = function(x, name) ifelse(x > 0, get(name), 0),
  by_code_58 = function(x) ifelse(x > 0, eval(as.name(name_58)), 0),
  by_call_58 = function(x) ifelse(x > 0, do.call("get", list(name_58)), 0),
  by_option_name_58 = function(x) ifelse(x > 0, getOption(paste0("stan4bart.", name_58)), 0),
  by_options_58 = function(x) {
    all <- base::options()
    ifelse(x > 0, all$stan4bart.values_58, 0)
  },
  by_some_options_58 = function(x) ifelse(x > 0, base::options()["stan4bart.values_58"][[1L]], 0),
  number_by_name_58 = function(x) x * get(number_name_58),
  number_by_option_58 = function(x) x * getOption("stan4bart.number_58"),
  sets_options_58 = function(x) {
    old <- base::options(digits = 4)
    on.exit(base::options(old))
    x * 2
  }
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
  "ifelse(x > 0, base::options()['stan4bart.values_58'][[1]], 0)",
  "by_name_58(x)", "by_text_58(x, 'values_58')", "by_code_58(x)", "by_call_58(x)", "by_option_name_58(x)",
  "by_options_58(x)", "by_some_options_58(x)"
)
right <- c(
  "I(x * with(dt, number_58[1]))", "I(x * nrow(dt) / 20)", "number_by_name_58(x)", "number_by_option_58(x)",
  "sets_options_58(x)", "I(x * base::options('stan4bart.number_58')[[1]])"
)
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
