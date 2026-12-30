# An offset() term inside bart() is the same term as one written after it:
# one fit, one printed formula and one reading of new rows.

set.seed(61)
n <- 80L
df <- data.frame(x = runif(n), w = runif(n), z = rnorm(n), u = runif(n, 1, 2), v = rnorm(n),
                 g = factor(sample(rep_len(paste0("g", 1:5), n))))
df$y <- with(df, sin(3 * x) + z + v + log(u) + rnorm(n, 0, 0.5))
new <- df[1:9, ]
new$v <- seq(10, 90, 10)

fit_it <- function(formula, ...)
  suppressWarnings(stan4bart(formula, df, cores = 1L, chains = 2L, warmup = 5L, iter = 12L, seed = 1L,
                             verbose = -1L, bart_args = list(keepTrees = TRUE), ...))
results <- function(fit)
  list(ev = extract(fit), fixef = extract(fit, "indiv.fixef"), bart = extract(fit, "indiv.bart"),
       test = extract(fit, sample = "test"), new = predict(fit, new), new_offset = predict(fit, new, offset = 1:9),
       formula = deparse(formula(fit)), printed = capture.output(print(fit))[2L])

inside <- results(fit_it(y ~ z + (1 | g) + bart(w + x + offset(v)), test = new))
outside <- results(fit_it(y ~ z + (1 | g) + bart(w + x) + offset(v), test = new))
expect_identical(inside, outside)
expect_identical(inside$printed, "formula: y ~ z + (1 | g) + bart(w + x) + offset(v)")
# the offset is in the new rows' predictions, with coefficient 1
expect_true(all(apply(inside$new, 1L, mean)[9L] > 80))
expect_equal(inside$test, inside$new)

# read from the data, not from the workspace
v <- df$v + 100
expect_identical(results(fit_it(y ~ z + (1 | g) + bart(w + x + offset(v)), test = new))$ev, outside$ev)
rm(v)

# two bart() terms, a term of the offset's own, a dbarts:: call and one that
# holds only an offset
expect_identical(
  results(fit_it(y ~ z + (1 | g) + bart(offset(v) + w) + dbarts::bart(x + offset(log(u))), test = new)),
  results(fit_it(y ~ z + (1 | g) + bart(w) + dbarts::bart(x) + offset(v) + offset(log(u)), test = new)))
expect_identical(
  results(fit_it(y ~ z + (1 | g) + bart(x + w) + bart(offset(v)), test = new))$ev,
  results(fit_it(y ~ z + (1 | g) + bart(x + w) + offset(v), test = new))$ev)
# nothing left for the trees
expect_error(fit_it(y ~ z + (1 | g) + bart(offset(v))), "no bart component")

# a seeded fit leaves R's generator as it was
set.seed(2)
before <- .Random.seed
invisible(fit_it(y ~ z + (1 | g) + bart(w + x + offset(v))))
expect_identical(.Random.seed, before)
