# predict()'s na.action: what each part of a fit does with a row of new data
# that has a missing value

set.seed(63L)
n <- 60L
d <- data.frame(a = rnorm(n), b = runif(n, 0.1, 2), z = rep_len(c(0, 1, 1, 0, 1), n),
                g = factor(rep_len(letters[1:6], n)), o = rnorm(n, 0, 0.2), w = runif(n, 0.5, 2))
d$a[1:6] <- NA
d$y <- ifelse(is.na(d$a), 0, d$a) + d$z + rnorm(n, 0, 0.4)
fit <- suppressWarnings(
  stan4bart(y ~ log(z + 1) + offset(o) + bart(a + b) + (1 | g), d, weights = w, chains = 2L, cores = 1L,
            iter = 14L, warmup = 6L, seed = 4L, verbose = -1L,
            bart_args = list(n.trees = 5L, keepTrees = TRUE)))

# one missing value in each row but the last: one that the trees route, one that
# they do not, a fixed effect, a group, an offset and a weight
new <- d[7:13, c("a", "b", "z", "g", "o", "w")]
for (i in 1:6) new[i, i] <- NA
types <- c("ev", "ppd", "indiv.fixef", "indiv.ranef", "indiv.bart")
at_new <- function(rows, type = "ev", ...) {
  set.seed(5L)
  suppressWarnings(predict(fit, rows, type = type, ...))
}
na_rows <- function(x) which(unname(apply(is.na(x), 1L, all)))

# as before with none given, and NULL is no other
expect_error(at_new(new[2L, ]), "'b'.*use na.action = na.pass to give NA for them, or na.omit to drop them")
expect_error(at_new(new[5L, ]), "the offset of newdata row 1 is missing")
expect_error(at_new(new[6L, ], "ppd"), "the weight of newdata row 1 is missing")
usual <- at_new(new[c(1L, 3L, 4L, 7L), ])
expect_equal(na_rows(usual), 2L)
for (action in list(NULL, dbarts::na.keepPredictors, "na.keepPredictors", na.pass, "na.pass"))
  expect_identical(at_new(new[c(1L, 3L, 4L, 7L), ], na.action = action), usual)

# na.pass has NA for what is refused; the rest act on what each type reads
expected <- list(ev          = list(pass = c(2L, 3L, 5L), omit = 1:5),
                 ppd         = list(pass = c(2L, 3L, 5L, 6L), omit = 1:6),
                 indiv.fixef = list(pass = 3L, omit = c(3L, 5L)),
                 indiv.ranef = list(pass = integer(0L), omit = 4L),
                 indiv.bart  = list(pass = 2L, omit = 1:2))
drop <- function(object, ...) object[stats::complete.cases(object), , drop = FALSE]
exclude <- function(object, ...) stats::na.exclude(object)
for (type in types) {
  passed <- at_new(new, type, na.action = na.pass)
  expect_equal(na_rows(passed), expected[[type]]$pass, info = type)
  expect_equal(nrow(passed), 7L, info = type)
  left <- expected[[type]]$omit
  omitted <- at_new(new, type, na.action = na.omit)
  expect_equal(omitted, at_new(new[-left, ], type), info = type)
  excluded <- at_new(new, type, na.action = na.exclude)
  expect_equal(na_rows(excluded), left, info = type)
  expect_identical(excluded[-left, , drop = FALSE], omitted, info = type)
  expect_error(at_new(new, type, na.action = na.fail), "missing values", info = type)
  expect_identical(at_new(new, type, na.action = drop), omitted, info = type)
  expect_identical(at_new(new, type, na.action = exclude), excluded, info = type)
}
chains <- at_new(new, combine_chains = FALSE, na.action = na.exclude)
expect_equal(dim(chains), c(7L, 8L, 2L))
expect_identical(c(chains[7L, , ]), c(at_new(new, na.action = na.omit)[2L, ]))

# a function of the user's: once, on the variables as the model has them, and what
# it returns is predicted
calls <- 0L
fill <- function(object, ...) {
  calls <<- calls + 1L
  seen <<- names(object)
  for (name in names(object)) {
    column <- object[[name]]
    column[is.na(column)] <- if (is.factor(column)) "b" else 0
    object[[name]] <- column
  }
  if ("(weights)" %in% names(object))
    object[["(weights)"]] <- pmax(object[["(weights)"]], 0.5)
  object
}
filled <- new
filled$a[1L] <- filled$b[2L] <- filled$z[3L] <- filled$o[5L] <- 0
filled$g[4L] <- "b"
filled$w <- pmax(replace(filled$w, 6L, 0.5), 0.5)
for (type in types)
  expect_equal(at_new(new, type, na.action = fill), at_new(filled, type), info = type)
expect_identical(seen, c("a", "b"))
expect_identical(calls, length(types))
at_new(new, "ppd", na.action = fill, offset = c(NA, 1:6))
expect_identical(seen, c("log(z + 1)", "offset(o)", "a", "b", "g", "(offset)", "(weights)"))
expect_equal(at_new(new, offset = c(NA, 1:6), na.action = fill), at_new(filled, offset = 0:6))
expect_equal(na_rows(at_new(filled, offset = c(NA, 1:6), na.action = na.pass)), 1L)
expect_equal(at_new(filled, na.action = function(object, ...) object[7:5, ]), at_new(filled[7:5, ]))
expect_error(at_new(new, na.action = function(object, ...) object), "'b'")

# a row that a function leaves out is not read: its new level is refused only
# where the row stays
rows <- transform(d, h = factor(rep_len(c("u", "v"), n)))
level_fit <- suppressWarnings(
  stan4bart(y ~ z + bart(b + h) + (1 | g), rows, chains = 1L, cores = 1L, iter = 8L, warmup = 4L, seed = 4L,
            verbose = -1L, bart_args = list(n.trees = 3L, keepTrees = TRUE)))
level_new <- transform(rows[7:10, ], h = c("u", "w", "v", "u"))
expect_equal(predict(level_fit, level_new, na.action = function(object, ...) object[-2L, ]),
             predict(level_fit, level_new[-2L, ]))
expect_error(predict(level_fit, level_new, na.action = function(object, ...) object), "'h'|factor h")

# a function that makes the frame again, and so numbers its rows anew, returns
# the rows given where it changes no value but a missing one
remade <- function(object, ...)
  as.data.frame(lapply(fill(object), identity), check.names = FALSE)
expect_equal(unname(at_new(new, na.action = remade)), unname(at_new(filled)))

# with no row left the result has its draws, and R's random numbers stand
for (type in types) {
  expect_equal(dim(at_new(new, type, na.action = function(object, ...) object[0L, , drop = FALSE])), c(0L, 16L), info = type)
  set.seed(5L)
  before <- .Random.seed
  suppressWarnings(predict(fit, new[1:2, ], type = "ppd", na.action = na.omit))
  expect_identical(.Random.seed, before)
}
expect_equal(na_rows(at_new(new[1:2, ], "ppd", na.action = na.exclude)), 1:2)

# the refusal of a fit's own test rows names a call that works
advice <- "fit with bart_args = list(keepTrees = TRUE) and call predict(fit, newdata, na.action = na.pass)"
expect_error(
  stan4bart(y ~ z + bart(a + b), d, test = new[2L, ], chains = 1L, iter = 4L, warmup = 2L, verbose = -1L),
  advice, fixed = TRUE)
two <- function(...) mvbart(cbind(y, o) ~ a + b, d, n.samples = 4L, n.burn = 2L, n.chains = 1L, n.trees = 3L,
                            seed = 1L, bart_args = list(keepTrees = TRUE), ...)
expect_error(two(test = new[2L, ]), advice, fixed = TRUE)
both <- two()
expect_error(predict(both, new), "use na.action = na.pass to give NA for them")
expect_equal(na_rows(predict(both, new, na.action = na.pass)), 2L)
expect_identical(predict(both, new, na.action = na.pass)[-2L, , ], predict(both, new[-2L, ]))
expect_equal(na_rows(predict(both, new[2L, ], na.action = na.pass)), 1L)
expect_identical(predict(both, new, na.action = fill), predict(both, filled))
