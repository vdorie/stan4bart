# stan4bart na.action = dbarts::na.keepPredictors, the default: a row missing
# only a bart() predictor is kept, and any other missing value drops the row

set.seed(32)
n <- 60L
d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z = rnorm(n),
                g = factor(rep(1:6, length.out = n)), w = runif(n) + 0.5, o = rnorm(n, 0, 0.1),
                tr = rep(0:1, length.out = n))
d$y <- sin(d$x1) + d$z + as.integer(d$g) / 6 + rnorm(n, 0, 0.3)
d$f <- factor(rep(c("a", "b", "c"), length.out = n))

fit_it <- function(data, form = y ~ bart(x1 + x2) + z + (1 | g), ..., weighted = FALSE) {
  common <- list(chains = 1, iter = 20, warmup = 10, verbose = -1L, seed = 1L,
                 bart_args = list(n.trees = 5, keepTrees = TRUE))
  args <- modifyList(common, list(...))
  if (weighted) do.call(stan4bart, c(list(form, data, weights = quote(w), offset = quote(o)), args))
  else do.call(stan4bart, c(list(form, data), args))
}
lens <- function(fit) c(y = length(fit$y), fitted = length(fitted(fit)),
                        na = sum(is.na(fitted(fit))))

# the default is dbarts' own action
expect_identical(formals(stan4bart)$na.action, quote(dbarts::na.keepPredictors))

# a row missing only a bart() predictor is kept, in the data's order
dx <- d
dx$x1[c(2L, 9L)] <- NA
fit <- fit_it(dx)
expect_equal(lens(fit), c(y = n, fitted = n, na = 0L))
expect_identical(dim(extract(fit, "ev")), c(n, 10L))
expect_true(!anyNA(extract(fit, "ev")))
expect_equal(sum(is.na(fit$bartData@x[, "x1"])), 2L)
expect_true(is.null(attr(fit$frame, "na.action.all")))

# na.omit restores the rows the model is fitted to, na.exclude pads them
fit <- fit_it(dx, na.action = na.omit)
expect_equal(lens(fit), c(y = n - 2L, fitted = n - 2L, na = 0L))
fit <- fit_it(dx, na.action = na.exclude)
expect_equal(lens(fit), c(y = n - 2L, fitted = n, na = 2L))
expect_equal(which(is.na(fitted(fit))), c(2L, 9L))

# na.pass is still refused
expect_error(fit_it(dx, na.action = na.pass), "na.action of 'na.pass' not allowed")

# a missing fixed predictor, group or response drops the row from every part,
# and fitted() pads it with NA
for (v in c("z", "g", "y")) {
  dv <- d
  dv[[v]][c(3L, 11L)] <- NA
  fit <- fit_it(dv)
  expect_equal(lens(fit), c(y = n - 2L, fitted = n, na = 2L), info = v)
  expect_equal(which(is.na(fitted(fit))), c(3L, 11L), info = v)
  expect_equal(nrow(fit$bartData@x), n - 2L, info = v)
  expect_equal(nrow(fit$X), n - 2L, info = v)
}

# a row missing a forest predictor and a fixed predictor is dropped
dm <- d
dm$x1[4L] <- NA
dm$z[4L] <- NA
dm$x2[5L] <- NA
fit <- fit_it(dm)
expect_equal(lens(fit), c(y = n - 1L, fitted = n, na = 1L))
expect_equal(which(is.na(fitted(fit))), 4L)
expect_equal(sum(is.na(as.matrix(fit$bartData@x))), 1L)

# a missing weight or offset is refused, as bart() refuses it; na.omit and
# na.exclude drop the row
for (v in c("w", "o")) {
  dv <- d
  dv[[v]][6L] <- NA
  expect_error(fit_it(dv, weighted = TRUE),
               paste0("'", if (v == "w") "weights" else "offset",
                      "' cannot be NA; use na.action = na.omit to drop those rows"),
               fixed = TRUE, info = v)
  expect_equal(lens(fit_it(dv, weighted = TRUE, na.action = na.omit)),
               c(y = n - 1L, fitted = n - 1L, na = 0L), info = v)
  expect_equal(lens(fit_it(dv, weighted = TRUE, na.action = na.exclude)),
               c(y = n - 1L, fitted = n, na = 1L), info = v)
}
# complete weights and offset are not refused, with a row kept for a bart() value
fit <- fit_it(dx, weighted = TRUE)
expect_equal(lens(fit), c(y = n, fitted = n, na = 0L))
expect_equal(fit$weights, d$w)

# a missing value in a factor of the forest is kept as well
dfac <- d
dfac$f[c(1L, 2L)] <- NA
fit <- fit_it(dfac, y ~ bart(x1 + f) + z + (1 | g))
expect_equal(lens(fit), c(y = n, fitted = n, na = 0L))
expect_equal(sum(is.na(fit$bartData@x[, "f"])), 2L)

# the range fit reads the rows complete in the forest's columns
for (range in c("mixed", "lm", "response")) {
  fit <- fit_it(dx, bart_range = range)
  expect_equal(lens(fit), c(y = n, fitted = n, na = 0L), info = range)
}
route <- stan4bart:::bart_range_route(fit_it(dx, iter = 0L), "lm")
expect_equal(route$info$n, n - 2L)
route <- stan4bart:::bart_range_route(fit_it(dx, iter = 0L), "mixed")
expect_equal(route$info$n, n - 2L)

# a binary response runs on the kept rows
db <- dx
db$y <- as.numeric(db$y > 0)
fit <- fit_it(db)
expect_equal(lens(fit), c(y = n, fitted = n, na = 0L))

# test data: forest predictors route a missing value that training had, and
# a missing fixed predictor pads the row
dt <- d[1:10, ]
dt$x1[c(1L, 2L)] <- NA
dt$z[3L] <- NA
fit <- fit_it(dx, test = dt)
ev <- extract(fit, "ev", sample = "test")
expect_identical(dim(ev), c(10L, 10L))
expect_identical(which(rowSums(is.na(ev)) > 0L), 3L)
fit <- fit_it(dx, test = dt, na.action = na.omit)
expect_identical(nrow(extract(fit, "ev", sample = "test")), 7L)
fit <- fit_it(dx, test = dt, na.action = na.exclude)
ev <- extract(fit, "ev", sample = "test")
expect_identical(dim(ev), c(10L, 10L))
expect_identical(which(rowSums(is.na(ev)) > 0L), c(1L, 2L, 3L))

# a test row missing a value in a forest column that training had none in is
# refused by the forest
expect_error(fit_it(d, test = dt))

# treatment: the counterfactual rows are the fit's own
fit <- fit_it(dx, y ~ bart(x1 + x2) + tr + (1 | g), treatment = quote(tr))
expect_identical(dim(extract(fit, "ev", sample = "test")), c(n, 10L))
expect_identical(dim(extract(fit, "ev")), c(n, 10L))
fit <- fit_it(dx, y ~ bart(x1 + x2) + tr + (1 | g), treatment = quote(tr), na.action = na.omit)
expect_identical(dim(extract(fit, "ev", sample = "test")), c(n - 2L, 10L))

# predict takes new rows as bart() does: a missing value the forest saw in
# training is routed
fit <- fit_it(dx)
pr <- predict(fit, dt[4:10, ], type = "ev")
expect_identical(nrow(pr), 7L)
dn <- dt[4:10, ]
dn$x1[1:2] <- NA
pr <- predict(fit, dn, type = "ev")
expect_identical(dim(pr), c(7L, 10L))
expect_true(!anyNA(pr))

# complete data: the actions agree draw for draw
fit_keep <- fit_it(d)
fit_omit <- fit_it(d, na.action = na.omit)
expect_identical(extract(fit_keep, "ev"), extract(fit_omit, "ev"))
