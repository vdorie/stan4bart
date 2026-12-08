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

# a missing weight or offset stops the fit only on a row it keeps, as bart()
# refuses it; a row dropped for its response, a fixed predictor or a group
# drops with it. na.omit and na.exclude drop every such row
for (v in c("w", "o")) {
  channel <- if (v == "w") "weights" else "offset"
  message <- paste0("'", channel, "' cannot be NA; use na.action = na.omit to drop those rows")
  dv <- d
  dv[[v]][6L] <- NA
  expect_error(fit_it(dv, weighted = TRUE), message, fixed = TRUE, info = v)
  # also when another row is kept with a missing forest predictor
  dvx <- dv
  dvx$x1[2L] <- NA
  expect_error(fit_it(dvx, weighted = TRUE), message, fixed = TRUE, info = v)
  expect_equal(lens(fit_it(dv, weighted = TRUE, na.action = na.omit)),
               c(y = n - 1L, fitted = n - 1L, na = 0L), info = v)
  expect_equal(lens(fit_it(dv, weighted = TRUE, na.action = na.exclude)),
               c(y = n - 1L, fitted = n, na = 1L), info = v)
  # a row missing the value and one the fit drops anyway: the fit runs and pads it
  for (other in c("y", "z", "g")) {
    do <- d
    do[[v]][6L] <- NA
    do[[other]][6L] <- NA
    fit <- fit_it(do, weighted = TRUE)
    expect_equal(lens(fit), c(y = n - 1L, fitted = n, na = 1L), info = paste(v, other))
    expect_equal(which(is.na(fitted(fit))), 6L, info = paste(v, other))
    expect_equal(length(fit$weights), n - 1L, info = paste(v, other))
    expect_equal(lens(fit_it(do, weighted = TRUE, na.action = na.omit)),
                 c(y = n - 1L, fitted = n - 1L, na = 0L), info = paste(v, other))
    # a second row missing only the value is still refused
    do[[v]][7L] <- NA
    expect_error(fit_it(do, weighted = TRUE), message, fixed = TRUE, info = paste(v, other))
  }
  # a row missing only a forest predictor and the value is kept, so refused
  dvb <- d
  dvb[[v]][6L] <- NA
  dvb$x1[6L] <- NA
  expect_error(fit_it(dvb, weighted = TRUE), message, fixed = TRUE, info = v)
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

# test rows: a missing weight stops the fit unless a missing fixed value drops
# the row, and a response missing in the training data does not matter
dtw <- d[1:10, ]
dtw$w[3L] <- NA
expect_error(fit_it(d, weighted = TRUE, test = dtw), "the weights of the test rows 3 are missing")
dtw$z[3L] <- NA
fit <- fit_it(d, weighted = TRUE, test = dtw)
expect_identical(which(rowSums(is.na(extract(fit, "ev", sample = "test"))) > 0L), 3L)

# treatment: the counterfactual rows follow the fit's own rows. A row the fit
# drops is dropped from them as well: omitted under na.omit, padded with NA
# otherwise, with no NaN draw and no warning
ftr <- y ~ bart(x1 + x2) + tr + (1 | g)
quiet_fit <- function(...) {
  warned <- character()
  fit <- withCallingHandlers(fit_it(..., form = ftr, treatment = quote(tr)),
                             warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_identical(warned, character(0))
  fit
}
dtr <- d
dtr$y[6L] <- NA
dtr$w[6L] <- NA
dtr$w[8L] <- NA   # a row missing only its weight: dropped under na.omit and na.exclude
for (info in c("omit", "exclude")) {
  act <- get(paste0("na.", info))
  fit <- quiet_fit(dtr, weighted = TRUE, na.action = act)
  tst <- extract(fit, "ppd", sample = "test")
  ev <- extract(fit, "ev", sample = "test")
  if (info == "omit") {
    expect_identical(dim(tst), c(n - 2L, 10L), info = info)
    expect_identical(nrow(ev), n - 2L, info = info)
    expect_true(!anyNA(tst), info = info)
  } else {
    expect_identical(dim(tst), c(n, 10L), info = info)
    expect_identical(which(rowSums(is.na(tst)) > 0L), c(6L, 8L), info = info)
    expect_identical(which(rowSums(is.na(ev)) > 0L), c(6L, 8L), info = info)
  }
}
# the default: a row missing its response and weight is padded, with no NaN draw
dkp <- dtr
dkp$w[8L] <- d$w[8L]
fit <- quiet_fit(dkp, weighted = TRUE)
expect_silent(extract(fit, "ppd", sample = "test"))
tst <- extract(fit, "ppd", sample = "test")
expect_identical(dim(tst), c(n, 10L))
expect_identical(which(rowSums(is.na(tst)) > 0L), 6L)
expect_identical(which(rowSums(is.na(extract(fit, "ev", sample = "test"))) > 0L), 6L)
# a row the fit keeps keeps its counterfactual
fit <- quiet_fit(d, weighted = TRUE)
expect_identical(dim(extract(fit, "ppd", sample = "test")), c(n, 10L))
# a binary response: a dropped row's draws are missing with no warning
dbt <- dtr
dbt$y <- as.numeric(d$y > 0)
dbt$y[6L] <- NA
fit <- quiet_fit(dbt)
expect_silent(extract(fit, "ppd", sample = "test"))
expect_identical(which(rowSums(is.na(extract(fit, "ppd", sample = "test"))) > 0L), 6L)
