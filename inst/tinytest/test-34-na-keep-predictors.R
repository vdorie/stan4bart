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
# and a fit records it by name, as a function would carry its package's source
# into every saved fit
expect_identical(fit_it(d, iter = 12L, warmup = 6L)$na.action, "na.keepPredictors")
expect_identical(fit_it(d, iter = 12L, warmup = 6L, na.action = na.omit)$na.action, na.omit)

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
expect_error(fit_it(d, weighted = TRUE, test = dtw), "the weight of test row 3 is missing")
dtw$z[3L] <- NA
fit <- fit_it(d, weighted = TRUE, test = dtw)
expect_identical(which(rowSums(is.na(extract(fit, "ev", sample = "test"))) > 0L), 3L)

# under na.omit and na.exclude a test row missing only its weight or its offset
# drops from the test sample as the same row drops from training: omitted, or
# padded with NA, and the rest are the draws of the fit without that row
dtw <- d[1:10, ]
dtw$w[3L] <- NA
dtw$z[8L] <- NA
dto <- d[1:10, ]
ot3 <- replace(rep(0.5, 10L), 5L, NA)
for (act in list(na.omit, na.exclude)) {
  omitted <- identical(act, na.omit)
  by_weight <- fit_it(d, weighted = TRUE, test = dtw, na.action = act)
  by_offset <- fit_it(d, test = dto, offset_test = ot3, na.action = act)
  ev_w <- extract(by_weight, "ev", sample = "test")
  ev_o <- extract(by_offset, "ev", sample = "test")
  expect_identical(nrow(ev_w), if (omitted) 8L else 10L)
  expect_identical(nrow(ev_o), if (omitted) 9L else 10L)
  if (!omitted) {
    expect_identical(which(rowSums(is.na(ev_w)) > 0L), c(3L, 8L))
    expect_identical(which(rowSums(is.na(ev_o)) > 0L), 5L)
  }
  # the same draws as the fit whose test rows leave out the missing one
  by_hand <- fit_it(d, weighted = TRUE, test = dtw[-c(3L, 8L), ], na.action = act)
  expect_identical(ev_w[rowSums(is.na(ev_w)) == 0L, , drop = FALSE],
                   extract(by_hand, "ev", sample = "test"))
  by_hand <- fit_it(d, test = dto[-5L, ], offset_test = ot3[-5L], na.action = act)
  expect_identical(ev_o[rowSums(is.na(ev_o)) == 0L, , drop = FALSE],
                   extract(by_hand, "ev", sample = "test"))
}
# the default keeps the refusal, and so does a counterfactual's offset_test
expect_error(fit_it(d, test = dto, offset_test = ot3), "the offset of test row 5 is missing")

# a level of a fixed factor that only a dropped row holds has no column: the
# training design and the test and counterfactual designs agree on that, for
# every cause that drops the row, under every action, on both routes; the test
# sample is the fit's on the rows left
dlev <- d
dlev$f <- as.character(dlev$f)
dlev$f[5L] <- "rare"
dlev$f <- factor(dlev$f)
form_f <- y ~ bart(x1 + x2) + z + f + tr + (1 | g)
dtest_f <- dlev[c(1:4, 6:12), ]
for (cause in c("z", "y", "g", "x1")) for (act in list(dbarts::na.keepPredictors, na.omit, na.exclude)) {
  dd <- dlev
  dd[[cause]][5L] <- NA
  dropped <- !(cause == "x1" && identical(act, dbarts::na.keepPredictors))
  info <- paste(cause, identical(act, na.omit), identical(act, na.exclude))
  f_trt <- fit_it(dd, form_f, treatment = quote(tr), na.action = act)
  f_tst <- fit_it(dd, form_f, test = dtest_f, na.action = act)
  if (dropped) {
    left <- dd[-5L, ]
    left$f <- droplevels(left$f)
    f_left <- fit_it(left, form_f, treatment = quote(tr), na.action = na.omit)
    expect_identical(colnames(f_trt$X), colnames(f_left$X), info = info)
    ev <- extract(f_trt, "ev", sample = "test")
    expect_identical(if (nrow(ev) == n) ev[-5L, , drop = FALSE] else ev,
                     extract(f_left, "ev", sample = "test"), info = info)
    f_left_tst <- fit_it(left, form_f, test = dtest_f, na.action = na.omit)
    expect_identical(extract(f_tst, "ev", sample = "test"),
                     extract(f_left_tst, "ev", sample = "test"), info = info)
  } else {
    # a row missing only a BART predictor stays, with its level
    expect_true("fq" %in% colnames(f_trt$X) || "frare" %in% colnames(f_trt$X), info = info)
    expect_identical(nrow(extract(f_tst, "ev", sample = "test")), 11L, info = info)
  }
}
# a factor carrying contrasts keeps them when a row is dropped and every level
# stays in use: the fit is the one on the complete data's contrasts
dcon <- d
dcon$f3 <- factor(rep(c("p", "q", "r"), length.out = n))
contrasts(dcon$f3) <- contr.sum(3)
dcon$y[7L] <- NA
f_con <- fit_it(dcon, y ~ bart(x1 + x2) + z + f3 + (1 | g))
expect_identical(colnames(f_con$X), c("z", "f31", "f32"))
expect_equal(unname(attr(f_con$X, "contrasts")$f3), unname(contr.sum(3)))
expect_equal(unname(f_con$X[1:3, "f31"]), c(1, 0, -1))
# a level only the dropped row holds is dropped, with the contrasts, and said
dcon$f3[7L] <- NA
dcon$f3 <- factor(as.character(dcon$f3), levels = c("p", "q", "r", "s"))
dcon$f3[7L] <- "s"
contrasts(dcon$f3) <- contr.sum(4)
warned <- character()
withCallingHandlers(fit_it(dcon, y ~ bart(x1 + x2) + z + f3 + (1 | g)),
                    warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
expect_true("contrasts dropped from factor f3 due to missing levels" %in% warned)

# a column the rank check drops sits at the same place in the test design
dcol <- dlev
dcol$z2 <- 2 * dcol$z
dcol$z[5L] <- NA
rank_note <- function(expr)
  withCallingHandlers(expr, message = function(m)
    if (grepl("fixed-effect model matrix is rank deficient so dropping 1 column", conditionMessage(m), fixed = TRUE))
      invokeRestart("muffleMessage"))
f_col <- rank_note(fit_it(dcol, y ~ bart(x1 + x2) + z + z2 + f + tr + (1 | g), treatment = quote(tr)))
dcol_left <- dcol[-5L, ]
dcol_left$f <- droplevels(dcol_left$f)
f_col_left <- rank_note(fit_it(dcol_left, y ~ bart(x1 + x2) + z + z2 + f + tr + (1 | g), treatment = quote(tr), na.action = na.omit))
expect_identical(colnames(f_col$X), colnames(f_col_left$X))
expect_identical(extract(f_col, "ev", sample = "test")[-5L, ], extract(f_col_left, "ev", sample = "test"))

# an offset() term and the offset argument are evaluated on the test rows, as
# lm and bart() read them on new rows, when offset_test is NULL: the draws are
# those of a fit given the evaluated values as offset_test, with offsets that
# differ between the training and the test rows
dof <- d
dof$o5 <- seq(40, 50, length.out = n)
dtt5 <- d[1:10, ]
dtt5$o5 <- seq(60, 80, length.out = 10)
f_term <- fit_it(dof, y ~ bart(x1 + x2) + z + offset(o5), test = dtt5)
f_plain <- fit_it(dof, y ~ bart(x1 + x2) + z + offset(o5), test = dtt5, offset_test = 0)
expect_identical(extract(f_term, sample = "test"), extract(f_plain, sample = "test"))
f_arg <- fit_it(dof, y ~ bart(x1 + x2) + z, offset = quote(o5), test = dtt5)
f_arg_given <- fit_it(dof, y ~ bart(x1 + x2) + z, offset = quote(o5), test = dtt5, offset_test = dtt5$o5)
expect_identical(extract(f_arg, sample = "test"), extract(f_arg_given, sample = "test"))
# offset_test adds to the formula's offset() terms on the test rows
f_add <- fit_it(dof, y ~ bart(x1 + x2) + z + offset(o5), test = dtt5, offset_test = 2)
expect_equal(rowMeans(extract(f_add, sample = "test") - extract(f_term, sample = "test")),
             rep(2, 10L), tolerance = 1e-8)
# and replaces only what the offset argument would give there
f_arg_other <- fit_it(dof, y ~ bart(x1 + x2) + z, offset = quote(o5), test = dtt5, offset_test = 2)
expect_equal(rowMeans(extract(f_arg_other, sample = "test") - extract(f_arg, sample = "test")),
             2 - dtt5$o5, tolerance = 1e-8)
dtt5$e <- seq(1, 2, length.out = 10)
dof$e <- seq(1, 3, length.out = n)
f_expr <- fit_it(dof, y ~ bart(x1 + x2) + z + offset(o5), offset = quote(log(e)), test = dtt5)
f_expr_given <- fit_it(dof, y ~ bart(x1 + x2) + z + offset(o5), offset = quote(log(e)), test = dtt5,
                       offset_test = log(dtt5$e))
expect_identical(extract(f_expr, sample = "test"), extract(f_expr_given, sample = "test"))
# an argument that cannot be read on the test rows is refused, naming offset_test
ov <- rnorm(n)
expect_error(fit_it(dof, y ~ bart(x1 + x2) + z, offset = quote(ov), test = dtt5),
             paste0("the fit's 'offset' was given as 'ov', which has one value for each training row and none for the ",
                    "rows of 'test'; give 'offset_test' for them, the same values if they are the training rows"),
             fixed = TRUE)
expect_error(fit_it(dof, y ~ bart(x1 + x2) + z, offset = quote(o5), test = dtt5[, names(dtt5) != "o5"]),
             "'o5', which cannot be evaluated on the rows of 'test'; give 'offset_test' for them", fixed = TRUE)
expect_inherits(fit_it(dof, y ~ bart(x1 + x2) + z, offset = quote(ov), test = dtt5, offset_test = 3), "stan4bartFit")
# predict() on the same rows agrees with the test sample, the offset given
# adding to the fit's
expect_equal(predict(f_term, dtt5, type = "ev"), extract(f_term, sample = "test"), check.attributes = FALSE)
expect_equal(predict(f_arg, dtt5, type = "ev"), extract(f_arg, sample = "test"), check.attributes = FALSE)
expect_equal(predict(f_expr, dtt5, type = "ev"), extract(f_expr, sample = "test"), check.attributes = FALSE)
expect_equal(predict(f_term, dtt5, type = "ev", offset = 1:10) - predict(f_term, dtt5, type = "ev"),
             matrix(1:10, 10, 10 * 3, byrow = FALSE)[, seq_len(ncol(predict(f_term, dtt5, type = "ev")))],
             check.attributes = FALSE, tolerance = 1e-8)
# a fit given only offset_test or only offset_type has no offset argument: its
# predictions at new rows carry no offset, at one row and at the test row count
f_none <- fit_it(d, test = d[1:12, ])
f_ot <- fit_it(d, test = d[1:12, ], offset_test = seq(-1, 1, length.out = 12))
f_ty <- fit_it(d, test = d[1:12, ], offset_type = "default")
expect_null(f_ot$offset_expr)
expect_null(f_ty$offset_expr)
for (nr in c(1L, 12L, 20L)) {
  nd_r <- d[21:(20 + nr), ]
  expect_identical(predict(f_ot, nd_r, type = "ev"), predict(f_none, nd_r, type = "ev"))
  expect_identical(predict(f_ty, nd_r, type = "ev"), predict(f_none, nd_r, type = "ev"))
}
expect_identical(dim(predict(f_ty, d[1:12, ])), c(12L, 10L))
# predict(offset =) agrees with the term plus offset_test, continuous and binary
expect_equal(predict(f_term, dtt5, type = "ev", offset = 2), extract(f_add, sample = "test"),
             check.attributes = FALSE, tolerance = 1e-8)
dbin <- dof
dbin$yb <- as.integer(dbin$y > median(dbin$y))
f_bterm <- fit_it(dbin, yb ~ bart(x1 + x2) + z + offset(o5 / 40 - 1.5), test = dtt5)
f_badd <- fit_it(dbin, yb ~ bart(x1 + x2) + z + offset(o5 / 40 - 1.5), test = dtt5, offset_test = 0.5)
f_b0 <- fit_it(dbin, yb ~ bart(x1 + x2) + z + offset(o5 / 40 - 1.5), test = dtt5, offset_test = 0)
expect_identical(extract(f_bterm, sample = "test"), extract(f_b0, sample = "test"))
expect_true(all(extract(f_badd, sample = "test") != extract(f_bterm, sample = "test")))
expect_equal(predict(f_bterm, dtt5, type = "ev", offset = 0.5), extract(f_badd, sample = "test"),
             check.attributes = FALSE, tolerance = 1e-8)
f_vec <- fit_it(dof, y ~ bart(x1 + x2) + z, offset = quote(ov))
expect_error(predict(f_vec, dtt5),
             paste0("the fit's 'offset' was given as 'ov', which has one value for each training row and none for the ",
                    "rows of 'newdata'; give predict an 'offset' to use in its place, or leave 'newdata' out if ",
                    "they are the training rows"), fixed = TRUE)
expect_inherits(predict(f_vec, dtt5, offset = 3), "array")
# a plain vector belongs to the training rows: it is never copied onto other
# rows, as many as the training ones or not, and an offset given for the new
# rows stands in for it
d_same <- dof[n:1, ]
for (rows in list(d_same, dtt5, dtt5[1L, ])) {
  expect_error(fit_it(dof, y ~ bart(x1 + x2) + z, offset = quote(ov), test = rows),
               "none for the rows of 'test'; give 'offset_test' for them", fixed = TRUE)
  expect_error(predict(f_vec, rows, type = "ev"), "none for the rows of 'newdata'", fixed = TRUE)
}
parts_at <- function(fit, rows)
  predict(fit, rows, type = "indiv.bart") + predict(fit, rows, type = "indiv.fixef")
expect_equal(predict(f_vec, d_same, type = "ev", offset = ov[n:1]), parts_at(f_vec, d_same) + ov[n:1],
             tolerance = 1e-10)
expect_equal(predict(f_vec, d_same, type = "ev", offset = 3), parts_at(f_vec, d_same) + 3, tolerance = 1e-10)
f_vec_test <- fit_it(dof, y ~ bart(x1 + x2) + z, offset = quote(ov), test = d_same, offset_test = ov[n:1])
expect_equal(extract(f_vec_test, sample = "test"), extract(f_vec, sample = "train")[n:1, ],
             check.attributes = FALSE, tolerance = 1e-10)
# the values alone and a vector within an expression of the columns are the
# training rows' as well
d_same$i <- rev(seq_len(n))
dof$i <- seq_len(n)
lookup <- c(a = 1, b = 2, c = 3)
for (offset_arg in list(ov, quote(ov + z), quote(dof$o5), quote(dof[, "o5"]))) {
  f_own <- fit_it(dof, y ~ bart(x1 + x2) + z, offset = offset_arg)
  label <- if (is.numeric(offset_arg)) "given as a numeric vector, which has" else
    paste0("given as '", deparse(offset_arg), "', which has")
  expect_error(predict(f_own, d_same), label, fixed = TRUE)
  expect_equal(predict(f_own, d_same, type = "ev", offset = 1), parts_at(f_own, d_same) + 1, tolerance = 1e-10)
}
# an expression of the columns is read on the new rows, and an offset given
# adds to it; so is one with a number or a table from outside the data, which
# may have as many values as the data have rows
two <- 2
for (offset_arg in list(quote(o5), quote(o5 / two), quote(lookup[as.character(f)]), quote(ov[i]))) {
  f_read <- fit_it(dof, y ~ bart(x1 + x2) + z, offset = offset_arg)
  at_new <- as.vector(eval(offset_arg, d_same))
  expect_equal(predict(f_read, d_same, type = "ev"), parts_at(f_read, d_same) + at_new, tolerance = 1e-10)
  expect_equal(predict(f_read, d_same, type = "ev", offset = 1), parts_at(f_read, d_same) + at_new + 1,
               tolerance = 1e-10)
}
# the training rows themselves are as they were, and a treatment fit's
# counterfactual rows, which are the fit's own, keep the vector
expect_identical(predict(f_vec, type = "ev"), extract(f_vec, "ev"))
f_vec_trt <- fit_it(dof, y ~ bart(x1 + x2) + tr + (1 | g), offset = quote(ov), treatment = quote(tr))
expect_equal(as.vector(f_vec_trt$test$offset), ov)
# reading what kind of offset it is leaves the random number stream alone
set.seed(11)
before <- .Random.seed
invisible(stan4bart:::row_requirements(list(offset = quote(z + ov + rnorm(n))), dof, environment()))
expect_identical(.Random.seed, before)
f_trt <- fit_it(dof, y ~ bart(x1 + x2) + tr + (1 | g) + offset(o5), treatment = quote(tr))
f_trt0 <- fit_it(dof, y ~ bart(x1 + x2) + tr + (1 | g) + offset(o5), treatment = quote(tr), offset_test = 0)
expect_identical(extract(f_trt, sample = "test"), extract(f_trt0, sample = "test"))
# a transformed term in a treatment fit reads the fit's column
dlog <- d
dlog$lz <- log(abs(d$z) + 1)
dlog$az <- abs(d$z) + 1
f_log <- fit_it(dlog, y ~ bart(x1 + x2) + log(az) + tr, treatment = quote(tr))
f_col <- fit_it(dlog, y ~ bart(x1 + x2) + lz + tr, treatment = quote(tr))
expect_identical(unname(extract(f_log, sample = "test")), unname(extract(f_col, sample = "test")))
# a test row missing the offset term's variable: refused under the default,
# dropped under na.omit and padded under na.exclude
dtm <- dtt5
dtm$o5[4L] <- NA
expect_error(fit_it(dof, y ~ bart(x1 + x2) + z + offset(o5), test = dtm),
             "the offset of test row 4 is missing; fill it or drop that row from 'test'", fixed = TRUE)
expect_identical(nrow(extract(fit_it(dof, y ~ bart(x1 + x2) + z + offset(o5), test = dtm, na.action = na.omit),
                              sample = "test")), 9L)
f_ex <- fit_it(dof, y ~ bart(x1 + x2) + z + offset(o5), test = dtm, na.action = na.exclude)
expect_identical(which(rowSums(is.na(extract(f_ex, sample = "test"))) > 0L), 4L)
# and so is the offset argument's
expect_error(fit_it(dof, y ~ bart(x1 + x2) + z, offset = quote(o5), test = dtm),
             "the offset of test row 4 is missing", fixed = TRUE)
f_exa <- fit_it(dof, y ~ bart(x1 + x2) + z, offset = quote(o5), test = dtm, na.action = na.exclude)
expect_identical(which(rowSums(is.na(extract(f_exa, sample = "test"))) > 0L), 4L)

# predict(): a missing offset is refused, naming the rows, and an offset
# without newdata is refused where it would be ignored
f_pred <- fit_it(d)
nd <- d[1:6, ]
ev0 <- predict(f_pred, nd, type = "ev")
expect_error(predict(f_pred, nd, type = "ev", offset = c(NA, 1:5)),
             "the offset of newdata row 1 is missing; fill it or drop that row from 'newdata' and 'offset'", fixed = TRUE)
expect_error(predict(f_pred, nd, type = "ppd", offset = c(1, NA, NA, 4:6)),
             "the offsets of the newdata rows 2, 3 are missing", fixed = TRUE)
expect_equal(rowMeans(predict(f_pred, nd, type = "ev", offset = 1:6) - ev0), as.double(1:6), tolerance = 1e-8)
# it is one number or one per row, and is not recycled to the rows
for (offset_arg in list(c(0, 100), 1:3, 1:12, matrix(0, 6L, 2L), numeric()))
  for (type in c("ev", "ppd"))
    expect_error(predict(f_pred, nd, type = type, offset = offset_arg),
                 "'offset' must be one number or one per row of 'newdata' (6)", fixed = TRUE)
expect_equal(predict(f_pred, nd, type = "ev", offset = 2), ev0 + 2, tolerance = 1e-10)
expect_error(predict(f_pred, type = "ev", offset = 1), "'offset' is read only with 'newdata'", fixed = TRUE)
expect_identical(predict(f_pred, type = "ev"), extract(f_pred, "ev"))

# treatment: the counterfactual rows follow the fit's own rows. A row the fit
# drops is dropped from them as well: omitted under na.omit, padded with NA
# otherwise, with no NaN draw and no warning
ftr <- y ~ bart(x1 + x2) + tr + (1 | g)
quiet_fit <- function(...) {
  warned <- character()
  fit <- withCallingHandlers(fit_it(..., form = ftr, treatment = quote(tr)),
                             warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
  # without lme4, which is only suggested, the initial fit warns of it: that
  # is the machine's, not the fit's rows
  expect_identical(warned[!startsWith(warned, "lme4 is not installed")], character(0))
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

# a treatment fit whose dropped row also misses a forest predictor every kept
# row has: the forest never sees that row, so the fit runs and the row is
# missing; the draws are those of the fit with the predictor filled in
dsw <- d
dsw$y[6L] <- NA
dsx <- dsw
dsx$x2[6L] <- NA
for (info in c("default", "omit", "exclude")) {
  act <- switch(info, default = dbarts::na.keepPredictors, omit = na.omit, exclude = na.exclude)
  f_x <- fit_it(dsx, ftr, treatment = quote(tr), na.action = act)
  f_f <- fit_it(dsw, ftr, treatment = quote(tr), na.action = act)
  e_x <- extract(f_x, sample = "test")
  expect_identical(e_x, extract(f_f, sample = "test"), info = info)
  expect_identical(nrow(e_x), if (info == "omit") n - 1L else n, info = info)
  if (info != "omit") {
    expect_true(all(is.na(e_x[6L, ])), info = info)
    expect_true(all(is.na(extract(f_x, "indiv.bart", sample = "test")[6L, ])), info = info)
  }
}

# kept rows keep their counterfactual, draw for draw, as a fit without the
# dropped row gives
f_all <- fit_it(dsw, ftr, treatment = quote(tr))
f_cut <- fit_it(dsw[-6L, ], ftr, treatment = quote(tr))
expect_identical(extract(f_all, sample = "test")[-6L, ], extract(f_cut, sample = "test"))

# a missing response under the default with an offset that replaces a part
do <- d
do$y[6L] <- NA
for (ot in c("fixef", "ranef", "bart", "parametric")) {
  for (trt in c(FALSE, TRUE)) {
    info <- paste(ot, if (trt) "treatment" else "train")
    fit <- if (trt) fit_it(do, ftr, weighted = FALSE, treatment = quote(tr), offset = quote(o), offset_type = ot)
           else fit_it(do, offset = quote(o), offset_type = ot)
    rows_na <- function(x) which(apply(is.na(x), 1L, any))
    ev <- extract(fit)
    expect_identical(rows_na(ev), 6L, info = info)
    expect_identical(rows_na(cbind(fitted(fit))), 6L, info = info)
    expect_identical(rows_na(cbind(residuals(fit))), 6L, info = info)
    if (trt) expect_identical(rows_na(extract(fit, sample = "test")), 6L, info = info)
  }
}

# store = "trees": fitted() of the test sample is the draws' row means, and
# missing on the rows the fit dropped
dst <- d
dst$y[6L] <- NA
fit <- fit_it(dst, ftr, treatment = quote(tr), bart_args = list(n.trees = 5, keepTrees = TRUE), store = "trees")
fv <- fitted(fit, sample = "test")
expect_identical(which(is.na(fv)), 6L)
expect_equal(fv[-6L], rowMeans(extract(fit, sample = "test"))[-6L])
dtf <- d[1:10, ]
dtf$z[2L] <- NA
dtf$g[4L] <- NA
fit <- fit_it(d, test = dtf, bart_args = list(n.trees = 5, keepTrees = TRUE), store = "trees")
fv <- fitted(fit, sample = "test")
expect_identical(which(is.na(fv)), c(2L, 4L))
expect_equal(fv[-c(2L, 4L)], rowMeans(extract(fit, sample = "test"))[-c(2L, 4L)])

# offset_test: one number or one per test row, a missing value on a kept row
# refused, and under na.omit cut by the dropped rows
dtt <- d[1:10, ]
expect_error(fit_it(d, test = dtt, offset_test = c(1, 2)),
             "'offset_test' must be one number or one per test row (10)", fixed = TRUE)
expect_error(fit_it(d, test = dtt, offset_test = letters[1:10]),
             "'offset_test' must be one number or one per test row (10)", fixed = TRUE)
fit <- fit_it(d, test = dtt, offset_test = 2)
expect_identical(nrow(extract(fit, sample = "test")), 10L)
ot <- rep(0, 10L)
ot[c(3L, 7L)] <- NA
expect_error(fit_it(d, test = dtt, offset_test = ot),
             "the offsets of the test rows 3, 7 are missing; fill them or drop those rows from 'test' and 'offset_test'",
             fixed = TRUE)
ot <- rep(0, 12L)
ot[1:6] <- NA
dtt12 <- d[1:12, ]
expect_error(fit_it(d, test = dtt12, offset_test = ot), "the offsets of the test rows 1, 2, 3, 4, 5 and 1 more are missing", fixed = TRUE)
# a missing offset on a row dropped for a predictor is not refused
dtz <- dtt
dtz$z[3L] <- NA
ot <- rep(0, 10L)
ot[3L] <- NA
fit <- fit_it(d, test = dtz, offset_test = ot)
expect_identical(which(rowSums(is.na(extract(fit, sample = "test"))) > 0L), 3L)
# under na.omit each offset lands on its own row
ot <- (1:10) * 100
fit_o <- fit_it(d, test = dtz, offset_test = ot, na.action = na.omit)
fit_0 <- fit_it(d, test = dtz, na.action = na.omit)
shift <- rowMeans(extract(fit_o, sample = "test") - extract(fit_0, sample = "test"))
expect_equal(shift, ot[-3L], tolerance = 1e-6)
# a treatment fit asks for it in terms of 'data'
dto <- d
dto$z[3L] <- NA
expect_error(fit_it(dto, ftr, treatment = quote(tr), offset_test = replace(rep(0, n), 5L, NA)),
             "the offset of test row 5 is missing; fill it or drop that row from 'data' and 'offset_test'", fixed = TRUE)

# a treatment fit's counterfactual rows take the fit's offset
dof <- d
dof$o5 <- 5
f_off <- fit_it(dof, ftr, treatment = quote(tr), offset = quote(o5))
# the offset is the whole difference from the same fit with a zero offset_test
f_zero <- fit_it(dof, ftr, treatment = quote(tr), offset = quote(o5), offset_test = 0)
expect_equal(extract(f_off, sample = "test") - extract(f_zero, sample = "test"),
             array(5, dim(extract(f_off, sample = "test"))), check.attributes = FALSE)
# and the effect is the one a fit with the offset folded into the response
# gives, to sampling noise
dfold <- dof
dfold$y <- dfold$y - 5
effect <- function(f) mean((extract(f, sample = "test") - extract(f)) * ifelse(f$frame$tr == 1, -1, 1))
e_off <- effect(fit_it(dof, ftr, treatment = quote(tr), offset = quote(o5), iter = 300, warmup = 150))
e_fold <- effect(fit_it(dfold, ftr, treatment = quote(tr), iter = 300, warmup = 150))
expect_true(abs(e_off - e_fold) < 0.7)
# under na.omit the offset is cut by the dropped rows
dod <- dof
dod$y[6L] <- NA
f_omit <- fit_it(dod, ftr, treatment = quote(tr), offset = quote(o5), na.action = na.omit)
expect_identical(nrow(extract(f_omit, sample = "test")), n - 1L)
