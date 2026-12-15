# The BART component carries the overall level, so the fixed-effect rank check
# runs as for a design with an intercept: a column the level makes redundant is
# dropped with lme4's message, under QR = FALSE and QR = TRUE alike.
#   (1) 'f:h', '0 + f:h' and '0 + h:f + z' drop one cell with lme4's message
#       and report the other coefficients; '0 + f:h' gives the fit of 'f:h';
#   (2) predict on new rows and the rows a fit excluded use the fit's columns;
#   (3) a constant column is dropped;
#   (4) a design with no redundant column draws as before.

set.seed(40)
n <- 120L
df <- data.frame(g = factor(sample(6L, n, TRUE)),
                 f = factor(sample(c("a", "b", "c"), n, TRUE)),
                 h = factor(sample(c("u", "v"), n, TRUE)),
                 z = rnorm(n), x1 = runif(n), x2 = runif(n))
df$y <- with(df, sin(3 * x1) + x2 + 0.5 * z + rnorm(6L)[g] + rnorm(n, sd = 0.3))

# Draw pins, checked where draws are exactly reproducible (dbarts' reference
# build, arm64 macOS), as test-reproducibility.R does, to its relative
# tolerance of 1e-12: another machine with that build and toolchain can differ
# in the last bits. The 'f:h' fit drops 'fc:hv', and its values move if the
# column is kept. The other three have no redundant column, and their values
# were recorded on the build before the rule. CI's reference-build step
# (check-standard.yaml) runs this file and expects its 50 results, so a check
# added or removed here changes that count.
if (at_home() && identical(dbarts:::buildInfo()$mode, "reference") &&
    identical(Sys.info()[["sysname"]], "Darwin") && identical(R.version$arch, "aarch64")) {
  pinned <- function(fit) {
    draws <- c(1L, dim(fit$stan)[2L])
    rows <- intersect(c("aux.1", "beta.1", "beta.3"), rownames(fit$stan))
    c(fit$bart_train[c(1L, 40L, 80L, 120L), draws, ], fit$stan[rows, draws, ])
  }
  # A failure names how far the pin moved, which tells a last-bit difference
  # between machines from a change in the draws.
  expect_pinned <- function(values, reference, name) {
    moved <- if (length(values) == length(reference))
      max(abs(values - reference) / abs(reference)) else NA_real_
    expect_equal(values, reference, tolerance = 1e-12,
                 info = sprintf("%s: largest relative difference %.3g", name, moved))
  }
  fit_pin <- function(fixed, qr)
    stan4bart(as.formula(paste("y ~ bart(x1 + x2) + (1 | g) +", fixed)), df, verbose = -1L,
              chains = 1L, cores = 1L, warmup = 10L, iter = 20L, seed = 4L, QR = qr,
              bart_args = list(n.trees = 5L))
  fit <- suppressMessages(fit_pin("f:h", FALSE))
  expect_identical(colnames(fit$X), c("fa:hu", "fb:hu", "fc:hu", "fa:hv", "fb:hv"))
  expect_pinned(unname(pinned(fit)),
                c(0.29544963756519715, 1.3658468852674912, 0.29544963756519632,
                  0.84643617015837913, 0.70704140869513588, 1.2421241477272638,
                  0.70704140869513576, 0.99166834757623512, 0.92563591437038129,
                  0.36120885425768218, 0.37392577375468233, 0.92914799685553195,
                  0.20208012213194787, 0.17671428024465277),
                "f:h")
  expect_pinned(unname(pinned(fit_pin("f + h", FALSE))),
                c(-0.35315878473472784, 0.4228829921591547, 0.2247701265487122,
                  0.2247701265487092, -0.9597670028079176, 0.31263566355992112,
                  0.28192155289271448, 0.28192155289271148, 0.79952700560744083,
                  -0.5141981610021148, -0.20918347737574169, 0.76654173328176356,
                  -0.084918315382319545, 0.057958505011670262),
                "f + h")
  expect_pinned(unname(pinned(fit_pin("f + f:h", TRUE))),
                c(-0.51224915102502877, 0.84793768811661185, -0.014832710003105043,
                  -0.014832710003106264, -0.30733555072894569, 0.49063470393198338,
                  -0.15181421883033952, 0.34656278182744737, 0.95938676283247959,
                  0.20325286866141692, -0.039302746052057413, 0.97225128131430594,
                  0.37780401645183581, -0.22077607474841715),
                "f + f:h")
  expect_pinned(unname(pinned(fit_pin("f:z", FALSE))),
                c(0.058543221470515994, 0.71827990393866248, 0.38634194679728989,
                  0.55816336268074307, 0.57636769945998856, 1.2495429017003894,
                  1.3958859614188412, 1.3958859614188428, 0.73666280202264867,
                  0.51032584169067152, 0.27109365249415635, 0.70223912124037913,
                  0.4648924568048195, 0.5089190630285404),
                "f:z")
}

fit_with <- function(fixed, data = df, ...) {
  stan4bart(as.formula(paste("y ~ bart(x1 + x2) + (1 | g) +", fixed)), data, verbose = -1L,
            chains = 1L, cores = 1L, warmup = 20L, iter = 40L, seed = 1L,
            bart_args = list(n.trees = 5L, keepTrees = TRUE), ...)
}
messages_of <- function(expr) {
  msgs <- character()
  value <- withCallingHandlers(expr, message = function(m) {
    msgs <<- c(msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(value = value, messages = msgs)
}
rank_message <- "fixed-effect model matrix is rank deficient so dropping 1 column / coefficient\n"
cells <- c("fa:hu", "fb:hu", "fc:hu", "fa:hv", "fb:hv")

if (at_home()) local({
  for (qr in c(FALSE, TRUE)) {
    # 'f:h' and '0 + f:h' drop the last cell with lme4's message, and are one fit
    a <- messages_of(fit_with("f:h", QR = qr))
    b <- messages_of(fit_with("0 + f:h", QR = qr))
    expect_identical(colnames(a$value$X), cells)
    expect_identical(attr(a$value$X, "col.dropped"), c("fc:hv" = 6L))
    expect_identical(a$messages, rank_message)
    expect_identical(colnames(b$value$X), cells)
    expect_identical(b$messages, rank_message)
    expect_equal(extract(a$value, "fixef"), extract(b$value, "fixef"), tolerance = 0)
    expect_equal(extract(a$value, "indiv.bart"), extract(b$value, "indiv.bart"), tolerance = 0)

    d <- messages_of(fit_with("0 + h:f + z", QR = qr))
    expect_identical(colnames(d$value$X), c("z", "hu:fa", "hv:fa", "hu:fb", "hv:fb", "hu:fc"))
    expect_identical(attr(d$value$X, "col.dropped"), c("hv:fc" = 7L))
    expect_identical(d$messages, rank_message)

    # predict on new rows builds the fit's columns: the training rows predict
    # as the fit gave them
    for (fit in list(a$value, d$value)) {
      expect_equal(predict(fit, df[1:10, ], type = "indiv.fixef"),
                   extract(fit, "indiv.fixef")[1:10, ], tolerance = 1e-12)
      expect_equal(predict(fit, df[1:10, ], type = "ev"), extract(fit, "ev")[1:10, ],
                   tolerance = 1e-12)
    }
  }

  # the rows a fit excluded take the fit's columns: the fixed effect of a row
  # missing a bart() predictor differs from that of kept row 1 by its columns
  dn <- df
  dn$x1[c(3L, 8L)] <- NA
  for (fixed in c("f:h", "0 + h:f + z")) {
    fit <- suppressMessages(fit_with(fixed, data = dn, na.action = na.exclude))
    expect_equal(nrow(fit$X), n - 2L)
    fixef <- extract(fit, "indiv.fixef")
    expect_equal(dim(fixef), c(n, 20L))
    beta <- extract(fit, "fixef")
    X <- model.matrix(as.formula(paste("~", fixed)), df)[, colnames(fit$X), drop = FALSE]
    expect_equal(fixef[c(3L, 8L), ] - rep(fixef[1L, ], each = 2L),
                 sweep(X[c(3L, 8L), ], 2L, X[1L, ]) %*% beta, check.attributes = FALSE,
                 tolerance = 1e-12)
  }

  # a constant column is dropped, the other kept
  dk <- df
  dk$k <- 2
  m <- messages_of(fit_with("k + z", data = dk))
  expect_identical(colnames(m$value$X), "z")
  expect_identical(attr(m$value$X, "col.dropped"), c(k = 1L))
  expect_identical(m$messages, rank_message)

  # no redundant column: nothing dropped, no message
  for (fixed in c("f + h", "f + f:h", "f:z", "f * z")) {
    m <- messages_of(fit_with(fixed))
    expect_null(attr(m$value$X, "col.dropped"))
    expect_equal(length(m$messages), 0L)
  }
})
