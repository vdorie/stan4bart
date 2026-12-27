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
# column is kept. The other three have no redundant column, so the rule leaves
# them alone. CI's reference-build step (check-standard.yaml) runs this file and
# finds the pins by the "largest relative difference" in their 'info', so keep
# those words.
if (at_home() && identical(dbarts:::buildInfo()$mode, "reference") &&
    identical(Sys.info()[["sysname"]], "Darwin") && identical(R.version$arch, "aarch64")) {
  pinned <- function(fit) {
    draws <- c(1L, dim(fit$parametric)[2L])
    rows <- intersect(c("aux.1", "beta.1", "beta.3"), rownames(fit$parametric))
    c(fit$bart_train[c(1L, 40L, 80L, 120L), draws, ], fit$parametric[rows, draws, ])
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
                c(-0.0099119089955419515, 1.1435581672948718, 1.0300994004004473, 1.0300994004004478,
                  -0.0086267734943100693, 1.103639143973566, 0.49540003860758691, 0.77230718852869118,
                  0.92103775967520207, 0.26487097843868201, 0.61183517659656883, 0.95456510308122744,
                  -0.11618893616854754, -0.21498597319451859),
                "f:h")
  expect_pinned(unname(pinned(fit_pin("f + h", FALSE))),
                c(-0.30102091813993609, 0.8065064638698104, 0.3646338484164795, 0.36463384841647817,
                  -0.12576076126109204, 0.75779959967644439, 0.20161275452754912, 0.20161275452754801,
                  0.79266804954176084, -0.15367200175620149, -0.19516206880150169, 0.8192711190066776,
                  -0.0032793626082899484, -0.1483286369939501),
                "f + h")
  expect_pinned(unname(pinned(fit_pin("f + f:h", TRUE))),
                c(0.65930944381927248, 1.4071104790777818, 0.85757857722005171, 0.65930944381927281,
                  0.061064697657061795, 0.33915430949506198, 0.12332923049467159, 0.12332923049466971,
                  0.93908636554797198, 0.24788768860231136, 0.19019906067395018, 0.94310572280147664,
                  -0.12160507445108987, -0.14959060368387847),
                "f + f:h")
  expect_pinned(unname(pinned(fit_pin("f:z", FALSE))),
                c(-0.075444591723823839, 0.7151924647735256, 0.51277997890442806, 0.60205783912829214,
                  0.22189079211183507, 0.85794658356882625, 1.0450756365004505, 0.86607182511250413,
                  0.73857194661370151, 0.57232758531307848, 0.40662932399525259, 0.67386392996409117,
                  0.36573655616475004, 0.51338774529303666),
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
