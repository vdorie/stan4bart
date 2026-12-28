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
# those words. bart_range = "lm" keeps lme4's estimates, whose last digits
# differ between builds of lme4, out of the fits' start.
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
              bart_args = list(n.trees = 5L), bart_range = "lm")
  fit <- suppressMessages(fit_pin("f:h", FALSE))
  expect_identical(colnames(fit$X), c("fa:hu", "fb:hu", "fc:hu", "fa:hv", "fb:hv"))
  expect_pinned(unname(pinned(fit)),
                c(-0.4992998742104266, 1.4240263821609838, 0.70751826542329121,
                  1.1420772962186432, -0.64444154129816311, 0.49490836308845704,
                  0.24587997397018224, 0.78158783483472716, 0.977899199498108,
                  0.043501517006302615, 0.0056832577613265874, 0.9794538178578327,
                  -0.16071511951115339, -0.0092993638739406678),
                "f:h")
  expect_pinned(unname(pinned(fit_pin("f + h", FALSE))),
                c(-0.58051730490224607, 0.79195176518476129, 0.57826078540087644,
                  0.57826078540088055, 0.18786733952004397, 0.84063200973518681,
                  0.38361474881900914, 0.38361474881901325, 0.79701146594088257,
                  -0.35829087833867207, -0.18112338339113013, 0.82202384151929098,
                  -0.14045971786717201, -0.2021254195180367),
                "f + h")
  expect_pinned(unname(pinned(fit_pin("f + f:h", TRUE))),
                c(-0.21535629028444403, 1.5028678447211077, 1.6094941084018164,
                  0.94904768320433153, -0.62108891601344751, 0.93133654549558831,
                  0.29370002807017082, 0.73945916548314983, 0.95001381712351474,
                  -1.1075821617956951, -1.1413746790928661, 0.94582646222805278,
                  0.42334919319910014, 0.12485701206588586),
                "f + f:h")
  expect_pinned(unname(pinned(fit_pin("f:z", FALSE))),
                c(0.56050222851538822, 0.8789764016813072, 1.1234173685199214,
                  1.1234173685199234, -0.24476757411819466, 0.25537825272176551,
                  -0.034573783874999875, -0.034573783874997793, 0.74503324350715394,
                  0.58176155538787988, 0.16113039698322545, 0.70337732653143725,
                  0.4435092901138567, 0.37701408245059898),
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
