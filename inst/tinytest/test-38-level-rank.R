# A fixed-effect formula without an intercept that holds a factor is fit as if
# it had one, the intercept column then dropped: the BART component carries the
# overall level, so the centered indicators of every level would lose a rank.
#   (1) '0 + f' and 'f' give the same fit under QR = FALSE and QR = TRUE and
#       under the user's contrasts, and report the same coefficients;
#   (2) the message comes once;
#   (3) '0 + f + h', '0 + x + f', '- 1' and '0 + f:x' follow the same rule;
#   (4) a formula with no intercept and no factor is unchanged.

set.seed(38)
n <- 120L
df <- data.frame(g = factor(sample(6L, n, TRUE)),
                 f = factor(sample(c("a", "b", "c"), n, TRUE)),
                 h = factor(sample(c("u", "v"), n, TRUE)),
                 x = rnorm(n), x1 = runif(n), x2 = runif(n))
df$y <- with(df, sin(3 * x1) + x2 + 0.5 * x + rnorm(6L)[g] + rnorm(n, sd = 0.3))

# A formula with no intercept and no factor is left alone by this rule. Its
# draws are pinned, as the first fit of a process (which is why this block comes
# first), and checked where draws are exactly reproducible (dbarts' reference
# build, arm64 macOS), as test-reproducibility.R does, to its relative tolerance
# of 1e-12: another machine with that build and toolchain can differ in the last
# bits. CI's reference-build step (check-standard.yaml) runs this file and
# finds the pins by the "largest relative difference" in their 'info', so keep
# those words. bart_range = "lm" keeps lme4's estimates, whose last digits
# differ between builds of lme4, out of the fit's start.
if (at_home() && identical(dbarts:::buildInfo()$mode, "reference") &&
    identical(Sys.info()[["sysname"]], "Darwin") && identical(R.version$arch, "aarch64")) {
  pinned <- function(fit) {
    draws <- c(1L, dim(fit$parametric)[2L])
    rows <- intersect(c("aux.1", "beta.1"), rownames(fit$parametric))
    c(fit$bart_train[c(1L, 25L, 50L, 75L, 100L), draws, ], fit$parametric[rows, draws, ])
  }
  # A failure names how far the pin moved, which tells a last-bit difference
  # between machines from a change in the draws.
  expect_pinned <- function(values, reference, name) {
    moved <- if (length(values) == length(reference))
      max(abs(values - reference) / abs(reference)) else NA_real_
    expect_equal(values, reference, tolerance = 1e-12,
                 info = sprintf("%s: largest relative difference %.3g", name, moved))
  }
  fit <- stan4bart(y ~ bart(x1 + x2) + (1 | g) + 0 + x, df, verbose = -1L, chains = 1L, cores = 1L,
                   warmup = 10L, iter = 20L, seed = 3L, bart_args = list(n.trees = 5L), bart_range = "lm")
  expect_pinned(unname(pinned(fit)),
                c(0.33968303441768621, 0.27247092825034114, 0.81645133120961988,
                  0.38332437109187267, 0.86009266788380523, 0.81834074744841001,
                  0.36952212066721141, 1.2043708968868145, 0.36952212066721712,
                  0.75555227010562021, 1.4506608388956679, 0.6868941112174124,
                  0.79099761603585927, 0.54546151487219285),
                "0 + x")
}

fit_with <- function(fixed, keep = FALSE, ...) {
  stan4bart(as.formula(paste("y ~ bart(x1 + x2) + (1 | g) +", fixed)), df, verbose = -1L,
            chains = 1L, cores = 1L, warmup = 20L, iter = 40L, seed = 1L,
            bart_args = list(n.trees = 5L, keepTrees = keep), ...)
}
reset_session <- function() assign("level_in_bart", NULL, envir = stan4bart:::.message_env)
messages_of <- function(expr) {
  msgs <- character()
  value <- withCallingHandlers(expr, message = function(m) {
    msgs <<- c(msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(value = value, messages = msgs)
}
names_of <- function(fit) colnames(fit$X)

if (at_home()) local({
  for (qr in c(FALSE, TRUE)) {
    reset_session()
    a <- messages_of(fit_with("0 + f", QR = qr))
    b <- messages_of(fit_with("f", QR = qr))
    expect_identical(names_of(a$value), c("fb", "fc"))
    expect_equal(extract(a$value, "fixef"), extract(b$value, "fixef"), tolerance = 0)
    expect_equal(extract(a$value, "indiv.bart"), extract(b$value, "indiv.bart"), tolerance = 0)
    expect_equal(extract(a$value, "ranef"), extract(b$value, "ranef"), tolerance = 0)
    expect_equal(sum(grepl("overall level", a$messages)), 1L)
    expect_equal(length(b$messages), 0L)
  }

  # the user's contrasts
  op <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(op))
  reset_session()
  for (qr in c(FALSE, TRUE)) {
    a <- suppressMessages(fit_with("0 + f", QR = qr))
    b <- fit_with("f", QR = qr)
    expect_identical(names_of(a), c("f1", "f2"))
    expect_equal(extract(a, "fixef"), extract(b, "fixef"), tolerance = 0)
    expect_equal(extract(a, "indiv.bart"), extract(b, "indiv.bart"), tolerance = 0)
  }
  options(op)

  # the message comes once a session, then again after a reset
  reset_session()
  expect_equal(sum(grepl("overall level", messages_of(fit_with("0 + f"))$messages)), 1L)
  expect_equal(length(messages_of(fit_with("0 + f"))$messages), 0L)
  reset_session()
  expect_equal(sum(grepl("'0 + f' is fit as 'f'", messages_of(fit_with("0 + f"))$messages,
                         fixed = TRUE)), 1L)

  # other formulas of the same kind
  suppressMessages({
    a <- fit_with("0 + f + h"); b <- fit_with("f + h")
    expect_identical(names_of(a), c("fb", "fc", "hv"))
    expect_equal(extract(a, "fixef"), extract(b, "fixef"), tolerance = 0)
    a <- fit_with("0 + x + f"); b <- fit_with("x + f")
    expect_identical(names_of(a), c("x", "fb", "fc"))
    expect_equal(extract(a, "fixef"), extract(b, "fixef"), tolerance = 0)
    a <- fit_with("f - 1"); b <- fit_with("f")
    expect_identical(names_of(a), c("fb", "fc"))
    expect_equal(extract(a, "fixef"), extract(b, "fixef"), tolerance = 0)
    a <- fit_with("0 + f:x")
    expect_equal(length(names_of(a)), 3L)
  })

  # no intercept and no factor: the base's design, with no message
  reset_session()
  m <- messages_of(fit_with("0 + x"))
  expect_identical(names_of(m$value), "x")
  expect_equal(length(m$messages), 0L)
  fit <- m$value
  expect_equal(fit$X[, "x"], df$x, check.attributes = FALSE)

  # no intercept with a dot: the dot's factor is coded as 'f' is
  suppressMessages({
    d2 <- df[c("y", "g", "f", "x", "x1", "x2")]
    fit_dot <- function(fixed) {
      stan4bart(as.formula(paste("y ~ bart(x1 + x2) + (1 | g) +", fixed)), d2, verbose = -1L,
                chains = 1L, cores = 1L, warmup = 20L, iter = 40L, seed = 1L,
                bart_args = list(n.trees = 5L))
    }
    a <- fit_dot("0 + . - x1 - x2 - g"); b <- fit_dot("f + x")
    expect_identical(names_of(a), c("fb", "fc", "x"))
    expect_equal(extract(a, "fixef"), extract(b, "fixef"), tolerance = 0)
    expect_equal(extract(a, "indiv.bart"), extract(b, "indiv.bart"), tolerance = 0)
  })

  # the user's contrasts reach the design built for new rows and for the rows
  # a fit excluded: '0 + f + x' under contr.sum predicts and fits as 'f + x'
  local({
    op <- options(contrasts = c("contr.sum", "contr.poly"))
    on.exit(options(op))
    a <- suppressMessages(fit_with("0 + f + x", keep = TRUE))
    b <- fit_with("f + x", keep = TRUE)
    options(op)
    expect_identical(names_of(a), c("f1", "f2", "x"))
    expect_equal(predict(a, df[1:10, ], type = "ev"), predict(b, df[1:10, ], type = "ev"),
                 tolerance = 0)

    dn <- df
    dn$x[c(3L, 8L)] <- NA
    fit_na <- function(fixed)
      stan4bart(as.formula(paste("y ~ bart(x1 + x2) + (1 | g) +", fixed)), dn, verbose = -1L,
                chains = 1L, cores = 1L, warmup = 20L, iter = 40L, seed = 1L,
                na.action = na.exclude, bart_args = list(n.trees = 5L))
    options(contrasts = c("contr.sum", "contr.poly"))
    a <- suppressMessages(fit_na("0 + f + x"))
    b <- fit_na("f + x")
    options(op)
    expect_equal(fitted(a), fitted(b), tolerance = 0)
  })

  # a fixed part of just 0 has no columns to code: no message, no columns
  reset_session()
  m <- messages_of(stan4bart(y ~ bart(x1 + x2) + (1 | g) + 0, df, verbose = -1L, chains = 1L,
                             cores = 1L, warmup = 20L, iter = 40L, seed = 1L,
                             bart_args = list(n.trees = 5L)))
  expect_equal(length(m$messages), 0L)
  expect_equal(dim(m$value$X), c(n, 0L))

  # predict with new rows uses the same design
  suppressMessages({
    a <- fit_with("0 + f", keep = TRUE)
    reset_session()
    p <- messages_of(predict(a, df[1:10, ], type = "ev"))
    expect_equal(dim(p$value), c(10L, 20L))
    expect_equal(length(p$messages), 0L)
  })
})

