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

  # predict with new rows uses the same design
  suppressMessages({
    a <- fit_with("0 + f", keep = TRUE)
    expect_equal(dim(predict(a, df[1:10, ], type = "ev")), c(10L, 20L))
  })
})
