# stan4bart continuous response

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(100, TRUE, TRUE, FALSE)
rm(generateFriedmanData)

df <- with(testData, data.frame(x, g.1, g.2, y, z))
rm(testData)

# stan4bart with global seed and one thread is reproducible
set.seed(12345L)
fit1 <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                  df,
                  verbose = -1L, warmup = 7, iter = 13,
                  bart_args = list(n.trees = 11),
                  chains = 2, cores = 1)


fit2 <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                  df,
                  verbose = -1L, warmup = 7, iter = 13,
                  bart_args = list(n.trees = 11),
                  seed = 12345L,
                  chains = 2, cores = 1)
expect_equal(fit1$bart_train, fit2$bart_train)

# seed = NULL is no seed, as NA is, so set.seed() before the call reproduces it
set.seed(12345L)
fit5 <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                  df,
                  verbose = -1L, warmup = 7, iter = 13,
                  bart_args = list(n.trees = 11),
                  seed = NULL,
                  chains = 2, cores = 1)
expect_identical(fit5$bart_train, fit2$bart_train)
expect_identical(fit5$parametric, fit2$parametric)

# stan4bart with fixed seed is reproducible
fit1 <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                  df,
                  verbose = -1L, warmup = 7, iter = 13,
                  bart_args = list(n.trees = 11),
                  seed = 12345L,
                  chains = 2, cores = 1)

fit2 <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                  df,
                  verbose = -1L, warmup = 7, iter = 13,
                  bart_args = list(n.trees = 11),
                  seed = 12345L,
                  chains = 2, cores = 1)

expect_equal(fit1$bart_train, fit2$bart_train)

fit3 <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                  df,
                  verbose = -1L, warmup = 7, iter = 13,
                  bart_args = list(n.trees = 11),
                  seed = 12345L,
                  chains = 2, cores = 2)
fit4 <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                  df,
                  verbose = -1L, warmup = 7, iter = 13,
                  bart_args = list(n.trees = 11),
                  seed = 12345L,
                  chains = 2, cores = 2)


expect_equal(fit3$bart_train, fit4$bart_train)

# the draws do not depend on the thread count
expect_identical(fit3$bart_train, fit1$bart_train)

# skip's parametric element takes that many transitions per sweep during
# sampling, so it moves the draws; warmup keeps one transition per sweep at any
# skip, so the frozen tuning is untouched.
fitSkip1 <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                      df,
                      verbose = -1L, warmup = 7, iter = 13,
                      bart_args = list(n.trees = 11),
                      seed = 12345L, skip = c(bart = 1L, parametric = 1L),
                      chains = 2, cores = 1)
fitSkip3 <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                      df,
                      verbose = -1L, warmup = 7, iter = 13,
                      bart_args = list(n.trees = 11),
                      seed = 12345L, skip = c(bart = 1L, parametric = 3L),
                      chains = 2, cores = 1)

expect_equal(fitSkip1$bart_train, fit1$bart_train)
expect_true(any(fitSkip3$bart_train != fitSkip1$bart_train))
expect_equal(fitSkip3$adaptation$step_size, fitSkip1$adaptation$step_size)

# The ridge move is switched through an unexported option, for measurement.
with_ridge_move <- function(value, expr) {
  op <- options(stan4bart.ridge_move = value)
  on.exit(options(op))
  expr
}

# The random-effect scale's ridge move is on by default and draws that scale
# along a curve the likelihood does not see, so switching it off moves the
# draws of a model that has a random-effect block and nothing else changes.
fitMoveOff <- with_ridge_move(FALSE,
  stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
    df,
    verbose = -1L, warmup = 7, iter = 13,
    bart_args = list(n.trees = 11),
    seed = 12345L,
    chains = 2, cores = 1))
fitMoveOn <- with_ridge_move(TRUE,
  stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
    df,
    verbose = -1L, warmup = 7, iter = 13,
    bart_args = list(n.trees = 11),
    seed = 12345L,
    chains = 2, cores = 1))
expect_equal(fitMoveOn$bart_train, fit1$bart_train)
expect_true(any(fitMoveOff$bart_train != fitMoveOn$bart_train))
# Warmup takes no ridge move, so the frozen tuning is the same either way.
expect_equal(fitMoveOff$adaptation$step_size, fitMoveOn$adaptation$step_size)

# With no random-effect block there is no curve to move along, so the switch is
# a no-op rather than a draw-mover.
fitNoReOff <- with_ridge_move(FALSE,
  stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z,
    df,
    verbose = -1L, warmup = 7, iter = 13,
    bart_args = list(n.trees = 11),
    seed = 12345L,
    chains = 2, cores = 1))
fitNoReOn <- with_ridge_move(TRUE,
  stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z,
    df,
    verbose = -1L, warmup = 7, iter = 13,
    bart_args = list(n.trees = 11),
    seed = 12345L,
    chains = 2, cores = 1))
expect_equal(fitNoReOff$bart_train, fitNoReOn$bart_train)

expect_error(
  with_ridge_move("yes",
    stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 | g.2), df,
              verbose = -1L, warmup = 7, iter = 13,
              bart_args = list(n.trees = 11), seed = 12345L,
              chains = 1, cores = 1)),
  "'stan4bart.ridge_move' must be TRUE or FALSE")

# seed = NULL is the default; NA reads as NULL with one warning naming NULL and
# the release that removes it
small_fit <- function(...)
  stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
            df, verbose = -1L, warmup = 7, iter = 13,
            bart_range = "response", bart_args = list(n.trees = 11), chains = 2, cores = 1, ...)
expect_null(formals(stan4bart)$seed)
expect_silent(fitDefault <- small_fit())
expect_silent(fitNull <- small_fit(seed = NULL))
warned <- stan4bart:::seed_na_warned
rm(list = ls(warned), envir = warned)
set.seed(12345L)
msgs <- character()
fitNA <- withCallingHandlers(
  small_fit(seed = NA_integer_),
  warning = function(w) {
    msgs <<- c(msgs, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
expect_equal(length(msgs), 1L)
expect_true(grepl("'seed = NA' is now 'seed = NULL'", msgs, fixed = TRUE))
expect_true(grepl("removed in stan4bart 0.0-15", msgs, fixed = TRUE))
# fits as NULL: set.seed() before the call reproduces the NULL fit
set.seed(12345L)
fitNull <- small_fit(seed = NULL)
expect_identical(fitNA$bart_train, fitNull$bart_train)
# the warning is once per session
expect_silent(small_fit(seed = NA_integer_))

# NaN is neither a number nor NULL
expect_error(small_fit(seed = NaN), "'seed' must be a number or NULL on 'stan4bart'; NaN is neither", fixed = TRUE)
