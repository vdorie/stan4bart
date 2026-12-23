# Every call stan4bart makes on a dbarts sampler returns a status, and one that
# failed reaches the user as an error. An interrupted run and a failure in the
# sweep hook or the draw callback are in test-24, test-35 and test-36.

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)
testData <- generateFriedmanData(60, TRUE, TRUE, FALSE)
rm(generateFriedmanData)
df <- with(testData, data.frame(x, g.1, g.2, y, z))
rm(testData)

fit <- function(...)
  stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 | g.2), df, verbose = -1L, chains = 2L,
            cores = 1L, warmup = 3L, iter = 6L, seed = 3L, bart_args = list(n.trees = 5L), ...)

# a run a sweep hook stopped is a success by its sign, and its draws are not
# the fit's: it is an error
old <- options(stan4bart.stop_chain = 2L)
expect_error(fit(), "the BART run stopped early")
options(old)

# the creation's own calls, on the arguments a fit hands them
captured <- NULL
invisible(suppressMessages(trace("stan4bart_fit_chains", where = asNamespace("stan4bart"),
                                 print = FALSE,
                                 tracer = function() captured <<- as.list(parent.frame()))))
invisible(fit())
invisible(suppressMessages(untrace("stan4bart_fit_chains", where = asNamespace("stan4bart"))))
create <- function(bart = new("dbartsSampler", captured$control.bart, captured$model.bart,
                                  captured$data.bart),
                   control.common = captured$control.common) {
  control.stan <- captured$control.stan
  control.stan$seed <- 1L
  .Call(stan4bart:::C_stan4bart_create, bart$getPointer(), captured$control.bart,
        captured$data.stan, control.stan, control.common)
}
# PRECONDITION: as captured, creation succeeds
expect_true(typeof(create()) == "externalptr")

common <- captured$control.common
common$bart_offset_init <- rep(NaN, nrow(df))
expect_error(create(control.common = common), "dbarts_sampler_setOffset")

# a probit sampler has no residual standard deviation to set
probit <- dbarts::dbarts(z ~ X1 + X2 + X3, df, family = "probit", n.trees = 5L,
                         control = captured$control.bart)
expect_error(create(probit), "dbarts_sampler_setSigma")

# a multinomial sampler takes no sweep hook
multinomial <- dbarts::dbarts(as.matrix(df[c("X1", "X2")]),
                              factor(rep_len(1:3, nrow(df))), family = "multinomial",
                              n.trees = 3L,
                              control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L,
                                                              updateState = FALSE))
expect_error(.Call(stan4bart:::C_stan4bart_level_move_supported, multinomial$getPointer()),
             "takes no sweep hook")

# predictions and tree printing on a sampler with stored trees
stored <- dbarts::dbarts(y ~ X1 + X2, df,
                         n.trees = 3L,
                         control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L,
                                                         keepTrees = TRUE, updateState = FALSE))
invisible(stored$run(0L, 2L))
x.test <- cbind(c(0.5, NA), c(0.5, 0.5))
expect_error(.Call(stan4bart:::C_stan4bart_predictBART, stored$getPointer(), x.test, 1L),
             "dbarts_sampler_predict")
expect_error(.Call(stan4bart:::C_stan4bart_printTrees, stored$getPointer(), NULL, NULL, 100L),
             "dbarts_sampler_printTrees")

rm(captured, create, common, probit, multinomial, stored, x.test, fit, df, old)
