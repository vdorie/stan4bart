# An interrupt during a fit, and the slow-count warning of a monotone BART
# component. dbarts' run polls for R's interrupt and raises it as R's interrupt
# condition once every chain has stopped; the draws land in R storage and
# everything the chains touch is the fit's, so nothing is stranded and a later
# fit is unaffected. The interrupt is injected through dbarts' internal count
# hooks, which report an interrupt on the Nth poll without touching R's signal
# state. They are an internal entry, so this file skips when the installed
# dbarts' entry takes another number of arguments than the one it was written
# against.

hooks <- tryCatch(
  get("C_dbarts_bartcore_setMonotoneCountHooks", asNamespace("dbarts")),
  error = function(e) NULL
)
if (is.null(hooks) || !identical(hooks$numParameters, 3L)) {
  exit_file("dbarts' count hooks are not the ones this file drives")
}
# returns the slow-count threshold it replaced, so a caller can put it back
countHooks <- function(slowSeconds = NA_real_, interruptAfterPolls = NA_integer_) {
  invisible(.Call(hooks, as.double(slowSeconds), FALSE,
                  as.integer(interruptAfterPolls)))
}

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)
testData <- generateFriedmanData(100, TRUE, TRUE, FALSE)
rm(generateFriedmanData)
df <- with(testData, data.frame(x, g.1, g.2, y, z))

fitOnce <- function(..., chains = 1, cores = 1) {
  stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
            cores = cores, verbose = -1, chains = chains, warmup = 10, iter = 20, seed = 2,
            ...)
}

# A run polls at its entry and then every 100 ms, and a run on one thread at
# every sweep as well, so with one iteration a run (stan4bart.chunk) the fifth
# poll falls inside the warmup however fast the fit is: one at the creation's
# draw, then at least one a run. On two threads the polls are the main
# thread's while the workers run the chains. The hook is process-wide, so it
# is disarmed whatever the fit did.
for (threads in 1:2) {
  before <- fitOnce(chains = threads, cores = threads)
  interrupted <- local({
    old <- options(stan4bart.chunk = 1L)
    on.exit({
      options(old)
      countHooks(interruptAfterPolls = 0L)
    })
    countHooks(interruptAfterPolls = 5L)
    tryCatch(fitOnce(chains = threads, cores = threads), interrupt = function(cond) class(cond),
             error = conditionMessage)
  })
  expect_equal(interrupted, c("interrupt", "condition"))

  # a fresh fit afterwards is the fit it would have been
  after <- fitOnce(chains = threads, cores = threads)
  expect_equal(after$bart_train, before$bart_train)
  expect_equal(after$parametric, before$parametric)
}

# the probe for the level move runs one sweep of its own: an interrupt inside it
# is an interrupt, and the sampler answers the probe afterwards
local({
  sampler <- dbarts::dbarts(y ~ X1 + X2, df,
                            control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L,
                                                            updateState = FALSE))
  probe <- function()
    .Call(stan4bart:::C_stan4bart_level_move_supported, sampler$getPointer())
  on.exit(countHooks(interruptAfterPolls = 0L))
  countHooks(interruptAfterPolls = 1L)
  expect_equal(tryCatch(probe(), interrupt = function(cond) class(cond), error = conditionMessage),
               c("interrupt", "condition"))
  countHooks(interruptAfterPolls = 0L)
  expect_true(probe())
})

# a monotone component whose leaf-order counts are slow warns once per fit:
# warmup, sampling and every chain run on one sampler, and dbarts warns once
# per sampler
slowWarnings <- local({
  previous <- countHooks(slowSeconds = -1)
  on.exit(countHooks(slowSeconds = previous))
  count <- 0L
  withCallingHandlers(
    fitOnce(chains = 2, cores = 2, bart_args = list(
      n.trees = 4,
      monotone = dbarts:::monotone(c(X1 = "increasing"), prior = "leaf"))),
    warning = function(w) {
      if (inherits(w, "dbartsSlowCountWarning")) count <<- count + 1L
      invokeRestart("muffleWarning")
    })
  count
})
expect_equal(slowWarnings, 1L)
