# extract for trees

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(100, TRUE, TRUE, FALSE)
rm(generateFriedmanData)

df <- with(testData, data.frame(x, g.1, g.2, y, z))

# bart args are set correctly
output <- character()
messages <- character()
outputConnection <- textConnection("output", "w", local = TRUE)
messagesConnection <- textConnection("messages", "w", local = TRUE)
sink(outputConnection)
sink(messagesConnection, type = "message")

fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                 cores = 1, verbose = 2, chains = 1, warmup = 0, iter = 1,
                 bart_args = list(n.trees = 2, power = 2.5, base = 0.9, split.probs = c(X3 = 2, .default = 1)),
                 treatment = z)

sink(type = "message")
sink()

powerAndBaseLine <- grep("\tpower and base for tree prior:", output)
expect_true(length(powerAndBaseLine) > 0L)

powerAndBase <-
  as.numeric(strsplit(sub("^[^0-9]+([0-9.]+ [0-9.]+)$", "\\1", output[powerAndBaseLine]), " ")[[1L]])

expect_equal(powerAndBase[1L], 2.5)
expect_equal(powerAndBase[2L], 0.9)

splitProbsLine <- grep("\ttree split probabilities:", output)
expect_true(length(splitProbsLine) > 0L)
splitProbs <-
  as.numeric(strsplit(sub("^[^0-9]+((?:[0-9.]+, )*[0-9.]+)$", "\\1", output[splitProbsLine], perl = TRUE), ", ")[[1L]])
expect_equal(splitProbs, c(0.1, 0.1, 0.2, 0.1, 0.1))


# dbartsSpec's own arguments ride through bart_args ---------------------------

# The silence asserted below is of bart_args' own warnings. The model has
# random terms, so where lme4 is not installed the fit warns of that: that one
# warning is muffled, and no other.
fitWith <- function(bart_args) {
  set.seed(21)
  withCallingHandlers(
    stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
              cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
              bart_args = bart_args),
    warning = function(w)
      if (startsWith(conditionMessage(w), "lme4 is not installed")) invokeRestart("muffleWarning"))
}

# The priors themselves are reachable, and the k/power/base shorthands are
# exactly the leaf.prior/tree.prior they write into. dbarts's prior vocabulary
# is resolved by dbarts, so a prior has to be spelled inline in the stan4bart
# call - the same requirement 'chi' has always had.
set.seed(21)
fit.k <- stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
                   cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
                   bart_args = list(n.trees = 3, k = 3))
set.seed(21)
fit.node <- stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
                      cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
                      bart_args = list(n.trees = 3, leaf.prior = normal(k = 3)))
expect_equal(fit.k$bart_train, fit.node$bart_train)

set.seed(21)
fit.pb <- stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
                    cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
                    bart_args = list(n.trees = 3, power = 2.5, base = 0.9))
# the retired tree.prior reaches dbarts's kept formal, which warns once, in
# terms of bart_args, and uses the value
treePriorWarnings <- character()
set.seed(21)
fit.tree <- withCallingHandlers(
  stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
            cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
            bart_args = list(n.trees = 3, tree.prior = cgm(power = 2.5, base = 0.9))),
  warning = function(w) {
    if (grepl("'tree.prior' has left 'bart_args': ", conditionMessage(w), fixed = TRUE)) {
      treePriorWarnings <<- c(treePriorWarnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  })
expect_equal(length(treePriorWarnings), 1L)
expect_false(grepl("dbartsSpec", treePriorWarnings, fixed = TRUE))
expect_true(grepl("for DART) in bart_args;", treePriorWarnings, fixed = TRUE))
expect_equal(fit.pb$bart_train, fit.tree$bart_train)

# a shorthand and the prior it writes into cannot both be given
expect_error(
  stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
            cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
            bart_args = list(k = 3, leaf.prior = normal(k = 2))),
  "'leaf.prior' cannot be combined with 'k'", fixed = TRUE)
expect_error(
  stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
            cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
            bart_args = list(power = 2.5, tree.prior = cgm())),
  "'tree.prior' and 'power' both set the tree prior")

# the two generator options of 0.0-13 are named as removed, not left bare
expect_error(fitWith(list(n.trees = 3, rngKind = "default")),
             "bart_args has unrecognized name: 'rngKind'; 'rngKind' and 'rngNormalKind' were removed: every chain runs its own generator",
             fixed = TRUE)
expect_error(fitWith(list(n.trees = 3, rngNormalKind = "default")), "'rngNormalKind' were removed", fixed = TRUE)
expect_error(fitWith(list(n.trees = 3, nosuch = 1)), "^bart_args has unrecognized name: 'nosuch'$")

# model-level constraints reach dbarts, which is what validates them
expect_true(inherits(fitWith(list(n.trees = 3, monotone = c(X1 = 1))), "stan4bartFit"))
expect_error(fitWith(list(n.trees = 3, monotone = c(X1 = 1),
                          proposal.probs = c(birth_death = 0.6, swap = 0.1,
                                             change = 0.3, birth = 0.5))),
             "birth/death-only proposals")
expect_error(fitWith(list(n.trees = 3, monotone = c(nosuchvariable = 1))),
             "unrecognized variable name")
expect_error(fitWith(list(n.trees = 3, interactions = dbarts::dbartsForests$interactions(max.order = 0L))),
             "max.order")

# interactions/blocks written as a call inside bart_args resolve in the
# caller's own frame, so a local variable defined inside a user's wrapper
# function is found - the same as a caller's own 'fixed' above, but for the
# forest vocabulary rather than the prior one
fitWithLocalGroups <- function() {
  g <- c("X1", "X2")
  set.seed(21)
  stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
            cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
            bart_args = list(n.trees = 3, interactions = interactions(groups = g)))
}
expect_true(inherits(fitWithLocalGroups(), "stan4bartFit"))

# the residual model belongs to the parametric component, not the forest
for (reserved in c("sigma", "sigest", "resid.prior", "resid.dist", "variance"))
  expect_error(fitWith(structure(list(3, 1), names = c("n.trees", reserved))),
               paste0("cannot set '", reserved, "'"))

# the leaf prior's 0.9-x name is refused naming the 1.0-0 one
expect_error(fitWith(list(n.trees = 3, node.prior = quote(normal(2)))),
             "'node.prior' is now 'leaf.prior'")

# the response family is stan4bart's own argument, not a bart_args entry,
# whatever the value, the one the response implies included
for (fam in list("logistic", "gaussian", quote(gaussian())))
  expect_error(fitWith(list(n.trees = 3, family = fam)),
               "bart_args cannot set 'family'; use stan4bart's own 'family' argument",
               fixed = TRUE)

# a caller's own variable that happens to be named for a dbarts prior is only
# shadowed where the prior vocabulary is the only reading - in call position
fixed <- 3
set.seed(21)
fit.shadowed <- stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
                          cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
                          bart_args = list(n.trees = fixed))
set.seed(21)
fit.literal <- stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
                         cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
                         bart_args = list(n.trees = 3))
expect_equal(fit.shadowed$bart_train, fit.literal$bart_train)

# a wrapper that forwards its dots: bart_args is read where its caller wrote
# it, so a prior constructor in it resolves and a local of that caller is found,
# through one and two layers
wrapDots <- function(...)
  stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
            cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6, ...)
wrapTwice <- function(...) wrapDots(...)
fitForwarded <- function(w) {
  nt <- 3
  set.seed(21)
  w(bart_args = list(n.trees = nt, k = chi(2, Inf)))
}
set.seed(21)
fit.chi <- stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
                     cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
                     bart_args = list(n.trees = 3, k = chi(2, Inf)))
for (w in list(wrapDots, wrapTwice))
  expect_equal(fitForwarded(w)$bart_train, fit.chi$bart_train)

# a name stan4bart sets itself, or whose value could not apply, is refused by
# name with where it is set, rather than dropped; each text is pinned
s4bRefusals <- c(
  seed = "use stan4bart's own 'seed' argument",
  rngSeed = "use stan4bart's own 'seed' argument",
  n.samples = "use stan4bart's own 'iter' and 'warmup' arguments",
  n.burn = "use stan4bart's own 'warmup' argument",
  n.chains = "use stan4bart's own 'chains' argument",
  n.thin = "use stan4bart's own 'skip' argument",
  verbose = "use stan4bart's own 'verbose' argument",
  printEvery = "stan4bart prints its own progress; see its 'verbose' argument",
  printCutoffs = "stan4bart prints its own progress; see its 'verbose' argument",
  n.threads = "stan4bart runs each chain on one thread; 'cores' sets how many chains run at once",
  family = "use stan4bart's own 'family' argument",
  control = "stan4bart builds the BART control itself; give its settings as bart_args entries",
  data = "stan4bart builds the BART data from the formula and 'data'",
  active = "to leave rows out, give them weight 0 in 'weights' or drop them from 'data'",
  parentEnv = "stan4bart resolves the BART formula where it was called",
  updateState = "stan4bart keeps each sampler's state itself",
  keepTrainingFits = "stan4bart keeps each draw's fits; use store = \"trees\" to drop them from the fit, or keep_fits = FALSE to store no draws",
  keepFits = "stan4bart keeps each draw's fits; use store = \"trees\" to drop them from the fit, or keep_fits = FALSE to store no draws",
  categoricalExhaustiveCap = "only the grow-from-root scan reads it, and stan4bart never runs one",
  testFitParallelCutoff = "it routes a chain's test fit to threads beyond one per chain, and stan4bart runs no more threads than chains",
  sparseDensityThreshold = "it lays out a sparse design, and stan4bart builds dense ones")
for (nm in names(s4bRefusals))
  expect_error(fitWith(setNames(list(3L, 3L), c("n.trees", nm))),
               paste0("bart_args cannot set '", nm, "'; ", s4bRefusals[[nm]]),
               fixed = TRUE, info = nm)

# the settings that it has are given by name to a package that writes the call,
# every other name that it knows being refused
settings <- stan4bart:::bart_args_settings()
expect_true(all(c("n.trees", "k", "power", "base", "split.probs", "n.cuts", "keepTrees",
                  "leaf.prior", "monotone", "interactions", "blocks", "useQuantiles", "storage",
                  "proposal.probs", "treeShift") %in% settings))
for (nm in setdiff(stan4bart:::known_bart_args(),
                   c(settings, "...", "weights.type", "survival", "tree.prior")))
  expect_error(fitWith(setNames(list(3L, 3L), c("n.trees", nm))),
               paste0("bart_args cannot set '", nm, "'; "), fixed = TRUE, info = nm)
expect_identical(intersect(names(s4bRefusals), settings), character())

# the prediction cutoff applies, predictions spreading over threads, and reaches
# the sampler the fit predicts with
fit.cutoff <- fitWith(list(n.trees = 3, keepTrees = TRUE, predictParallelCutoff = 7L))
expect_identical(stan4bart:::getBartSampler(fit.cutoff)$control@predictParallelCutoff, 7L)

# a bart_args name matching no dbartsControl/dbartsSpec formal errors by name
# instead of being silently dropped
expect_error(fitWith(list(n.trees = 3, notAnArgument = 1)),
             "'notAnArgument'")

# n.cuts (a double, as arrives from ordinary R arithmetic) is written to the
# data object as whole counts, one per BART column; the default cannot pass
fit.nCuts <- fitWith(list(n.trees = 3, n.cuts = 20, keepTrees = TRUE))
expect_inherits(fit.nCuts, "stan4bartFit")
data.nCuts <- stan4bart:::rebuild_bart_data(fit.nCuts)
expect_equal(data.nCuts@n.cuts, rep(20L, 3L))
expect_true(validObject(fit.nCuts$state.bart$control))
fit.nCutsDouble <- fitWith(list(n.trees = 3, n.cuts = 100, keepTrees = TRUE))
expect_equal(stan4bart:::rebuild_bart_data(fit.nCutsDouble)@n.cuts, rep(100L, 3L))

# a named vector gives its elements as a list would, under store = "trees" too,
# which adds keepTrees to it
expect_identical(fitWith(c(n.trees = 3, n.cuts = 20))$bart_train,
                 fitWith(list(n.trees = 3, n.cuts = 20))$bart_train)
set.seed(21)
fit.vecTrees <- stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df, cores = 1, verbose = -1L,
                          chains = 1, warmup = 3, iter = 6, store = "trees",
                          bart_args = c(n.trees = 3, n.cuts = 20))
expect_identical(stan4bart:::rebuild_bart_data(fit.vecTrees)@n.cuts, rep(20L, 3L))

# a 20-cut fit is not the default fit under one seed
fit.defaultCuts <- fitWith(list(n.trees = 3))
expect_false(identical(fit.nCuts$bart_train, fit.defaultCuts$bart_train))

# the quantile rule is the data object's, and the tree count the model's: neither
# goes through the control, where it would draw a deprecation warning
fit.quantiles <- fitWith(list(n.trees = 3, useQuantiles = TRUE, keepTrees = TRUE))
expect_true(stan4bart:::rebuild_bart_data(fit.quantiles)@useQuantiles)
expect_identical(fit.quantiles$state.bart$control@n.trees, 3L)
for (bad in list(NA, "yes", c(TRUE, FALSE)))
  expect_error(fitWith(list(n.trees = 3, useQuantiles = bad)), "'useQuantiles'")

# a bad count is refused naming n.cuts
for (bad in list(0, -5, 2.5, 1e10, NA, NA_real_, "20", c(1, 2), Inf))
  expect_error(fitWith(list(n.trees = 3, n.cuts = bad)), "'n.cuts'")

# counts with names go by name, as in dbarts::bart(); a term's name is that of each of its
# columns, and the .default is the rest's
cutsOf <- function(formula, n.cuts) {
  set.seed(21)
  fit <- stan4bart(formula, df, cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
                   bart_args = list(n.trees = 3, n.cuts = n.cuts, keepTrees = TRUE))
  list(cuts = stan4bart:::rebuild_bart_data(fit)@n.cuts, draws = fit$bart_train)
}
trees123 <- y ~ bart(X1 + X2 + X3) + X4 + (1 | g.1)
expect_identical(cutsOf(trees123, c(X3 = 9, X1 = 2, X2 = 5)), cutsOf(trees123, c(2, 5, 9)))
expect_identical(cutsOf(trees123, c(X2 = 5, .default = 30))$cuts, c(30L, 5L, 30L))
expect_identical(cutsOf(y ~ bart(poly(X1, 2) + X2) + X4, c(`poly(X1, 2)` = 5, .default = 30))$cuts,
                 c(5L, 5L, 30L))
for (case in list(
    list(c(X9 = 5, .default = 30), "cannot assign 'n.cuts': unrecognized variable name 'X9'"),
    list(c(X1 = 5), "cannot assign 'n.cuts': missing values for columns 'X2', 'X3'"),
    list(c(X1 = 5, 6, 7), "'n.cuts' names some values and not others"),
    list(c(X1 = 0, .default = 30), "'n.cuts' must contain only positive integers"),
    list(c(X1 = NA, .default = 30), "'n.cuts' must contain only positive integers"),
    list(c(X1 = 1e10, .default = 30), "'n.cuts' must contain only positive integers"),
    list(c(X1 = 2.5, .default = 30), "'n.cuts' must contain only positive integers")))
  expect_error(fitWith(list(n.trees = 3, n.cuts = case[[1L]])), case[[2L]], fixed = TRUE)

# a NULL is read by dbarts: no split.probs is the default, and no power is refused
expect_identical(fitWith(list(n.trees = 3, split.probs = NULL))$bart_train,
                 fitWith(list(n.trees = 3))$bart_train)
expect_error(fitWith(list(n.trees = 3, power = NULL)),
             "'power' cannot be NULL; leave it out for the default", fixed = TRUE)

# a prior in bart_args is read where the call wrote it: stan4bart()'s own variables
# (chains, iter, seed) do not stand for a user's, and the prior forms dbarts() reads
# keep working
s4prior <- function(written, env = parent.frame()) {
  set.seed(21)
  eval(bquote(stan4bart(y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1), df,
                        cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
                        bart_args = .(written))), env)
}
literalK <- s4prior(quote(list(n.trees = 3, leaf.prior = normal(k = 2))))$bart_train
chains <- 2
expect_equal(s4prior(quote(list(n.trees = 3, leaf.prior = normal(k = chains))))$bart_train, literalK)
rm(chains)
localK <- function() { iter <- 2; s4prior(quote(list(n.trees = 3, leaf.prior = normal(k = iter))))$bart_train }
expect_equal(localK(), literalK)
expect_inherits(s4prior(quote(list(n.trees = 3, leaf.prior = normal(k = chi)))), "stan4bartFit")
expect_equal(s4prior(quote(list(n.trees = 3, split.probs = dart(rho = num.vars - 1))))$bart_train,
             s4prior(quote(list(n.trees = 3, split.probs = dart(rho = 2))))$bart_train)

# settings for the trees written inside bart() in the formula are refused
# before anything is evaluated, naming bart_args
for (f in list(y ~ X4 + bart(X1, k = 2) + (1 | g.1), y ~ X4 + bart(X1, X2) + (1 | g.1),
               y ~ X4 + bart(k = 2) + (1 | g.1), y ~ X4 + bart() + (1 | g.1),
               y ~ X4 + bart(X1 + X2, n.trees = 2) + (1 | g.1), "y ~ bart(X1, k = 2) + X4")) {
  expect_error(stan4bart(f, df, iter = 0L), "'bart_args'", info = deparse(f))
}

# a package that writes the call can make bart_args from the forest's predictors:
# those of the rows kept, a column for each factor and each column of a matrix
local({
  d <- transform(df[c("X1", "X2", "X4", "y", "g.1")], f = factor(rep_len(c("a", "b", "c"), nrow(df))))
  d$f[5L] <- "c"
  d$X4[1:3] <- NA
  levels(d$f) <- c("a", "b", "c", "unused")
  seen <- NULL
  value <- 3
  fit_with <- function(bart_args, ...) {
    set.seed(21)
    stan4bart(y ~ bart(poly(X1, 2) + log(X2 + 1) + f) + X4, d, cores = 1, verbose = -1L, chains = 1,
              warmup = 3, iter = 6, bart_args = bart_args, ...)
  }
  made <- fit_with(stan4bart:::bart_args_from_predictors(function(x) {
    seen <<- x
    list(n.trees = 3, k = quote(chi(1.25, Inf)), n.cuts = seq_len(ncol(x)) + 4,
         split.probs = c(f = value, .default = 1))
  }))
  expect_identical(colnames(seen), c("poly(X1, 2).1", "poly(X1, 2).2", "log(X2 + 1)", "f"))
  expect_identical(nrow(seen), nrow(d) - 3L)
  expect_identical(seen, made$bartData@x)
  by_hand <- fit_with(list(n.trees = 3, k = quote(chi(1.25, Inf)), n.cuts = 5:8,
                           split.probs = c(f = 3, .default = 1)))
  expect_identical(made$bart_train, by_hand$bart_train)
  expect_identical(made$k, by_hand$k)
  # the call has the settings, not the function
  given <- made$call$bart_args
  expect_identical(names(given), c("", "n.trees", "k", "n.cuts", "split.probs"))
  expect_identical(given$k, quote(chi(1.25, Inf)))
  expect_equal(given$split.probs, c(f = 3, .default = 1))
  # an entry is checked as any other
  expect_error(fit_with(stan4bart:::bart_args_from_predictors(function(x) list(n.tree = 3))),
               "bart_args has unrecognized name: 'n.tree'", fixed = TRUE)
})
