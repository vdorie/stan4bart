## Multivariate BART by composition (seemingly-unrelated regressions, SUR).
##
## Jointly models q continuous outcomes that share a predictor set but have
## correlated residuals,
##
##     Y_ik = f_k(x_i) + e_ik,   e_i = (e_i1, ..., e_iq) ~ N_q(0, Sigma).
##
## Each mean surface f_k is an independent dbarts sum-of-trees forest; the
## forests are coupled ONLY across equations, through the residual covariance
## Sigma.  Conditional on the other equations' current residuals, updating one
## forest is an ordinary univariate BART step: the outcome is Gaussian with a
## per-observation offset (the conditional mean) and a scalar conditional
## variance,
##
##     Y_ik | . ~ N( f_k(x_i) + m_ik, v_k ),
##       m_ik = Sigma_{k,-k} Sigma_{-k,-k}^{-1} e_{i,-k},
##       v_k  = Sigma_kk - Sigma_{k,-k} Sigma_{-k,-k}^{-1} Sigma_{-k,k}.
##
## m and v are injected into the k-th sampler through dbarts's setOffset() and
## setSigma() verbs; each sampler is created with family = gaussian(sigma =
## fixed()) so the engine never draws its own nugget -- Sigma owns ALL
## covariance and is drawn each sweep from its conditional under its prior,
## Huang and Wand's or an inverse-Wishart (mvbart_draw_covariance).  The whole
## routine is built on
## dbarts's public R interface; it adds no compiled code.
##
## This is a PURE-SUR sampler: it has no random-effect / multilevel component.
## Coupling it with stan4bart's WALNUTS multilevel machinery (SUR x ranef, i.e. a
## multivariate mixed model) is a documented future extension and is NOT built
## here.
##
## Load-bearing dbarts facts this relies on (validated against a conjugate SUR
## oracle):
##   * family = gaussian(sigma = fixed(v)) reads v as a VARIANCE; setSigma(s)
##     takes s as a STANDARD DEVIATION, and overrides the fixed() creation
##     value every sweep.
##   * setOffset(m) injects the per-observation conditional mean; the run() train
##     fit INCLUDES that offset, so the forest is recovered as f_k = train - m
##     and the structural residual as e_k = Y_k - f_k.
##   * offset.test = 0 at creation pins the test slot to the pure forest
##     f_k(x*), so a per-sweep train offset never leaks into test predictions.
##   * The response Y_k is fixed (only the offset moves), so the creation-time
##     [-0.5, 0.5] rescale anchor stays put; setResponse()/updateScale are never
##     invoked.  The per-sweep max|offset| / range(Y_k) diagnostic (mMax) is
##     exposed so heavy-tailed cases that would need a warmup-only rescale can be
##     caught.

mvbart <-
  function(formula,
           data = NULL,
           subset,
           na.action = dbarts::na.keepPredictors,
           test = NULL,
           n.samples = 1000L,
           n.burn = 1000L,
           n.chains = 4L,
           n.trees = 75L,
           prior = half_t(),
           sigest = NULL,
           seed = NULL,
           verbose = FALSE,
           bart_args = list())
{
  call <- match.call()
  ## the prior as written, where it was written, its constructors resolving
  ## with nothing attached, as stan4bart()'s priors do
  if (!missing(prior)) {
    written <- recover_forwarded_argument(match.call(expand.dots = FALSE)[["prior"]], parent.frame())
    if (is_dots_reference(written$expr)) written$expr <- substitute(prior)
    prior <- eval_with_constructors(written$expr, written$env,
                                    list(half_t = half_t, inv_wishart = inv_wishart))
  }
  ## bart_args as written, where it was written, so a prior or forest
  ## constructor in it resolves as it does in stan4bart()
  bart_env <- parent.frame()
  if (!missing(bart_args)) {
    written <- evaluate_bart_args(match.call(expand.dots = FALSE)[["bart_args"]], bart_env)
    bart_args <- written$value
    bart_env <- written$env
  }

  ## NULL runs from R's generator, so set.seed() before the call reproduces the
  ## fit; NA is not a spelling of no seed here, as it never was in a release
  if (!is.null(seed) &&
      (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed != round(seed)))
    stop("'seed' must be NULL or one integer", call. = FALSE)

  ## ---- model frame (multivariate LHS, e.g. cbind(y1, y2) ~ x) -------------
  ## a formula given as a string is read as if written where the call is
  formula <- stats::as.formula(formula, env = parent.frame())
  fitter <- fitter_in(formula)
  if (!is.null(fitter))
    stop("'mvbart' takes no ", fitter, "() in 'formula'; write the predictors as they are, as in ",
         "cbind(y1, y2) ~ x1 + x2, and give settings for the trees, such as k, in 'bart_args'",
         call. = FALSE)
  if (!is.null(data)) data <- as.data.frame(data)
  mfCall <- match.call(expand.dots = FALSE)
  keep <- match(c("formula", "data", "subset", "na.action"), names(mfCall), 0L)
  mfCall <- mfCall[c(1L, keep)]
  ## match.call() leaves out a defaulted na.action, which model.frame would
  ## then take from getOption("na.action"). The default keeps a row missing a
  ## predictor, as bart() does, and drops one missing any outcome, recorded
  ## as "exclude".
  mfCall$na.action <- na.action
  mfCall$drop.unused.levels <- TRUE
  # '.' written out as for stan4bart(), so that subtracting an outcome from it
  # is read without a warning from terms()
  mfCall$formula <- write_out_dot(formula, data)
  mfCall[[1L]] <- quote(stats::model.frame)
  mf <- eval(mfCall, parent.frame())
  mt <- attr(mf, "terms")

  Y <- model.response(mf)
  if (is.null(dim(Y)) || ncol(Y) < 2L)
    stop("'mvbart' requires a multivariate response with at least two outcomes, ",
         "e.g. cbind(y1, y2) ~ x")
  Y <- as.matrix(Y)
  storage.mode(Y) <- "double"
  n <- nrow(Y)
  q <- ncol(Y)

  outcome.names <- colnames(Y)
  if (is.null(outcome.names)) outcome.names <- paste0("y", seq_len(q))

  if (!is.null(attr(mt, "offset")))
    stop("'mvbart' does not take an offset() term in 'formula'", call. = FALSE)
  ## refused as dbarts refuses them for bart(): an interaction has no column
  if (any(attr(mt, "order") > 1L))
    stop("interaction terms (a:b, a*b, a/b, a %in% b, (a + b)^2) are not supported in ",
         "'formula'; write each predictor as its own term - poly(), ns() and log() are supported",
         call. = FALSE)
  Xdf <- mvbart_predictor_columns(delete.response(mt), mf[-attr(mt, "response")])
  if (ncol(Xdf) == 0L) stop("model has no predictors")

  factorCols <- vapply(Xdf, is.factor, logical(1L))
  xlevels <- if (any(factorCols)) lapply(Xdf[factorCols], levels)

  ## ---- test predictors ---------------------------------------------------
  hasTest <- !is.null(test)
  Xtest <- NULL
  nTest <- 0L
  variables <- as.list(attr(mt, "predvars"))[-1L]
  names(variables) <- column_names(attr(mt, "variables"))
  requirements <- row_requirements(variables[-attr(mt, "response")], data, environment(formula))
  if (hasTest) {
    Xtest <- mvbart_frame_new(mt, xlevels, test, na.action, requirements, "test")
    nTest <- nrow(Xtest)
  }

  ## ---- prior on Sigma, calibrated once at each outcome's sigest ------------
  prior <- mvbart_covariance_prior(prior, sigest, Y, Xdf, outcome.names)

  yRange <- apply(Y, 2L, function(z) diff(range(z)))

  ## ---- shared dbarts control --------------------------------------------
  ## Each sweep advances every forest by a single Gibbs step (n.burn = 0,
  ## n.samples = 1); the OUTER loop here supplies burn-in and thinning.
  ctrlCall <- quote(dbarts::dbartsControl(n.chains = 1L, n.threads = 1L,
                                          n.burn = 0L, n.samples = 1L, updateState = FALSE,
                                          verbose = FALSE))
  ctrlFormals <- names(formals(dbarts::dbartsControl))
  bart_args <- as_bart_args(bart_args)
  ## A name mvbart sets itself, or whose value could not apply or would change
  ## what a sweep does, is refused by name, pointing to where it is set, rather
  ## than overridden or dropped in silence; the seeds are derived per chain and
  ## per equation, so neither spelling of the rng seed is taken. n.thin would
  ## run several forest sweeps per covariance draw, and printEvery and
  ## printCutoffs read a verbose control that mvbart never sets. A name that
  ## matches no control formal is refused too, so a typo or a renamed dbarts
  ## argument does not look honored.
  refuse_bart_args(bart_args, "mvbart",
    own = c(n.samples = "use mvbart's own 'n.samples' argument",
            n.burn = "use mvbart's own 'n.burn' argument",
            n.chains = "use mvbart's own 'n.chains' argument",
            n.trees = "use mvbart's own 'n.trees' argument",
            verbose = "use mvbart's own 'verbose' argument",
            sigest = "use mvbart's own 'sigest' argument",
            family = "mvbart fits Gaussian outcomes, each with a fixed residual scale it sets itself",
            forests = "mvbart gives each outcome one forest of 'n.trees' trees",
            variance = "mvbart models the errors' covariance itself, so no outcome has a variance forest",
            seed = "use mvbart's own 'seed' argument",
            rngSeed = "use mvbart's own 'seed' argument",
            n.thin = "mvbart advances each forest by one sweep per covariance draw; 'n.burn' and 'n.samples' count those sweeps",
            printEvery = "mvbart prints its own progress; see its 'verbose' argument",
            printCutoffs = "mvbart prints its own progress; see its 'verbose' argument",
            n.threads = "mvbart runs each outcome's sampler on one thread",
            predictParallelCutoff = paste0("it spreads a prediction over a sampler's threads, ",
                                           "and mvbart predicts with samplers of one thread")))
  ## The forest settings are each outcome's own and go to its dbarts() call, as
  ## stan4bart() passes them: the tree prior (power, base, split.probs), the leaf
  ## prior (leaf.prior, or its scale k), monotone, and the forest structure
  ## (interactions, blocks). The rest of dbartsSpec's names are set here
  ## (family, forests, sigest, variance, n.trees, seed) or have nothing to act on
  ## (weights.type, survival), and the retired tree.prior is not carried forward.
  forestArgs <- c("power", "base", "split.probs", "leaf.prior", "monotone",
                  "interactions", "blocks")
  refuse_k_with_leaf_prior(bart_args)
  unknown <- setdiff(names(bart_args), c(ctrlFormals, "k", forestArgs))
  if (length(unknown) > 0L)
    stop("bart_args has unrecognized name", if (length(unknown) > 1L) "s" else "", ": ",
         paste0("'", unknown, "'", collapse = ", "), rng_removed_hint(unknown), call. = FALSE)
  ## the cut settings are the data's, so they go to dbarts() and not the control
  cutArgs <- c("n.cuts", "useQuantiles")
  ## an entry is assigned by [, which keeps a NULL for dbarts to read
  for (nm in intersect(names(bart_args), setdiff(ctrlFormals, cutArgs)))
    ctrlCall[nm] <- bart_args[nm]
  control <- eval(ctrlCall)
  ## each outcome's dbarts() call carries its data as values; recording this
  ## call instead keeps dbarts from storing a copy of them in every sampler
  control@call <- call
  ## Trees, when kept, are kept from the first sampling sweep (bart()'s
  ## pattern): every sweep is run(0, 1), so burn-in stores nothing and moves no
  ## draw, and the store is sized to n.samples when the control is switched.
  keepTrees <- control@keepTrees
  control@keepTrees <- FALSE
  if (keepTrees) dbarts_internal("warnHeld")(requirements$held)

  n.burn <- as.integer(n.burn)
  n.samples <- as.integer(n.samples)
  nIter <- n.burn + n.samples

  ## The names of the split counts: the columns the samplers split on, from the
  ## frame they are built from (a matrix term gives one per column).
  predictors <- colnames(dbarts::dbartsData(.y ~ ., data.frame(.y = Y[, 1L], Xdf, check.names = FALSE),
                                            keep.data = FALSE)@x)

  ## ---- one coupled Gibbs chain ------------------------------------------
  run_chain <- function(chainSeed) {
    if (!is.na(chainSeed)) set.seed(chainSeed)

    ## One sampler per equation.  fixed(var(Y_k)) suppresses the engine nugget
    ## (setSigma overrides it before the first run); offset.test = 0 keeps the
    ## test slot equal to the pure forest fit.  Prior tokens fixed()/normal() are
    ## resolved by dbarts's non-standard evaluation, so the call is built and
    ## eval()'d rather than invoked with pre-computed prior objects.
    samplers <- vector("list", q)
    for (k in seq_len(q)) {
      seedk <- if (is.na(chainSeed)) NULL
               else as.integer((chainSeed %% (.Machine$integer.max - q - 1L)) + k)
      dfk <- data.frame(.y = Y[, k], Xdf, check.names = FALSE)
      vk <- var(Y[, k])
      dbCall <- bquote(dbarts::dbarts(.y ~ ., data = .(dfk),
                                      family = gaussian(sigma = fixed(.(vk))),
                                      control = .(control), seed = .(seedk),
                                      forests = list(dbarts::dbartsForests$forest(n.trees = .(n.trees)))))
      for (nm in intersect(names(bart_args), cutArgs))
        dbCall[nm] <- bart_args[nm]
      if (hasTest) {
        dbCall$test <- Xtest
        dbCall$offset.test <- rep(0.0, nTest)
      }
      for (nm in intersect(names(bart_args), forestArgs))
        dbCall[nm] <- bart_args[nm]
      if (!is.null(bart_args[["k"]]))
        dbCall$leaf.prior <- bquote(normal(.(bart_args[["k"]])))
      samplers[[k]] <- with_test_rows_advice(eval(dbCall, bart_env))
      ## burn-in predicts no test row; the rows were checked at creation
      if (hasTest && n.burn > 0L)
        samplers[[k]]$setTestPredictorAndOffset(NULL, NULL)
    }

    ## Initialise structural residuals with one uncoupled sweep per equation,
    ## then start Sigma from those residuals (mvbart_covariance_start).
    E <- matrix(0.0, n, q)
    for (k in seq_len(q)) {
      samplers[[k]]$setSigma(sd(Y[, k]))
      res <- samplers[[k]]$run(0L, 1L)
      E[, k] <- Y[, k] - res$train[, 1L]
    }
    covariance <- mvbart_covariance_start(E, prior)

    SigmaDraws <- array(0.0, c(q, q, n.samples))
    fTrain <- array(0.0, c(n, q, n.samples))
    fTest <- if (hasTest) array(0.0, c(nTest, q, n.samples)) else NULL
    varcount <- array(0L, c(length(predictors), q, n.samples))
    mMax <- numeric(n.samples)
    driftMax <- 0.0

    for (it in seq_len(nIter)) {
      drift <- 0.0

      if (it == n.burn + 1L) for (k in seq_len(q)) {
        if (keepTrees) {
          samplingControl <- samplers[[k]]$control
          samplingControl@keepTrees <- TRUE
          samplingControl@n.samples <- n.samples
          samplers[[k]]$setControl(samplingControl)
        }
        if (hasTest && n.burn > 0L)
          samplers[[k]]$setTestPredictorAndOffset(Xtest, rep(0.0, nTest))
      }

      ## Forest sweep: update each equation against fresh residuals.
      Sigma <- covariance$Sigma
      for (k in seq_len(q)) {
        oth <- seq_len(q)[-k]
        Sko <- Sigma[k, oth]
        beta <- solve(Sigma[oth, oth, drop = FALSE], Sko)   # (q-1) vector
        m <- as.numeric(E[, oth, drop = FALSE] %*% beta)    # per-obs offset
        v <- max(Sigma[k, k] - sum(Sko * beta), 1e-8)       # conditional var

        samplers[[k]]$setOffset(m)
        samplers[[k]]$setSigma(sqrt(v))
        res <- samplers[[k]]$run(0L, 1L)

        fk <- res$train[, 1L] - m           # train INCLUDES offset -> subtract
        E[, k] <- Y[, k] - fk               # structural residual
        drift <- max(drift, max(abs(m)) / yRange[k])

        if (it > n.burn) {
          s <- it - n.burn
          fTrain[, k, s] <- fk
          if (hasTest) fTest[, k, s] <- res$test[, 1L]      # offset.test == 0
          varcount[, k, s] <- res$varcount[, 1L]
        }
      }
      driftMax <- max(driftMax, drift)

      covariance <- mvbart_draw_covariance(E, covariance, prior)

      if (it > n.burn) {
        SigmaDraws[, , it - n.burn] <- covariance$Sigma
        mMax[it - n.burn] <- drift
      }
      if (is.numeric(verbose) && verbose > 0 &&
          it %% max(1L, as.integer(verbose)) == 0L)
        cat(sprintf("  sweep %4d/%4d  drift = %.3f\n", it, nIter, drift))
    }

    ## a kept sampler stores its state, so a reloaded fit predicts
    if (keepTrees) for (k in seq_len(q)) samplers[[k]]$storeState()

    list(Sigma = SigmaDraws, train = fTrain, test = fTest, varcount = varcount, predictors = predictors,
         mMax = mMax, driftMax = driftMax, samplers = if (keepTrees) samplers)
  }

  ## ---- chain seeds & sequential run --------------------------------------
  run_chains <- function(seeds)
    lapply(seq_len(n.chains), function(ci) {
      if (is.numeric(verbose) && verbose > 0 && n.chains > 1L)
        cat(sprintf("chain %d/%d\n", ci, n.chains))
      run_chain(seeds[ci])
    })
  ## Chains set the global seed for the covariance draws; a seeded call leaves
  ## R's generator as it found it.
  chainResults <- if (is.null(seed)) run_chains(rep(NA_integer_, n.chains)) else with_seed_kept({
    set.seed(seed)
    run_chains(sample.int(.Machine$integer.max - q - 2L, n.chains))
  })

  ## ---- assemble output ---------------------------------------------------
  chainNames <- paste0("chain:", seq_len(n.chains))
  Sigma <- array(unlist(lapply(chainResults, `[[`, "Sigma")),
                 dim = c(q, q, n.samples, n.chains),
                 dimnames = list(outcome.names, outcome.names,
                                 iterations = NULL, chain = chainNames))
  train <- array(unlist(lapply(chainResults, `[[`, "train")),
                 dim = c(n, q, n.samples, n.chains),
                 dimnames = list(observation = NULL, outcome = outcome.names,
                                 iterations = NULL, chain = chainNames))
  test <- NULL
  if (hasTest)
    test <- mvbart_pad_rows(attr(Xtest, "na.action"),
                            array(unlist(lapply(chainResults, `[[`, "test")),
                                  dim = c(nTest, q, n.samples, n.chains),
                                  dimnames = list(observation = NULL, outcome = outcome.names,
                                                  iterations = NULL, chain = chainNames)))
  predictorNames <- chainResults[[1L]]$predictors
  varcount <- array(unlist(lapply(chainResults, `[[`, "varcount")),
                    dim = c(length(predictorNames), q, n.samples, n.chains),
                    dimnames = list(predictor = predictorNames, outcome = outcome.names,
                                    iterations = NULL, chain = chainNames))
  samplers <- NULL
  if (keepTrees)
    samplers <- matrix(unlist(lapply(chainResults, `[[`, "samplers"), recursive = FALSE),
                       q, n.chains, dimnames = list(outcome.names, chainNames))
  mMax <- matrix(unlist(lapply(chainResults, `[[`, "mMax")), n.samples, n.chains,
                 dimnames = list(iterations = NULL, chain = chainNames))
  driftMax <- max(vapply(chainResults, `[[`, numeric(1L), "driftMax"))

  if (driftMax > 1.0)
    warning("per-sweep conditional-mean offset exceeded the outcome range ",
            "(max drift ", round(driftMax, 2L), "); the fixed [-0.5, 0.5] ",
            "response scale may be mis-anchored. Consider a longer warmup or a ",
            "warmup-only response rescale.", call. = FALSE)

  result <- list(Sigma = Sigma, train = train, test = test, varcount = varcount,
                 samplers = samplers, mMax = mMax,
                 y = Y, outcome.names = outcome.names, na.action = attr(mf, "na.action"),
                 xlevels = xlevels,
                 n.samples = n.samples, n.burn = n.burn, n.chains = n.chains,
                 prior = prior,
                 mixing = mvbart_mixing(Sigma, train, Y, outcome.names),
                 call = call, formula = formula, terms = mt, requirements = requirements)
  class(result) <- "mvbartFit"
  result
}

## The priors mvbart's 'prior' argument takes, read inside the argument as
## stan4bart()'s prior constructors are: each returns its name as 'dist' and its
## df and quant, checked.
half_t <- function(df = 2, quant = 0.9)
  mvbart_prior_constructor("half_t", df, quant)

inv_wishart <- function(df = 3, quant = 0.9)
  mvbart_prior_constructor("inv_wishart", df, quant)

mvbart_prior_constructor <- function(dist, df, quant)
{
  if (!is.numeric(df) || length(df) != 1L || !is.finite(df) || df <= 0)
    stop(dist, "() needs 'df' a positive number", call. = FALSE)
  if (!is.numeric(quant) || length(quant) != 1L || !is.finite(quant) || quant <= 0 || quant >= 1)
    stop(dist, "() needs 'quant' a number between 0 and 1", call. = FALSE)
  list(dist = dist, df = df, quant = quant)
}

## The prior on the residual covariance, each error sd calibrated at sigest as
## bart() calibrates its sigma prior, of one of two kinds. half_t(), the
## default, is Huang and Wand's (2013), as Esser et al. (2025) use it for suBART:
##
##     Sigma | a ~ IW(df + q - 1, 2 df diag(1 / a)),   a_k ~ IG(1/2, 1 / A_k^2),
##
## where IW(kappa, B) has density proportional to
## |Sigma|^-(kappa + q + 1) / 2 exp(-tr(B Sigma^-1) / 2). Marginally each sd_k is
## half-t(df, A_k) and, at df = 2, each correlation is uniform on (-1, 1). A_k
## puts P(sd_k < sigest_k) at 'quant'. inv_wishart() is
##
##     Sigma ~ IW(df + q - 1, diag(sigest^2 qchisq(1 - quant, df))),
##
## under which each variance has bart()'s sigma prior, scaled inverse chi-square
## with df degrees of freedom and P(sd_k < sigest_k) = quant, so at q = 1 it is
## bart()'s prior; each correlation has density proportional to
## (1 - r^2)^((df - 2) / 2) (Barnard, McCulloch and Meng, 2000).
## sigest is dbarts's own estimate, read from a data object as bart() reads it,
## so a predictor's missing values are taken as bart() takes them; where the
## regression leaves no residual degrees of freedom dbarts falls back to the
## outcome's sd, which is recorded.
mvbart_covariance_prior <- function(prior, sigest, Y, Xdf, outcome.names)
{
  q <- ncol(Y)
  if (is.null(prior)) prior <- half_t()
  dist <- if (is.list(prior)) prior[["dist"]]
  if (!is.character(dist) || length(dist) != 1L || !dist %in% c("half_t", "inv_wishart"))
    stop("'prior' must be half_t() or inv_wishart(), as in prior = inv_wishart(df = 3)",
         call. = FALSE)
  prior <- mvbart_prior_constructor(dist, prior[["df"]], prior[["quant"]])
  df <- prior$df
  quant <- prior$quant

  fallback <- logical(q)
  if (is.null(sigest)) {
    sigest <- vapply(seq_len(q), function(k) {
      dfk <- data.frame(.y = Y[, k], Xdf, check.names = FALSE)
      spec <- withCallingHandlers(
        dbarts::dbartsSpec(data = dbarts::dbartsData(.y ~ ., dfk)),
        dbartsSigmaFallback = function(condition) fallback[k] <<- TRUE)
      spec$data@sigma
    }, numeric(1L))
  } else if (!is.numeric(sigest) || length(sigest) != q || any(!is.finite(sigest) | sigest <= 0)) {
    stop("'sigest' must be NULL or ", q, " positive numbers, one for each outcome", call. = FALSE)
  }
  sigest <- setNames(as.numeric(sigest), outcome.names)
  result <- c(prior, list(sigest = sigest, sigest.fallback = setNames(fallback, outcome.names)))
  if (dist == "half_t") {
    result$A <- sigest / stats::qt((1 + quant) / 2, df)
  } else {
    ## 1 - quant, as bart() computes its sigma prior's scale
    result$scale <- sigest^2 * stats::qchisq(1 - quant, df)
  }
  result
}

## The covariance's first state, given the structural residuals E of one
## uncoupled sweep. Under the half-t, Sigma and a are drawn from their
## conditionals with a started at 2 / A^2, so 1 / a starts at its prior mean,
## A^2 / 2. The inverse-Wishart starts Sigma at (E'E + S) / (n + df + q - 1), S
## its scale matrix, and draws nothing.
mvbart_covariance_start <- function(E, prior)
{
  if (prior$dist == "half_t")
    return(mvbart_draw_covariance(E, list(a = 2 / prior$A^2), prior))
  q <- ncol(E)
  list(Sigma = (crossprod(E) + base::diag(prior$scale, q)) / (nrow(E) + prior$df + q - 1))
}

## One Gibbs update of the residual covariance given the structural residuals
## E (n x q; n may be 0) and the covariance's current state, a list holding
## Sigma and, under the half-t, the auxiliary scales a. Under the half-t, Sigma
## is drawn from IW(df + q - 1 + n, 2 df diag(1 / a) + E'E), then each a_k from
## IG((df + q) / 2, df (Sigma^-1)_kk + 1 / A_k^2) (Huang and Wand, section 4.1);
## under the inverse-Wishart, Sigma from IW(df + q - 1 + n, S + E'E). The
## Wishart draw is Sigma^-1, so the a-step needs no further inverse.
mvbart_draw_covariance <- function(E, state, prior)
{
  q <- ncol(E)
  halfT <- prior$dist == "half_t"
  scale <- crossprod(E) +
    base::diag(if (halfT) 2 * prior$df / state$a else prior$scale, q)
  precision <- stats::rWishart(1L, prior$df + q - 1 + nrow(E), solve(scale))[, , 1L]
  if (!halfT) return(list(Sigma = solve(precision)))
  a <- 1 / stats::rgamma(q, shape = (prior$df + q) / 2,
                         rate = prior$df * base::diag(precision) + 1 / prior$A^2)
  list(Sigma = solve(precision), a = a)
}

## New or test rows framed as the fit's training rows: its terms with the
## response deleted, what they need of other rows (row_requirements), its factor
## levels, and 'na.action' applied to the
## predictors. A missing value is left for each sampler to take or refuse
## under dbarts's rule (taken in a column that had missing values in training).
mvbart_frame_new <- function(terms, xlevels, newdata, na.action, requirements, rows)
{
  terms <- delete.response(terms)
  labels <- column_names(attr(terms, "variables"))
  refuse_missing_columns(requirements, labels, newdata, rows)
  held <- which(labels %in% requirements$held)
  attr(terms, "predvars")[held + 1L] <- lapply(labels[held], as.name)
  environment(terms) <- requirements_env(requirements, environment(terms))
  mvbart_predictor_columns(terms, model.frame(terms, as.data.frame(newdata),
                                              na.action = na.action, xlev = xlevels))
}

## The columns of 'frame', which holds the variables of 'terms' in order, that
## some term reads: a variable the formula takes back out, as s in '. - s', is in
## the frame and is no predictor. The frame's record of its omitted rows is kept.
mvbart_predictor_columns <- function(terms, frame)
{
  factors <- attr(terms, "factors")
  read <- if (length(factors) > 0L) which(rowSums(factors != 0) > 0L) else 0L
  kept <- frame[read]
  attr(kept, "na.action") <- attr(frame, "na.action")
  kept
}

## Rows of 'x' along its first dimension on the rows given, as stats::naresid
## returns them for a matrix: a row 'omit' records as "exclude" holds NA.
mvbart_pad_rows <- function(omit, x)
{
  d <- dim(x)
  dn <- dimnames(x)
  dim(x) <- c(d[1L], prod(d[-1L]))
  x <- stats::naresid(omit, x)
  dim(x) <- c(nrow(x), d[-1L])
  dimnames(x) <- dn
  x
}

## ---- methods ----------------------------------------------------------------
## Draws are observations x outcomes x draws, as stan4bart's methods put
## observations first and draws last and as an mlm's fitted values are
## observations x outcomes; combine_chains stacks the chains' draws, chain 1's
## first, as combine_chains_f does.

no_kept_trees <- function(what)
  stop(what, " requires mvbart to be called with 'bart_args = list(keepTrees = TRUE)'",
       call. = FALSE)

check_combine_chains <- function(combine_chains)
  if (length(combine_chains) != 1L || !is.logical(combine_chains) || is.na(combine_chains))
    stop("'combine_chains' must be TRUE or FALSE", call. = FALSE)

## Each draw's forest fits plus one joint N_q(0, Sigma) draw per row, Sigma the
## same draw's: this model's posterior predictive distribution. A row of NA, one
## na.exclude padded, draws no noise, so the other rows' draws are those a fit
## with the row omitted makes.
mvbart_add_noise <- function(ev, Sigma)
{
  d <- dim(ev)
  rows <- which(rowSums(!is.na(ev[, , 1L, 1L, drop = FALSE]), dims = 1L) > 0L)
  for (chain in seq_len(d[4L])) for (s in seq_len(d[3L]))
    ev[rows, , s, chain] <- ev[rows, , s, chain] +
      matrix(stats::rnorm(length(rows) * d[2L]), length(rows), d[2L]) %*%
        chol(Sigma[, , s, chain])
  ev
}

## The posterior mean over the last dimension, the combined draws.
mean_over_draws <- function(x)
{
  d <- dim(x)
  dn <- dimnames(x)
  dim(x) <- c(prod(d[-length(d)]), d[length(d)])
  result <- rowMeans(x)
  if (length(d) > 2L) {
    dim(result) <- d[-length(d)]
    dn <- dn[-length(d)]
    if (!any(nzchar(names(dn)))) names(dn) <- NULL
    dimnames(result) <- dn
  } else {
    names(result) <- dn[[1L]]
  }
  result
}

## The trees of every kept sampler, one data frame: the outcome and the chain,
## always present as in dbarts, then each sampler's getTrees() columns.
## 'chainNums', 'treeNums' and 'sampleNums' select as getTrees() does.
mvbart_trees <- function(object, chainNums = NULL, treeNums = NULL, sampleNums = NULL)
{
  if (is.null(object$samplers)) no_kept_trees("extracting trees")
  n.chains <- ncol(object$samplers)
  if (is.null(chainNums)) chainNums <- seq_len(n.chains)
  chainNums <- as.integer(chainNums)
  if (anyNA(chainNums) || any(chainNums < 1L | chainNums > n.chains))
    stop("'chainNums' must be in [1, ", n.chains, "]", call. = FALSE)
  treeArgs <- list(current = FALSE)
  if (!is.null(treeNums)) treeArgs$treeNums <- as.integer(treeNums)
  if (!is.null(sampleNums)) treeArgs$sampleNums <- as.integer(sampleNums)
  outcomes <- factor(object$outcome.names, levels = object$outcome.names)
  trees <- list()
  for (k in seq_along(outcomes)) for (chain in chainNums) {
    chainTrees <- do.call(object$samplers[[k, chain]]$getTrees, treeArgs)
    trees[[length(trees) + 1L]] <- cbind(outcome = rep(outcomes[k], nrow(chainTrees)),
                                         chain = rep(chain, nrow(chainTrees)), chainTrees)
  }
  trees <- do.call(rbind, trees)
  row.names(trees) <- NULL
  trees
}

extract.mvbartFit <-
  function(object,
           type = c("ev", "ppd", "sigma", "Sigma", "cor", "varcount", "trees"),
           sample = c("train", "test"),
           combine_chains = TRUE,
           ...)
{
  type <- match_type(type, eval(formals(extract.mvbartFit)$type))
  if (type == "trees") {
    dots <- list(...)
    selected <- if (is.null(names(dots))) logical(length(dots))
                else names(dots) %in% c("chainNums", "treeNums", "sampleNums")
    warn_unused_arguments(dots[!selected], names(formals(extract.mvbartFit)))
    return(do.call(mvbart_trees, c(list(object), dots[selected])))
  }
  warn_unused_arguments(list(...), names(formals(extract.mvbartFit)))
  sample <- match.arg(sample)
  check_combine_chains(combine_chains)

  Sigma <- object$Sigma
  result <- switch(type,
    ev =, ppd = {
      ev <- if (sample == "train") object$train else object$test
      if (is.null(ev)) stop("this fit has no test rows; give 'test' to mvbart or call predict()",
                            call. = FALSE)
      if (type == "ppd") mvbart_add_noise(ev, Sigma) else ev
    },
    sigma = {
      d <- dim(Sigma)
      sigma <- array(0.0, d[-1L], dimnames = c(list(outcome = dimnames(Sigma)[[1L]]),
                                                dimnames(Sigma)[3L:4L]))
      for (k in seq_len(d[1L])) sigma[k, , ] <- sqrt(Sigma[k, k, , ])
      sigma
    },
    Sigma = Sigma,
    cor = array(apply(Sigma, c(3L, 4L), stats::cov2cor), dim(Sigma), dimnames(Sigma)),
    varcount = object$varcount)
  if (combine_chains) combine_chains_f(result) else result
}

## The posterior mean of the matching extract, averaged last, so "cor" is the
## mean of each draw's correlation matrix. "ev" and "ppd" on the training rows
## come back on the rows of the data given, a row the na.action excluded
## holding NA.
fitted.mvbartFit <-
  function(object,
           type = c("ev", "ppd", "sigma", "Sigma", "cor", "varcount"),
           sample = c("train", "test"),
           ...)
{
  warn_unused_arguments(list(...), names(formals(fitted.mvbartFit)))
  type <- match_type(type, eval(formals(fitted.mvbartFit)$type))
  sample <- match.arg(sample)
  result <- mean_over_draws(extract(object, type, sample, combine_chains = TRUE))
  if (type %in% c("ev", "ppd") && sample == "train")
    result <- stats::naresid(object$na.action, result)
  result
}

## The response less the posterior mean of each outcome's forest, on the rows
## fitted() reports.
residuals.mvbartFit <- function(object, ...)
{
  warn_unused_arguments(list(...), names(formals(residuals.mvbartFit)))
  stats::naresid(object$na.action,
                 object$y - mean_over_draws(extract(object, "ev", combine_chains = TRUE)))
}

## New rows are framed as the training rows were and predicted by every kept
## sampler; a missing value is taken where training had missing values in its
## column and refused, naming the column, where it had none, unless 'na.action'
## drops the row. A row na.exclude drops comes back as NA, as predict.bart
## returns it, and so does one that na.pass keeps and the trees cannot route.
predict.mvbartFit <-
  function(object, newdata,
           type = c("ev", "ppd"),
           combine_chains = TRUE,
           na.action = dbarts::na.keepPredictors,
           ...)
{
  warn_unused_arguments(list(...), names(formals(predict.mvbartFit)))
  type <- match_type(type, eval(formals(predict.mvbartFit)$type))
  check_combine_chains(combine_chains)
  if (missing(newdata) || is.null(newdata))
    return(extract(object, type = type, combine_chains = combine_chains))
  if (is.null(object$samplers)) no_kept_trees("predicting at new data")

  X <- mvbart_frame_new(object$terms, object$xlevels, newdata, na.action, object$requirements, "newdata")
  if (identical(dbarts_internal("resolvePredictNaAction")(na.action), stats::na.pass)) {
    unrouted <- dbarts_internal("unroutedNewRows")(object$samplers[[1L, 1L]]$data, X)
    X <- X[!unrouted, , drop = FALSE]
    if (any(unrouted)) attr(X, "na.action") <- structure(which(unrouted), class = "exclude")
  }
  d <- dim(object$train)
  ev <- array(0.0, c(nrow(X), d[2L:4L]), dimnames = c(list(observation = NULL),
                                                        dimnames(object$train)[2L:4L]))
  dbarts_internal("withPredictAdvice")(for (chain in seq_len(d[4L])) for (k in seq_len(d[2L]))
    ev[, k, , chain] <- object$samplers[[k, chain]]$predict(X, offset.test = rep(0.0, nrow(X))))
  if (type == "ppd") ev <- mvbart_add_noise(ev, object$Sigma)
  ev <- mvbart_pad_rows(attr(X, "na.action"), ev)
  if (combine_chains) combine_chains_f(ev) else ev
}

print.mvbartFit <- function(x, ...) {
  cat("mvbart fit (multivariate BART by composition)\n")
  cat("  outcomes:  ", paste(x$outcome.names, collapse = ", "), "\n", sep = "")
  cat("  draws:     ", x$n.samples, " x ", x$n.chains, " chain(s), ", x$n.burn,
      " burn-in\n", sep = "")
  cat("  posterior mean residual covariance Sigma:\n")
  print(round(fitted(x, "Sigma"), 4L))
  invisible(x)
}

summary.mvbartFit <- function(object, ...)
{
  result <- list(outcome.names = object$outcome.names, n.samples = object$n.samples,
                 n.burn = object$n.burn, n.chains = object$n.chains,
                 mixing = object$mixing)
  class(result) <- "summary.mvbartFit"
  result
}

print.summary.mvbartFit <- function(x, ...)
{
  cat("mvbart fit (multivariate BART by composition)\n")
  cat("  outcomes:  ", paste(x$outcome.names, collapse = ", "), "\n", sep = "")
  cat("  draws:     ", x$n.samples, " x ", x$n.chains, " chain(s), ", x$n.burn,
      " burn-in\n", sep = "")
  if (length(x$mixing) > 0L)
    cat(format_mixing(x$mixing), sep = "\n")
  invisible(x)
}
