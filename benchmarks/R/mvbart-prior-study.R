#!/usr/bin/env Rscript
# The study of mvbart's prior on the error covariance (docs/plans/stan4bart-mvbart-shape.md,
# Study). Four arms fit the same data sets, paired by replicate:
#   shipped     mvbart's prior (Huang and Wand, df 2, each sd calibrated at sigest, q 0.9)
#   asbuilt     the inverse-Wishart as first built: IW(q + 2, diag(var(Y)))
#   calibrated  an inverse-Wishart giving each variance bart()'s prior, chisq(3, 0.9) at sigest:
#               IW(q + 2, diag(sigest^2 qchisq(1 - 0.9, 3))), mvbart's
#               prior = list(type = "inverse.wishart"); the study's runs, made before that option,
#               took qchisq(0.1, 3), which differs from bart()'s 1 - 0.9 in the last bit
#   bart        separate dbarts::bart() fits per outcome
# and, on request, half-t arms at other degrees of freedom:
#   halft-df<d> mvbart's prior at df d (mvbart(prior = list(df = d))), each sd still calibrated
#               at sigest, q 0.9; halft-df3 is subart's default (Esser et al.'s package)
# The mvbart arms run through run_mvbart_loop, a copy of mvbart's sampling loop whose
# covariance step is the arm's; "check" shows the copy reproduces mvbart() bit for bit under
# the shipped arm, under halft-df3 and, for the calibrated arm, under
# prior = list(type = "inverse.wishart"). Every arm, bart()'s
# too, runs mvbart's defaults (4 chains, 1000 burn-in, 1000 kept, 75 trees) times a common
# chain-length multiplier, 1 unless asked, so the arms differ only in the model.
#
# Usage, against the installed stan4bart:
#   Rscript benchmarks/R/mvbart-prior-study.R check
#   Rscript benchmarks/R/mvbart-prior-study.R cells
#   Rscript benchmarks/R/mvbart-prior-study.R run <cells|all> <first rep> <last rep> <outdir>
#     [cores] [arms] [length]
#   Rscript benchmarks/R/mvbart-prior-study.R summarize <outdir>
# "run" writes <outdir>/<cell>/rep-<r>.rds and skips a replicate already written; a pilot is
# "run all 1 10 <outdir>" followed by "summarize", which reports seconds per replicate. 'cells'
# and 'arms' are comma-separated lists, arms defaulting to the four above; 'length' multiplies
# both the burn-in and the kept draws. A replicate's data set and chain seeds depend only on its
# cell and number, so runs of other arms or lengths pair with the four arms' runs.

suppressMessages(library(stan4bart))

.here <- sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1L])
IHDP_FILE <- file.path(dirname(.here), "..", "..", "ihdp", "sim.data.gz")

## ---- designs ---------------------------------------------------------------------------------
## Esser et al. (2025), section 5.1 and Table 2: Friedman #1 with ten uniform predictors.
friedman_f <- function(X)
  cbind(y1 = 10 * sin(pi * X[, 1L] * X[, 2L]) + 20 * (X[, 3L] - 0.5)^2,
        y2 = 8 * X[, 4L] + 20 * sin(pi * X[, 1L]),
        y3 = 10 * X[, 5L] - 5 * X[, 2L] - 5 * X[, 4L])
friedman_sigma <- list(
  `2` = list(sd = c(1, 10), cor = c(0.75)),
  `3` = list(sd = c(1, 2.5, 5), cor = c(0.8, 0.5, 0.25)))     # rho12, rho13, rho23

covariance <- function(sd, cor) {
  R <- diag(length(sd)); R[upper.tri(R)] <- cor; R[lower.tri(R)] <- t(R)[lower.tri(R)]
  outer(sd, sd) * R
}

## The project's own probe: Esser et al.'s first two Friedman #1 outcomes, each error sd set so
## that the predictors explain R2 of the outcome; f's sd over uniform predictors, by Monte Carlo
## on a fixed seed.
probe_f_sd <- local({
  state <- if (exists(".Random.seed", .GlobalEnv)) .Random.seed
  set.seed(1L)
  result <- apply(friedman_f(matrix(runif(1e6 * 5L), 1e6, 5L))[, 1:2], 2L, sd)
  if (!is.null(state)) assign(".Random.seed", state, .GlobalEnv)
  result
})

simulate_friedman <- function(n, q, Sigma, f_cols = seq_len(q)) {
  draw <- function() {
    X <- matrix(runif(n * 10L), n, 10L, dimnames = list(NULL, paste0("x", 1:10)))
    F <- friedman_f(X)[, f_cols, drop = FALSE]
    list(X = as.data.frame(X), F = F, Y = F + matrix(rnorm(n * q), n, q) %*% chol(Sigma))
  }
  train <- draw(); test <- draw()
  list(X = train$X, Y = train$Y, Xtest = test$X, Ftest = test$F, Ytest = test$Y, Sigma = Sigma)
}

## Esser et al.'s cost-effectiveness design (section 6.1) on the IHDP covariates (Hill 2011), the
## project's adaptation since their trauma-care data are not public. Each of their Table 1
## covariates takes an IHDP one of the same kind: age momage, gender sex, education (low,
## middle, high) momed3, medical history momrace, trauma type site.num, fracture region cc.cats3,
## injury severity nnhealth, hospital admission b.marr, length of stay b.head, surgery work.dur,
## days to consultation bw. IHDP has no 4- or 5-level unordered covariate; the site (8 levels)
## and the child-care category (3) stand in. Continuous covariates are standardized for the
## outcome functions. n = 140 is a fixed subset of the 747 rows.
ihdp_covariates <- local({
  cache <- NULL
  function(n) {
    if (is.null(cache)) {
      d <- read.table(gzfile(IHDP_FILE), header = TRUE, sep = "\t")
      d <- subset(d, treat != 1 | momwhite != 0)
      cache <<- data.frame(age = d$momage, gender = d$sex, education = d$momed3,
                           history = factor(d$momrace), trauma = factor(d$site.num),
                           region = factor(d$cc.cats3), severity = d$nnhealth,
                           admission = d$b.marr, stay = d$b.head, surgery = d$work.dur,
                           consult = d$bw)
    }
    if (n == nrow(cache)) return(cache)
    state <- .Random.seed; on.exit(assign(".Random.seed", state, .GlobalEnv))
    set.seed(140L)
    droplevels(cache[sort(sample.int(nrow(cache), n)), ])
  }
})

simulate_cea <- function(n, rho) {
  X <- ihdp_covariates(n)
  z <- function(v) (v - mean(v)) / sd(v)
  mu_c <- 2000 + 500 * z(X$age) - 200 * X$education + 500 * X$surgery
  mu_q <- 0.5 + 0.2 * (X$gender + 1) * sin(z(X$age))
  tau_q <- -0.1 + 0.1 * exp(-z(X$consult))
  ps <- 0.9 * pnorm(-0.5 + X$surgery - 1.5 * (mu_q - mean(mu_q)) / sd(mu_q)) + 0.05
  t <- rbinom(n, 1L, ps)
  Sigma <- covariance(c(500, 0.05), rho)
  E <- matrix(rnorm(n * 2L), n, 2L) %*% chol(Sigma)
  Y <- cbind(cost = mu_c + 500 * t + E[, 1L], qol = mu_q + tau_q * t + E[, 2L])
  # every arm, as their ps-suBART, takes the posterior mean propensity score of a probit bart()
  psFit <- dbarts::bart(X, t, verbose = FALSE, n.threads = 1L, seed = sample.int(.Machine$integer.max, 1L))
  X$t <- t; X$ps <- fitted(psFit)
  Xtest <- rbind(transform(X, t = 1L), transform(X, t = 0L))
  delta <- c(cost = 500, qol = mean(tau_q))
  list(X = X, Y = Y, Xtest = Xtest, Sigma = Sigma, delta = delta)
}

CELLS <- c(
  setNames(lapply(apply(expand.grid(n = c(250L, 500L, 1000L), q = 2:3), 1L, as.list),
                  function(cell) c(design = "friedman", cell)),
           paste0("friedman-q", rep(2:3, each = 3L), "-n", c(250L, 500L, 1000L))),
  list(`cea-n140-r-0.25` = list(design = "cea", n = 140L, rho = -0.25),
       `cea-n140-r0` = list(design = "cea", n = 140L, rho = 0),
       `cea-n140-r-0.5` = list(design = "cea", n = 140L, rho = -0.5),
       `cea-n747-r-0.25` = list(design = "cea", n = 747L, rho = -0.25)),
  local({
    grid <- expand.grid(R2 = c(0.5, 0.9, 0.99), n = c(140L, 1000L), rho = c(0, 0.7))
    setNames(lapply(seq_len(nrow(grid)), function(i) c(design = "probe", as.list(grid[i, ]))),
             sprintf("probe-R%g-n%d-r%g", grid$R2, grid$n, grid$rho))
  }))

simulate_cell <- function(cell) switch(cell$design,
  friedman = { s <- friedman_sigma[[as.character(cell$q)]]
               simulate_friedman(cell$n, cell$q, covariance(s$sd, s$cor)) },
  probe = simulate_friedman(cell$n, 2L, covariance(probe_f_sd * sqrt((1 - cell$R2) / cell$R2),
                                                  cell$rho), 1:2),
  cea = simulate_cea(cell$n, cell$rho))

## ---- the arms' covariance steps --------------------------------------------------------------
## The half-t degrees of freedom an arm names: NULL for the shipped arm, which takes mvbart's
## default, d for "halft-df<d>", NA for an arm of another prior.
halft_df <- function(arm) {
  if (arm == "shipped") return(NULL)
  if (!grepl("^halft-df[0-9.]+$", arm)) return(NA_real_)
  as.numeric(sub("^halft-df", "", arm))
}

## Each returns init(E) and draw(E, state), a state holding Sigma. 'prior' is mvbart's, at the
## arm's degrees of freedom for a half-t arm.
covariance_arm <- function(arm, Y, prior) {
  n <- nrow(Y); q <- ncol(Y)
  riw <- function(df, scale) solve(stats::rWishart(1L, df = df, Sigma = solve(scale))[, , 1L])
  inverse_wishart <- function(df, Psi)
    list(init = function(E) list(Sigma = (crossprod(E) + Psi) / (n + df)),
         draw = function(E, state) list(Sigma = riw(df + n, Psi + crossprod(E))))
  if (!identical(halft_df(arm), NA_real_))
    return(list(init = function(E) stan4bart:::mvbart_covariance_start(E, prior),
                draw = function(E, state) stan4bart:::mvbart_draw_covariance(E, state, prior)))
  switch(arm,
    asbuilt = inverse_wishart(q + 2, diag(apply(Y, 2L, var), q)),
    calibrated = inverse_wishart(3 + q - 1, diag(prior$sigest^2 * qchisq(1 - 0.9, 3), q)),
    stop("unknown arm '", arm, "'"))
}

## ---- mvbart's loop -----------------------------------------------------------------------------
## mvbart() at its defaults, data given as an outcome matrix and predictor frames, with no
## na.action, bart_args or diagnostics. Returns Sigma (q x q x n.samples x n.chains), test fits
## and, under keep.train, training fits, shaped as mvbart's.
run_mvbart_loop <- function(Y, X, Xtest, arm, seed, n.samples = 1000L, n.burn = 1000L,
                            n.chains = 4L, n.trees = 75L, keep.train = FALSE, forest = list())
{
  n <- nrow(Y); q <- ncol(Y); nTest <- nrow(Xtest)
  df <- halft_df(arm)
  prior <- stan4bart:::mvbart_covariance_prior(if (!is.null(df) && !is.na(df)) list(df = df),
                                               NULL, Y, X, colnames(Y))
  step <- covariance_arm(arm, Y, prior)
  control <- dbarts::dbartsControl(n.chains = 1L, n.threads = 1L, n.burn = 0L, n.samples = 1L,
                                   updateState = FALSE, verbose = FALSE)
  nIter <- n.burn + n.samples

  oldSeed <- .GlobalEnv$.Random.seed
  set.seed(seed)
  chainSeeds <- sample.int(.Machine$integer.max - q - 2L, n.chains)
  Sigma <- array(0.0, c(q, q, n.samples, n.chains))
  test <- array(0.0, c(nTest, q, n.samples, n.chains))
  train <- if (keep.train) array(0.0, c(n, q, n.samples, n.chains))
  for (chain in seq_len(n.chains)) {
    chainSeed <- chainSeeds[chain]
    set.seed(chainSeed)
    samplers <- vector("list", q)
    for (k in seq_len(q)) {
      seedk <- as.integer((chainSeed %% (.Machine$integer.max - q - 1L)) + k)
      dfk <- data.frame(.y = Y[, k], X, check.names = FALSE)
      vk <- var(Y[, k])
      dbCall <- bquote(dbarts::dbarts(.y ~ ., data = dfk,
        family = gaussian(sigma = fixed(.(vk))), control = control, seed = .(seedk),
        forests = list(dbarts::dbartsForests$forest(n.trees = .(n.trees))),
        test = Xtest, offset.test = rep(0.0, nTest)))
      ## 'forest' is the forest settings mvbart()'s bart_args carries, as dbarts() takes them
      for (nm in names(forest)) dbCall[[nm]] <- forest[[nm]]
      samplers[[k]] <- eval(dbCall)
      if (n.burn > 0L) samplers[[k]]$setTestPredictorAndOffset(NULL, NULL)
    }
    E <- matrix(0.0, n, q)
    for (k in seq_len(q)) {
      samplers[[k]]$setSigma(sd(Y[, k]))
      E[, k] <- Y[, k] - samplers[[k]]$run(0L, 1L)$train[, 1L]
    }
    state <- step$init(E)
    for (it in seq_len(nIter)) {
      if (it == n.burn + 1L && n.burn > 0L) for (k in seq_len(q))
        samplers[[k]]$setTestPredictorAndOffset(Xtest, rep(0.0, nTest))
      S <- state$Sigma
      for (k in seq_len(q)) {
        oth <- seq_len(q)[-k]
        beta <- solve(S[oth, oth, drop = FALSE], S[k, oth])
        m <- as.numeric(E[, oth, drop = FALSE] %*% beta)
        v <- max(S[k, k] - sum(S[k, oth] * beta), 1e-8)
        samplers[[k]]$setOffset(m)
        samplers[[k]]$setSigma(sqrt(v))
        res <- samplers[[k]]$run(0L, 1L)
        fk <- res$train[, 1L] - m
        E[, k] <- Y[, k] - fk
        if (it > n.burn) {
          test[, k, it - n.burn, chain] <- res$test[, 1L]
          if (keep.train) train[, k, it - n.burn, chain] <- fk
        }
      }
      state <- step$draw(E, state)
      if (it > n.burn) Sigma[, , it - n.burn, chain] <- state$Sigma
    }
  }
  if (!is.null(oldSeed)) assign(".Random.seed", oldSeed, envir = .GlobalEnv)
  list(Sigma = Sigma, test = test, train = train)
}

## Separate bart() fits per outcome at mvbart's sweep counts, as Sigma's diagonal and test fits
## shaped as the loop's.
run_bart <- function(Y, X, Xtest, seed, n.samples = 1000L, n.burn = 1000L, n.chains = 4L,
                     n.trees = 75L) {
  q <- ncol(Y); nTest <- nrow(Xtest)
  fits <- lapply(seq_len(q), function(k)
    dbarts::bart(X, Y[, k], test = Xtest, n.samples = n.samples, n.burn = n.burn,
                 n.chains = n.chains, n.trees = n.trees, verbose = FALSE, n.threads = 1L,
                 seed = seed + k))
  sigma <- lapply(fits, function(f) t(dbarts::extract(f, "sigma", combineChains = FALSE)))
  d <- dim(sigma[[1L]])
  Sigma <- array(0.0, c(q, q, d))
  test <- array(0.0, c(nTest, q, d))
  for (k in seq_len(q)) {
    Sigma[k, k, , ] <- sigma[[k]]^2
    test[, k, , ] <- aperm(dbarts::extract(fits[[k]], "ev", "test", combineChains = FALSE), c(3L, 2L, 1L))
  }
  list(Sigma = Sigma, test = test)
}

## ---- readings --------------------------------------------------------------------------------
interval <- function(x) quantile(x, c(0.025, 0.25, 0.75, 0.975), names = FALSE)

## One row per scalar estimand: truth, posterior mean, 50 and 95 percent intervals, split R-hat.
scalar_row <- function(quantity, truth, draws) {
  ci <- interval(draws)
  data.frame(quantity = quantity, truth = truth, mean = mean(draws), lo95 = ci[1L], lo50 = ci[2L],
             hi50 = ci[3L], hi95 = ci[4L], rhat = stan4bart:::split_rhat(draws))
}

## CRPS of each column of 'draws' (draws x points) at y, from the sorted draws.
crps <- function(draws, y) {
  S <- nrow(draws); draws <- apply(draws, 2L, sort)
  colMeans(abs(sweep(draws, 2L, y))) - colSums(draws * (2 * seq_len(S) - S - 1)) / S^2
}

readings <- function(fit, data, arm) {
  q <- dim(fit$Sigma)[1L]; names <- colnames(data$Y)
  cor_arm <- arm != "bart"
  rows <- list()
  for (k in seq_len(q))
    rows[[length(rows) + 1L]] <- scalar_row(paste0("sd:", names[k]), sqrt(data$Sigma[k, k]),
                                            sqrt(fit$Sigma[k, k, , ]))
  if (cor_arm) for (j in seq_len(q - 1L)) for (k in (j + 1L):q)
    rows[[length(rows) + 1L]] <- scalar_row(paste0("cor:", names[j], ":", names[k]),
      data$Sigma[j, k] / sqrt(data$Sigma[j, j] * data$Sigma[k, k]),
      fit$Sigma[j, k, , ] / sqrt(fit$Sigma[j, j, , ] * fit$Sigma[k, k, , ]))
  outcomes <- NULL
  if (!is.null(data$delta)) {
    # each draw's sample average effect: f(x, t = 1) less f(x, t = 0) over the training rows
    n <- nrow(data$X)
    effect <- apply(fit$test, c(2L, 3L, 4L), function(f) mean(f[seq_len(n)] - f[n + seq_len(n)]))
    rows[[length(rows) + 1L]] <- scalar_row("delta:cost", data$delta[["cost"]], effect[1L, , ])
    rows[[length(rows) + 1L]] <- scalar_row("delta:qol", data$delta[["qol"]], effect[2L, , ])
    for (lambda in c(20000, 50000))
      rows[[length(rows) + 1L]] <- scalar_row(sprintf("inb:%dk", lambda / 1000),
        lambda * data$delta[["qol"]] - data$delta[["cost"]], lambda * effect[2L, , ] - effect[1L, , ])
  } else {
    # each outcome's mean at the test points, and y's predictive distribution there
    outcomes <- do.call(rbind, lapply(seq_len(q), function(k) {
      f <- matrix(fit$test[, k, , ], nrow(data$Xtest))
      ci <- apply(f, 1L, interval)
      truth <- data$Ftest[, k]; fhat <- rowMeans(f)
      y <- t(f) + rnorm(length(f)) * sqrt(as.vector(fit$Sigma[k, k, , ]))
      yci <- apply(y, 2L, quantile, c(0.25, 0.75), names = FALSE)
      data.frame(outcome = names[k], f.rmse = sqrt(mean((fhat - truth)^2)), f.bias = mean(fhat - truth),
                 f.cover50 = mean(ci[2L, ] <= truth & truth <= ci[3L, ]),
                 f.cover95 = mean(ci[1L, ] <= truth & truth <= ci[4L, ]),
                 f.width50 = mean(ci[3L, ] - ci[2L, ]), f.width95 = mean(ci[4L, ] - ci[1L, ]),
                 y.crps = mean(crps(y, data$Ytest[, k])),
                 y.cover50 = mean(yci[1L, ] <= data$Ytest[, k] & data$Ytest[, k] <= yci[2L, ]))
    }))
  }
  list(scalars = do.call(rbind, rows), outcomes = outcomes)
}

ARMS <- c("shipped", "asbuilt", "calibrated", "bart")

## One replicate: one data set, a fit per arm; the mvbart arms share their seed. 'multiplier'
## multiplies the default burn-in and kept draws.
run_replicate <- function(cellName, r, arms = ARMS, multiplier = 1L) {
  cellIndex <- match(cellName, names(CELLS))
  seed <- 20261203L + 1000L * cellIndex + r
  set.seed(seed)
  data <- simulate_cell(CELLS[[cellName]])
  n.samples <- 1000L * multiplier; n.burn <- 1000L * multiplier
  result <- lapply(setNames(arms, arms), function(arm) {
    time <- system.time(fit <- if (arm == "bart")
      run_bart(data$Y, data$X, data$Xtest, seed, n.samples = n.samples, n.burn = n.burn)
    else run_mvbart_loop(data$Y, data$X, data$Xtest, arm, seed, n.samples = n.samples, n.burn = n.burn))
    c(readings(fit, data, arm), seconds = time[["elapsed"]])
  })
  list(cell = cellName, replicate = r, seed = seed, multiplier = multiplier, arms = result)
}

## ---- summaries -------------------------------------------------------------------------------
## Each arm against the truth, with Monte Carlo standard errors (Morris, White and Crowther 2019,
## Table 6): bias, empirical SE, RMSE, coverage and width of 50 and 95 percent intervals.
summarize_dir <- function(outdir) {
  files <- list.files(outdir, "^rep-.*\\.rds$", recursive = TRUE, full.names = TRUE)
  reps <- lapply(files, readRDS)
  long <- function(part) do.call(rbind, lapply(reps, function(rep) do.call(rbind, lapply(names(rep$arms),
    function(arm) if (!is.null(rep$arms[[arm]][[part]]))
      cbind(cell = rep$cell, arm = arm, rep$arms[[arm]][[part]])))))
  scalars <- long("scalars")
  key <- interaction(scalars$cell, scalars$arm, scalars$quantity, drop = TRUE, lex.order = TRUE)
  scalars <- do.call(rbind, lapply(split(scalars, key), function(s) {
    R <- nrow(s); err <- s$mean - s$truth
    c50 <- mean(s$lo50 <= s$truth & s$truth <= s$hi50); c95 <- mean(s$lo95 <= s$truth & s$truth <= s$hi95)
    data.frame(cell = s$cell[1L], arm = s$arm[1L], quantity = s$quantity[1L], R = R,
               truth = mean(s$truth), bias = mean(err), bias.mcse = sd(err) / sqrt(R),
               empSE = sd(s$mean), rmse = sqrt(mean(err^2)),
               cover50 = c50, cover50.mcse = sqrt(c50 * (1 - c50) / R),
               cover95 = c95, cover95.mcse = sqrt(c95 * (1 - c95) / R),
               width50 = mean(s$hi50 - s$lo50), width95 = mean(s$hi95 - s$lo95),
               rhat.mean = mean(s$rhat), rhat.max = max(s$rhat))
  }))
  outcomes <- long("outcomes")
  if (!is.null(outcomes)) {
    key <- interaction(outcomes$cell, outcomes$arm, outcomes$outcome, drop = TRUE, lex.order = TRUE)
    outcomes <- do.call(rbind, lapply(split(outcomes, key), function(s) {
      v <- s[vapply(s, is.numeric, NA)]
      cbind(s[1L, c("cell", "arm", "outcome")], R = nrow(s), as.list(colMeans(v)),
            setNames(as.list(apply(v, 2L, sd) / sqrt(nrow(s))), paste0(names(v), ".mcse")))
    }))
  }
  seconds <- do.call(rbind, lapply(reps, function(rep)
    data.frame(cell = rep$cell, arm = names(rep$arms),
               seconds = vapply(rep$arms, `[[`, 0, "seconds"))))
  seconds <- aggregate(seconds ~ cell + arm, seconds, mean)
  list(scalars = scalars, outcomes = outcomes, seconds = seconds)
}

## ---- the bitwise check -----------------------------------------------------------------------
## The loop under the shipped arm against mvbart() on three seeds and two cells, one with factor
## predictors, then with forest settings, the half-t arms and the calibrated arm; Sigma,
## training and test fits must be identical.
check_loop <- function(n.samples = 200L, n.burn = 200L, n.chains = 2L) {
  ok <- TRUE
  for (cellName in c("friedman-q3-n250", "cea-n140-r-0.25")) for (seed in 1:3) {
    set.seed(seed)
    data <- simulate_cell(CELLS[[cellName]])
    train <- data.frame(data$Y, data$X, check.names = FALSE)
    formula <- as.formula(paste0("cbind(", paste(colnames(data$Y), collapse = ", "), ") ~ ",
                                 paste(names(data$X), collapse = " + ")))
    fit <- mvbart(formula, data = train, test = data$Xtest, n.samples = n.samples, n.burn = n.burn,
                  n.chains = n.chains, seed = seed)
    loop <- run_mvbart_loop(data$Y, data$X, data$Xtest, "shipped", seed, n.samples, n.burn,
                            n.chains, keep.train = TRUE)
    same <- c(Sigma = identical(unname(fit$Sigma), loop$Sigma),
              train = identical(unname(fit$train), loop$train),
              test = identical(unname(fit$test), loop$test))
    cat(sprintf("%s seed %d: %s\n", cellName, seed,
                paste(names(same), ifelse(same, "identical", "DIFFER"), collapse = ", ")))
    ok <- ok && all(same)
  }
  ## and with forest settings, which mvbart() takes in bart_args and the loop in 'forest'
  set.seed(1)
  data <- simulate_cell(CELLS[["friedman-q3-n250"]])
  train <- data.frame(data$Y, data$X, check.names = FALSE)
  formula <- as.formula(paste0("cbind(", paste(colnames(data$Y), collapse = ", "), ") ~ ",
                               paste(names(data$X), collapse = " + ")))
  fit <- mvbart(formula, data = train, test = data$Xtest, n.samples = n.samples, n.burn = n.burn,
                n.chains = n.chains, seed = 1L, bart_args = list(power = 3, leaf.prior = normal(k = 3)))
  loop <- run_mvbart_loop(data$Y, data$X, data$Xtest, "shipped", 1L, n.samples, n.burn, n.chains,
                          keep.train = TRUE, forest = list(power = 3, leaf.prior = quote(normal(k = 3))))
  same <- c(Sigma = identical(unname(fit$Sigma), loop$Sigma),
            train = identical(unname(fit$train), loop$train),
            test = identical(unname(fit$test), loop$test))
  cat(sprintf("power = 3, leaf.prior = normal(k = 3): %s\n",
              paste(names(same), ifelse(same, "identical", "DIFFER"), collapse = ", ")))
  ok <- ok && all(same)
  ## the half-t arms: halft-df3 against mvbart(prior = list(df = 3)), and halft-df2 against the
  ## shipped arm, on the cell with factor predictors
  for (seed in 1:3) {
    set.seed(seed)
    data <- simulate_cell(CELLS[["cea-n140-r-0.25"]])
    train <- data.frame(data$Y, data$X, check.names = FALSE)
    formula <- as.formula(paste0("cbind(", paste(colnames(data$Y), collapse = ", "), ") ~ ",
                                 paste(names(data$X), collapse = " + ")))
    fit <- mvbart(formula, data = train, test = data$Xtest, n.samples = n.samples, n.burn = n.burn,
                  n.chains = n.chains, seed = seed, prior = list(df = 3))
    loop <- lapply(c(df3 = "halft-df3", df2 = "halft-df2", shipped = "shipped"), function(arm)
      run_mvbart_loop(data$Y, data$X, data$Xtest, arm, seed, n.samples, n.burn, n.chains,
                      keep.train = TRUE))
    same <- c(Sigma = identical(unname(fit$Sigma), loop$df3$Sigma),
              train = identical(unname(fit$train), loop$df3$train),
              test = identical(unname(fit$test), loop$df3$test),
              df2.vs.shipped = identical(loop$df2, loop$shipped),
              df3.vs.shipped = !identical(loop$df3$Sigma, loop$shipped$Sigma))
    cat(sprintf("halft arms, seed %d: %s\n", seed,
                paste(names(same), ifelse(same, "as required", "NOT as required"), collapse = ", ")))
    ok <- ok && all(same)
  }
  ## the calibrated arm against mvbart(prior = list(type = "inverse.wishart")), at 2 and 3 outcomes
  for (cellName in c("friedman-q2-n250", "friedman-q3-n250")) for (seed in 1:2) {
    set.seed(seed)
    data <- simulate_cell(CELLS[[cellName]])
    train <- data.frame(data$Y, data$X, check.names = FALSE)
    formula <- as.formula(paste0("cbind(", paste(colnames(data$Y), collapse = ", "), ") ~ ",
                                 paste(names(data$X), collapse = " + ")))
    fit <- mvbart(formula, data = train, test = data$Xtest, n.samples = n.samples, n.burn = n.burn,
                  n.chains = n.chains, seed = seed, prior = list(type = "inverse.wishart"))
    loop <- run_mvbart_loop(data$Y, data$X, data$Xtest, "calibrated", seed, n.samples, n.burn,
                            n.chains, keep.train = TRUE)
    same <- c(Sigma = identical(unname(fit$Sigma), loop$Sigma),
              train = identical(unname(fit$train), loop$train),
              test = identical(unname(fit$test), loop$test))
    cat(sprintf("calibrated arm, %s seed %d: %s\n", cellName, seed,
                paste(names(same), ifelse(same, "identical", "DIFFER"), collapse = ", ")))
    ok <- ok && all(same)
  }
  cat(if (ok) "loop reproduces mvbart bit for bit\n" else "loop DIFFERS from mvbart\n")
  invisible(ok)
}

## ---- command line ----------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  switch(args[1L],
    check = quit(status = if (check_loop()) 0L else 1L),
    cells = print(do.call(rbind, lapply(CELLS, function(cell) {
      fields <- c("design", "n", "q", "R2", "rho")
      as.data.frame(setNames(lapply(fields, function(f) if (is.null(cell[[f]])) NA else cell[[f]]), fields))
    }))),
    run = {
      cells <- if (args[2L] == "all") names(CELLS) else strsplit(args[2L], ",", fixed = TRUE)[[1L]]
      stopifnot(all(cells %in% names(CELLS)))
      cores <- if (length(args) >= 6L) as.integer(args[6L]) else 1L
      arms <- if (length(args) >= 7L) strsplit(args[7L], ",", fixed = TRUE)[[1L]] else ARMS
      stopifnot(all(arms %in% ARMS | grepl("^halft-df[0-9.]+$", arms)))
      multiplier <- if (length(args) >= 8L) as.integer(args[8L]) else 1L
      stopifnot(multiplier >= 1L)
      jobs <- expand.grid(r = as.integer(args[3L]):as.integer(args[4L]), cell = cells,
                          stringsAsFactors = FALSE)
      invisible(parallel::mclapply(seq_len(nrow(jobs)), function(i) {
        file <- file.path(args[5L], jobs$cell[i], sprintf("rep-%04d.rds", jobs$r[i]))
        if (file.exists(file)) return(NULL)
        dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
        ## written whole or not at all, so a run stopped mid-write resumes with that replicate
        part <- paste0(file, ".part")
        saveRDS(run_replicate(jobs$cell[i], jobs$r[i], arms, multiplier), part)
        file.rename(part, file)
        cat(jobs$cell[i], jobs$r[i], "\n")
      }, mc.cores = cores, mc.preschedule = FALSE))
    },
    summarize = {
      s <- summarize_dir(args[2L])
      saveRDS(s, file.path(args[2L], "summary.rds"))
      print(s$seconds)
      cat("CPU-hours per 100 replicates of the cells read:", sum(s$seconds$seconds) * 100 / 3600, "\n")
    },
    stop("unknown command '", args[1L], "'"))
}
