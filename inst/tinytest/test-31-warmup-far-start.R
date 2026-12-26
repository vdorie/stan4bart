# Warmup recovers from a start far from the posterior. A chain started far out
# faces a huge gradient; held to the two-sided energy bound it rejected every
# step and froze where it started, and the mass estimate kept the start's
# squared gradient, freezing an inverse mass far below the posterior variance
# into sampling. The first 30% of warmup now takes a one-sided bound and there
# the mass estimate sees gradients clipped at 1e6; the mass and step size
# estimates restart at 50, 100, 200, ... below half of warmup, and the first
# transition runs under the unit inverse mass at Stan's initial step.

if (at_home()) local({
  # the data of test-28: the posterior sd of each coefficient is about its
  # least-squares standard error
  set.seed(31)
  n <- 200L
  df <- data.frame(x1 = rnorm(n), x2 = rnorm(n), xb = runif(n))
  df$y <- 1 + 2 * df$x1 - 1.5 * df$x2 + rnorm(n, 0, 0.5)
  ols <- lm(y ~ x1 + x2, df)
  b <- coef(ols)[c("x1", "x2")]
  se <- sqrt(diag(vcov(ols)))[c("x1", "x2")]

  # At init_r 8 the coefficients start hundreds to thousands of standard
  # errors out, and the log residual sd up to 8 from its origin. Every chain's
  # mean is within four standard errors of least squares, its sd within half
  # to twice the standard error, and its frozen inverse mass on each
  # coefficient within a quarter to four times the posterior variance. Without
  # the mass restarts, seeds 1 and 4 freeze it at up to 12.5 and 4.8 times. The
  # step size restart and the discount restart that come with each mass
  # restart are not pinned here: across seeds, removing either fails these
  # checks about as often as the tip does, so the warmup study covers them.
  # The sampler measures a coefficient in units of its default prior's scale,
  # 2.5 sd(y) / sd(x), and its coordinates lead the parameter vector.
  coord_scale <- 2.5 * sd(df$y) / c(sd(df$x1), sd(df$x2))
  init_r <- 8
  for (seed in c(1L, 4L)) {
    fit <- stan4bart(y ~ x1 + x2 + bart(xb), df, init_r = init_r, seed = seed,
                     cores = 1L, verbose = -1L,
                     bart_args = list(n.trees = 20L))
    fixef <- extract(fit, "fixef", combine_chains = FALSE)[names(b), , , drop = FALSE]
    z <- abs(apply(fixef, c(1L, 3L), mean) - b) / se
    sd_ratio <- apply(fixef, c(1L, 3L), sd) / se
    expect_true(all(z < 4),
                info = sprintf("init_r %g, seed %d: max |chain mean - lm| / se = %.3g", init_r, seed, max(z)))
    expect_true(all(sd_ratio > 0.5 & sd_ratio < 2),
                info = sprintf("init_r %g, seed %d: chain sd / se in %.3g to %.3g", init_r, seed,
                               min(sd_ratio), max(sd_ratio)))
    posterior_var <- apply(fixef, 1L, function(draws) var(c(draws))) / coord_scale^2
    mass_ratio <- fit$adaptation$inv_mass[1:2, , drop = FALSE] / posterior_var
    expect_true(all(mass_ratio > 0.25 & mass_ratio < 4),
                info = sprintf("init_r %g, seed %d: frozen inverse mass / posterior variance in %.3g to %.3g",
                               init_r, seed, min(mass_ratio), max(mass_ratio)))
  }

  # Sampling holds every macro step to the two-sided bound, which keeps the
  # kernel reversible; only warmup takes the one-sided bound. With no warmup,
  # both chains of seed 4 at init_r 30 start with x1 over 75 out, thousands of
  # standard errors, where no step down the gradient meets the two-sided
  # bound, so neither moves; a one-sided bound in sampling lets both move and
  # fails this case.
  fit <- stan4bart(y ~ x1 + x2 + bart(xb), df, init_r = 30, seed = 4L, chains = 2L,
                   warmup = 0L, iter = 20L, cores = 1L, verbose = -1L,
                   bart_args = list(n.trees = 20L))
  draws <- as.array(fit, pars = c("fixef", "sigma"))
  z <- abs(draws[, , "x1"] - b[["x1"]]) / se[["x1"]]
  expect_true(all(z > 1000) && all(apply(draws, c(2L, 3L), function(v) all(v == v[1L]))),
              info = sprintf("no warmup, init_r 30, seed 4: x1 %.3g to %.3g standard errors out", min(z), max(z)))
})

if (at_home() && requireNamespace("lme4", quietly = TRUE)) local({
  # The early gradient clip. A correlated random intercept and slope at init_r
  # 10 starts the log residual sd and group scales up to 10 from their origins,
  # where their squared gradient, unclipped, collapses the inverse mass and the
  # chain does not move again. Without the clip, over 40 of 100 such fits (seeds 1
  # to 100) leave a chain's x2 or sigma outside the bounds below, seeds 1 and 16
  # among them, sigma under a twentieth of lmer's. With it, every chain's mean
  # of x2 is within four standard errors of lmer's estimate and of sigma within
  # half to twice lmer's. x1 is not judged: a start far out in it is canceled by
  # a shift of all the group slopes, at no change in the likelihood, which the
  # clip has no part in, and in about 1 fit in 20 a chain is still drifting back
  # after warmup.
  set.seed(31)
  n <- 300L
  df <- data.frame(x1 = rnorm(n), x2 = rnorm(n), xb = runif(n), g = factor(sample.int(12L, n, TRUE)))
  df$y <- 1 + 2 * df$x1 - 1.5 * df$x2 + rnorm(12L)[df$g] + 0.5 * rnorm(12L)[df$g] * df$x1 + rnorm(n, 0, 0.5)
  ref <- lme4::lmer(y ~ x1 + x2 + (1 + x1 | g), df)
  b <- lme4::fixef(ref)[["x2"]]
  se <- sqrt(diag(as.matrix(vcov(ref))))[["x2"]]
  for (seed in c(1L, 16L)) {
    fit <- stan4bart(y ~ x1 + x2 + (1 + x1 | g) + bart(xb), df, init_r = 10, seed = seed, cores = 1L,
                     verbose = -1L, bart_args = list(n.trees = 20L))
    z <- abs(colMeans(extract(fit, "fixef", combine_chains = FALSE)["x2", , ]) - b) / se
    sigma_ratio <- colMeans(extract(fit, "sigma", combine_chains = FALSE)) / sigma(ref)
    expect_true(all(z < 4) && all(sigma_ratio > 0.5 & sigma_ratio < 2),
                info = sprintf("init_r 10, seed %d: max |chain mean of x2 - lmer| / se %.3g, sigma / lmer's %.3g to %.3g",
                               seed, max(z), min(sigma_ratio), max(sigma_ratio)))
  }
})

if (at_home()) local({
  # The first warmup transition runs under the unit inverse mass at Stan's
  # initial step. For a binary response it is the one transition whose target
  # does not follow the start: from the second sweep the probit latents are
  # drawn around the current coefficients and hold them there. Under the mass
  # seeded from the start's gradient it moved a coefficient by under 2% of the
  # way back; at Stan's step, 1/32 here, it moves it to 0.39 of its distance.
  # A coefficient's coordinate is its value over 2.5 / sd(x), its default
  # prior's scale. At init_r 30, after the first sweep every chain's
  # coordinates are within 15, half the radius: left where they started,
  # uniform on +-30, all 16 would be with probability 2^-16. Of 60 fits, 51
  # then have a chain that ends 4 standard errors or more off without it, and
  # 12 to 16 with it, over five builds: a start can still land where a chain
  # leaves slowly. So fewer than half of 30 may, which a right fit misses about
  # once in 1,500 runs.
  set.seed(31)
  n <- 200L
  df <- data.frame(x1 = rnorm(n), x2 = rnorm(n), xb = runif(n))
  df$y <- as.integer(1 + 2 * df$x1 - 1.5 * df$x2 + rnorm(n, 0, 0.5) > 1)
  coord_scale <- 2.5 / c(x1 = sd(df$x1), x2 = sd(df$x2))
  for (seed in 1:2) {
    first <- NULL
    sweep <- 0L
    # the callback runs after each iteration for every chain in turn, so its
    # first four calls are each chain's first iteration
    record_first <- function(draw) {
      if (sweep < 4L) first <<- rbind(first, draw$parameters[c("beta.1", "beta.2")] / coord_scale)
      sweep <<- sweep + 1L
      NULL
    }
    stan4bart(y ~ x1 + x2 + bart(xb), df, init_r = 30, chains = 4L, warmup = 10L, iter = 11L, seed = seed,
              cores = 1L, verbose = -1L, bart_args = list(n.trees = 20L),
              callback = record_first)
    expect_true(length(first) == 8L && all(abs(first) < 15),
                info = sprintf("binary, init_r 30, seed %d: coordinates after the first sweep %s", seed,
                               paste(format(c(first), digits = 3), collapse = ", ")))
  }
  ref <- suppressWarnings(glm(y ~ x1 + x2, binomial("probit"), df))
  b <- coef(ref)[c("x1", "x2")]
  se <- sqrt(diag(vcov(ref)))[c("x1", "x2")]
  z <- vapply(1:30, function(seed) {
    fit <- stan4bart(y ~ x1 + x2 + bart(xb), df, init_r = 30, seed = seed, cores = 1L, verbose = -1L,
                     bart_args = list(n.trees = 20L))
    fixef <- extract(fit, "fixef", combine_chains = FALSE)[names(b), , , drop = FALSE]
    max(abs(apply(fixef, c(1L, 3L), mean) - b) / se)
  }, 0)
  expect_true(sum(z >= 4) < 15,
              info = sprintf("binary, init_r 30: max |chain mean - glm| / se of each fit %s",
                             paste(signif(z, 3), collapse = ", ")))
})

if (at_home()) local({
  # What the first transition runs under, read off the tuning. Given the
  # latents a binary fit's target is Gaussian in the coefficients' coordinates,
  # with curvature the largest eigenvalue L of S X'X S + I, S the coordinate
  # scales. From rest far from the mode, one leapfrog at step h is accepted
  # exactly when h^2 L <= 4, so the search returns the largest power of two
  # with that property (1/32 here), and a saved warmup row reports it. Adam
  # does not see the transition, so a one-sweep warmup freezes its initial
  # 0.1 (to rounding: Adam holds the step's log); the second transition runs
  # under the seeded mass and feeds Adam, so a two-sweep warmup does not.
  set.seed(31)
  n <- 200L
  df <- data.frame(x1 = rnorm(n), x2 = rnorm(n), xb = runif(n))
  df$y <- as.integer(1 + 2 * df$x1 - 1.5 * df$x2 + rnorm(n, 0, 0.5) > 1)
  S <- diag(2.5 / c(sd(df$x1), sd(df$x2)))
  X <- cbind(df$x1, df$x2)
  L <- max(eigen(S %*% crossprod(X) %*% S + diag(2), symmetric = TRUE, only.values = TRUE)$values)
  searched <- 2^-ceiling(log2(sqrt(L) / 2))
  fit_warmup <- function(warmup, ...)
    stan4bart(y ~ x1 + x2 + bart(xb), df, init_r = 30, chains = 2L, warmup = warmup, iter = warmup + 1L,
              seed = 1L, cores = 1L, verbose = -1L, bart_args = list(n.trees = 20L), ...)
  fit <- fit_warmup(1L, save_warmup = TRUE)
  first_step <- fit$warmup$stan["stepsize__", 1L, ]
  expect_true(all(first_step == searched),
              info = sprintf("first warmup row's step %s, searched %g", paste(format(first_step), collapse = ", "),
                             searched))
  expect_true(all(abs(fit$adaptation$step_size - 0.1) < 1e-12),
              info = sprintf("warmup 1: frozen step %s",
                             paste(format(fit$adaptation$step_size, digits = 17), collapse = ", ")))
  frozen <- fit_warmup(2L)$adaptation$step_size
  expect_true(all(abs(frozen - 0.1) > 1e-6),
              info = sprintf("warmup 2: frozen step %s", paste(format(frozen, digits = 17), collapse = ", ")))
})

if (at_home()) local({
  # A coefficient its data barely inform (x4, sd 1e-9) at the default start.
  # A mass restart seeded from the gradient alone gave a coordinate whose
  # gradient happened to be near zero an inverse mass thousands of times its
  # posterior variance, so every later step was rejected and a later restart
  # reseeded from the same point: seed 19, chosen for each chain's own seeds,
  # leaves the second chain unmoved on every kept draw. Every chain moves on
  # most of its kept draws.
  set.seed(1011)
  n <- 200L
  df <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = 0.02 * rnorm(n), xb = runif(n))
  f <- sin(2 * pi * df$xb)
  df$y <- f + 2 * df$x1 - 1.5 * df$x2 + 0.5 * df$x3 + rnorm(n, 0, 0.5)
  df$x4 <- 1e-9 * rnorm(n)
  fit <- withCallingHandlers(
    stan4bart(y ~ x1 + x2 + x3 + x4 + bart(xb), df, offset = f, offset_type = "bart",
              prior = student_t(1, 0, 2.5, autoscale = FALSE), chains = 2L, warmup = 1000L,
              iter = 1100L, seed = 19L, cores = 1L, verbose = -1L,
              bart_args = list(n.trees = 75L)),
    warning = function(w) {
      if (startsWith(conditionMessage(w), "Some predictor variables are on very different scales"))
        invokeRestart("muffleWarning")
    })
  draws <- as.array(fit, pars = c("fixef", "sigma"))
  unmoved <- apply(draws, c(2L, 3L), function(v) mean(diff(v) == 0))
  expect_true(all(unmoved < 0.5),
              info = sprintf("share of kept draws unmoved: at most %.3g", max(unmoved)))
})

if (at_home()) local({
  # Precise data at the default start: n 2000, ten coefficients. Warmup 450
  # restarts the mass estimate at 50, 100 and 200. The frozen inverse mass of
  # each coefficient's coordinate is near that coordinate's posterior variance.
  # With noise sd 0.02, an estimate that keeps the start freezes it at tens to
  # hundreds of times that variance. With noise sd 1e-5 and no nonlinear
  # signal, a coordinate's posterior sd is about 3e-8, so its score exceeds the
  # early gradient clip at every draw; an estimate that kept clipping it after
  # the early window freezes it at tens of times that variance. With noise sd
  # 0.02 the check is on the median over coefficients and chains; with noise
  # sd 1e-5, where a single chain's ratio can stray across seeds and builds
  # while its draws stay right, it is on the smaller of the two chains'
  # medians. Either is about 1 to 2.5 at the tip and 34 and up for those
  # failures; the band is half to five times. Without the mass restarts both
  # cells fail (a median of 323 and 35.6); held to the two-sided bound in the
  # early window, the noise sd 1e-5 cell fails.
  cells <- list(list(noise = 0.02, signal = 1, seed = 3L, by_chain = FALSE),
                list(noise = 1e-5, signal = 0, seed = 4L, by_chain = TRUE))
  for (cell in cells) {
    set.seed(7)
    n <- 2000L
    K <- 10L
    x <- matrix(rnorm(n * K), n, K, dimnames = list(NULL, paste0("x", seq_len(K))))
    df <- data.frame(x, xb = runif(n))
    df$y <- c(x %*% rep(c(1, -1), length.out = K) + cell$signal * sin(2 * pi * df$xb) + rnorm(n, 0, cell$noise))
    fit <- stan4bart(as.formula(paste("y ~", paste(colnames(x), collapse = " + "), "+ bart(xb)")), df,
                     chains = 2L, warmup = 450L, iter = 900L, seed = cell$seed, cores = 1L, verbose = -1L,
                     bart_args = list(n.trees = 20L))
    coord_scale <- 2.5 * sd(df$y) / apply(x, 2L, sd)
    fixef <- extract(fit, "fixef", combine_chains = FALSE)[colnames(x), , , drop = FALSE]
    posterior_var <- apply(fixef, 1L, function(draws) var(c(draws))) / coord_scale^2
    ratio <- fit$adaptation$inv_mass[seq_len(K), , drop = FALSE] / posterior_var
    stat <- if (cell$by_chain) min(apply(ratio, 2L, median)) else median(ratio)
    expect_true(stat > 0.5 && stat < 5,
                info = sprintf("noise sd %g: frozen inverse mass / posterior variance: %s %.3g, range %.3g to %.3g",
                               cell$noise, if (cell$by_chain) "smaller chain median" else "median", stat,
                               min(ratio), max(ratio)))
  }
})

if (at_home()) local({
  # The mean of a factor's random intercepts trades with the forest's overall
  # level at no change in the likelihood. Started from uniform standardized
  # effects times a random scale, that mean began 9.7 and 19.4 out at seeds 5
  # and 9 here, where its posterior sd is about 0.13, and some chains ended
  # warmup still displaced. The effects start centered over the levels, so
  # after the first sweep the mean of each chain's intercepts is near zero: at
  # these settings, over 4000 chains of seeds 1001 to 2000, one exceeded 2
  # (3.49) and none exceeded 4.
  set.seed(7)
  n <- 500L
  x <- matrix(rnorm(2L * n), n, 2L, dimnames = list(NULL, c("x1", "x2")))
  df <- data.frame(x, xb = runif(n))
  df$g <- factor(sample.int(20L, n, TRUE), levels = 1:20)
  df$y <- c(x %*% c(1, -1) + sin(2 * pi * df$xb) + rnorm(20L, 0, 0.7)[df$g] + rnorm(n, 0, 0.1))
  for (seed in c(5L, 9L)) {
    level <- numeric(0)
    sweep <- 0L
    # the first four calls are each chain's first iteration, as above
    record_first <- function(draw) {
      pars <- draw$parameters
      if (sweep < 4L) level <<- c(level, mean(pars[startsWith(names(pars), "b.")]))
      sweep <<- sweep + 1L
      NULL
    }
    stan4bart(y ~ x1 + x2 + (1 | g) + bart(xb), df, chains = 4L, warmup = 10L, iter = 11L, seed = seed,
              cores = 1L, verbose = -1L, bart_args = list(n.trees = 25L),
              callback = record_first)
    expect_true(length(level) == 4L && all(abs(level) < 4),
                info = sprintf("seed %d: mean of the intercepts after the first sweep %s", seed,
                               paste(format(level, digits = 3), collapse = ", ")))
  }
})
