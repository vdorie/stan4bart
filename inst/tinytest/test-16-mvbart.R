# mvbart: multivariate BART by composition (correlated outcomes / SUR)

# ---------------------------------------------------------------------------
# helpers (also used by the at_home statistical checks)
# ---------------------------------------------------------------------------
cov2rho <- function(S) S[1L, 2L] / sqrt(S[1L, 1L] * S[2L, 2L])
riwishart <- function(df, Psi) solve(rWishart(1L, df, solve(Psi))[, , 1L])
ci <- function(z) unname(quantile(z, c(0.025, 0.975)))

simSUR <- function(n, rho, s1 = 1.0, s2 = 1.3, p = 3L, seed = 1L) {
  set.seed(seed)
  X <- matrix(runif(n * p), n, p)
  colnames(X) <- paste0("x", seq_len(p))
  B <- matrix(c(1.5, -1.0, 0.7, -0.6, 1.1, -0.9), p, 2L)
  Sig <- matrix(c(s1^2, rho * s1 * s2, rho * s1 * s2, s2^2), 2L, 2L)
  E <- matrix(rnorm(n * 2L), n, 2L) %*% chol(Sig)
  list(X = as.data.frame(X), Y = X %*% B + E, rho = rho)
}

# ---------------------------------------------------------------------------
# (c) shape / finiteness gates on a small, fast fit  (always run)
# ---------------------------------------------------------------------------
d <- simSUR(150L, 0.7, seed = 11L)
df <- data.frame(y1 = d$Y[, 1L], y2 = d$Y[, 2L], d$X)
tr <- 1:120; te <- 121:150

fit <- mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ],
              test = df[te, c("x1", "x2", "x3")],
              n.samples = 120L, n.burn = 50L, n.chains = 2L,
              n.trees = 30L, seed = 42L)

# object class and dimensions
expect_inherits(fit, "mvbartFit")
expect_equal(dim(fit$Sigma), c(2L, 2L, 120L, 2L))
expect_equal(dim(fit$train), c(120L, 2L, 120L, 2L))
expect_equal(dim(fit$test),  c(30L, 2L, 120L, 2L))
expect_equal(dim(fit$mMax),  c(120L, 2L))
expect_equal(fit$outcome.names, c("y1", "y2"))

# everything finite
expect_true(all(is.finite(fit$Sigma)))
expect_true(all(is.finite(fit$train)))
expect_true(all(is.finite(fit$test)))
expect_true(all(is.finite(fit$mMax)))

# the R-hats: each outcome's residual sd and fit, stored, and printed by
# summary on one line, as values like stan4bart's
expect_equal(names(fit$mixing), c("y1 sd", "y2 sd", "y1 fit", "y2 fit"))
expect_true(all(is.finite(fit$mixing)))
split_rhat <- stan4bart:::split_rhat
expect_equal(fit$mixing[["y2 sd"]], split_rhat(sqrt(fit$Sigma[2L, 2L, , ])))
rmse_y1 <- sqrt(colMeans((matrix(fit$train[, 1L, , ], 120L) - fit$y[, 1L])^2))
expect_equal(fit$mixing[["y1 fit"]], split_rhat(matrix(rmse_y1, 120L, 2L)))
local({
  s <- summary(fit)
  expect_inherits(s, "summary.mvbartFit")
  out <- capture.output(print(s))
  expect_equal(grep("^R-hat: ", out, value = TRUE),
               stan4bart:::format_mixing(fit$mixing)[1L])
  # a planted disagreement is printed as a value, with no star and no key
  moved <- fit
  moved$Sigma[1L, 1L, , 1L] <- moved$Sigma[1L, 1L, , 1L] + 5
  moved$mixing <- stan4bart:::mvbart_mixing(moved$Sigma, moved$train, moved$y, moved$outcome.names)
  expect_true(moved$mixing[["y1 sd"]] > 1.1)
  out <- capture.output(print(summary(moved)))
  expect_true(grepl(sprintf("y1 sd %.2f,", moved$mixing[["y1 sd"]]),
                    grep("^R-hat: ", out, value = TRUE), fixed = TRUE))
  expect_false(any(grepl("\\*|over 1", out)))
  # a failure computing a quantity leaves it NA with the reason, the others stand
  bad <- stan4bart:::mvbart_mixing(fit$Sigma, fit$train[, 1L, , , drop = FALSE], fit$y, fit$outcome.names)
  expect_equal(names(bad), c("y1 sd", "y2 sd", "y1 fit", "y2 fit"))
  expect_true(is.na(bad[["y2 fit"]]))
  expect_true(nzchar(attr(bad, "reasons")[["y2 fit"]]))
  expect_equal(bad[c("y1 sd", "y2 sd", "y1 fit")], fit$mixing[c("y1 sd", "y2 sd", "y1 fit")])
  moved$mixing <- bad
  expect_true(any(grepl("^NA: could not be checked \\(.+\\)$", capture.output(print(summary(moved))))))
})

# every Sigma draw is symmetric and positive definite
S11 <- fit$Sigma[1L, 1L, , ]; S22 <- fit$Sigma[2L, 2L, , ]
S12 <- fit$Sigma[1L, 2L, , ]; S21 <- fit$Sigma[2L, 1L, , ]
expect_equal(S12, S21)
expect_true(all(S11 > 0) && all(S22 > 0))
expect_true(all(S11 * S22 - S12^2 > 0))            # positive determinant

# scale-drift diagnostic stays well anchored (< 1 means no rescale needed)
expect_true(max(fit$mMax) < 1.0)

# the prior's record: the half-t, df 2 and quant 0.9 by default; sigest is
# dbarts's own, bart()'s on the same outcome; each A puts P(sd_k < sigest_k) at
# quant under the half-t, in closed form
expect_identical(fit$prior$dist, "half_t")
expect_equal(fit$prior$df, 2)
expect_equal(fit$prior$quant, 0.9)
for (k in 1:2) {
  b <- dbarts::bart(df[tr, c("x1", "x2", "x3")], df[tr, k], n.samples = 1L, n.burn = 0L,
                    n.chains = 1L, verbose = FALSE, seed = 1L)
  expect_equal(fit$prior$sigest[[k]], b$sigest)
}
expect_equal(names(fit$prior$sigest), c("y1", "y2"))
expect_equal(fit$prior$sigest.fallback, c(y1 = FALSE, y2 = FALSE))
expect_equal(fit$prior$A, fit$prior$sigest / qt(0.95, 2))
expect_equal(2 * pt(fit$prior$sigest / fit$prior$A, 2) - 1, c(y1 = 0.9, y2 = 0.9))

# a given sigest and quant reach the scales; with more predictors than rows
# dbarts falls back to the outcome's sd, recorded per outcome
local({
  f <- mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 2L, n.burn = 1L,
              n.chains = 1L, n.trees = 3L, seed = 5L,
              prior = half_t(quant = 0.75, df = 3), sigest = c(0.5, 2))
  expect_equal(f$prior$A, c(y1 = 0.5, y2 = 2) / qt(0.875, 3))
  wide <- data.frame(y1 = rnorm(6), y2 = rnorm(6), matrix(runif(6 * 8), 6, 8))
  f <- mvbart(cbind(y1, y2) ~ ., data = wide, n.samples = 2L, n.burn = 1L,
              n.chains = 1L, n.trees = 3L, seed = 5L)
  expect_equal(f$prior$sigest.fallback, c(y1 = TRUE, y2 = TRUE))
  expect_equal(f$prior$sigest, c(y1 = sd(wide$y1), y2 = sd(wide$y2)))
})
# the inverse-Wishart takes bart()'s sigdf of 3 by default, and each variance's
# scale puts P(sd_k < sigest_k) at quant under its scaled inverse chi-square
local({
  fitIW <- function(...)
    mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 2L, n.burn = 1L,
           n.chains = 1L, n.trees = 3L, seed = 5L, sigest = c(0.5, 2), prior = inv_wishart(...))
  f <- fitIW()
  expect_identical(f$prior$dist, "inv_wishart")
  expect_equal(f$prior$df, 3)
  expect_equal(f$prior$quant, 0.9)
  expect_null(f$prior$A)
  expect_equal(f$prior$scale, c(y1 = 0.25, y2 = 4) * qchisq(0.1, 3))
  expect_equal(pchisq(f$prior$scale / f$prior$sigest^2, 3, lower.tail = FALSE), c(y1 = 0.9, y2 = 0.9))
  f <- fitIW(df = 5, quant = 0.75)
  expect_equal(pchisq(f$prior$scale / f$prior$sigest^2, 5, lower.tail = FALSE), c(y1 = 0.75, y2 = 0.75))
})
# the prior is a constructor, read inside the argument with nothing attached;
# a plain list, the settings' spelling before the constructors, and a name are
# refused naming them
fitPrior <- function(prior)
  eval(bquote(mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 2L,
                     n.burn = 1L, n.chains = 1L, n.trees = 3L, seed = 5L, prior = .(prior))))
for (bad in list(list(type = "inverse.wishart"), list(df = 3, quant = 0.9), list(),
                 "inverse.wishart", c(type = "inverse.wishart"), list(dist = "wishart"), 1))
  expect_error(fitPrior(bad), "'prior' must be half_t() or inv_wishart(), as in prior = inv_wishart(df = 3)",
               fixed = TRUE, info = deparse(bad))
for (bad in list(quote(half_t(df = 0)), quote(inv_wishart(df = c(2, 3))), quote(half_t(df = NA)),
                 quote(inv_wishart(df = "3"))))
  expect_error(fitPrior(bad), paste0(as.character(bad[[1L]]), "() needs 'df' a positive number"),
               fixed = TRUE, info = deparse(bad))
for (bad in list(quote(half_t(quant = 1)), quote(inv_wishart(quant = 0)), quote(half_t(quant = c(0.5, 0.9)))))
  expect_error(fitPrior(bad), paste0(as.character(bad[[1L]]), "() needs 'quant' a number between 0 and 1"),
               fixed = TRUE, info = deparse(bad))
# NULL is half_t(), and each constructor's defaults are its own
expect_identical(fitPrior(NULL)$train, fitPrior(quote(half_t()))$train)
# NULL is the argument left out: the whole fit is the same
local({
  absent <- mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 2L,
                   n.burn = 1L, n.chains = 1L, n.trees = 3L, seed = 5L)
  given <- fitPrior(NULL)
  for (part in c("Sigma", "train", "prior")) expect_identical(given[[part]], absent[[part]], info = part)
})
expect_identical(fitPrior(NULL)$train, fitPrior(quote(half_t(df = 2, quant = 0.9)))$train)
expect_identical(fitPrior(quote(inv_wishart()))$train,
                 fitPrior(quote(inv_wishart(df = 3, quant = 0.9)))$train)
expect_false(identical(fitPrior(quote(inv_wishart()))$train, fitPrior(NULL)$train))
# a constructor passed on through a wrapper's dots resolves where it was written,
# and a caller's own value named for one is not taken for it
wrapper <- function(...) mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 2L,
                                n.burn = 1L, n.chains = 1L, n.trees = 3L, seed = 5L, ...)
expect_identical(wrapper(prior = inv_wishart(df = 4))$train,
                 fitPrior(quote(inv_wishart(df = 4)))$train)
local({
  dd <- 4
  expect_identical(wrapper(prior = inv_wishart(df = dd))$train,
                   fitPrior(quote(inv_wishart(df = 4)))$train)
  inv_wishart <- stan4bart:::half_t(df = 3)
  expect_identical(wrapper(prior = inv_wishart)$prior$dist, "half_t")
  # a call that names no frame of the stack, do.call() given an environment,
  # leaves the reference to the dots unresolved: the argument is read as the
  # promise holds it
  expect_identical(do.call(wrapper, list(prior = quote(inv_wishart(df = 4))), envir = new.env())$train,
                   fitPrior(quote(inv_wishart(df = 4)))$train)
})
for (bad in list(1, c(1, -1), c(1, NA), "a"))
  expect_error(mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 2L,
                      n.burn = 1L, n.chains = 1L, n.trees = 3L, seed = 5L, sigest = bad),
               "'sigest' must be NULL or 2 positive numbers")

# The exact gate of the prior: the covariance update run with no rows must keep
# the prior, so each sd lies below its sigest with probability quant (the
# half-t's) and, at df 2, each correlation is uniform on (-1, 1) (Huang and
# Wand, Properties 2 and 4). Holding a fixed breaks the first; a wrong a-step
# moves both. 20000 sweeps thinned by 10; the indicator's standard error is
# from the thinned draws' effective size. An update that stops, as a singular
# scale does, is a named failure.
ess <- function(x) {
  n <- length(x)
  if (var(x) == 0) return(n)
  rho <- acf(x, lag.max = min(n - 1L, 200L), plot = FALSE)$acf[-1L]
  cut <- which(rho <= 0)[1L]
  if (!is.na(cut)) rho <- rho[seq_len(cut - 1L)]
  n / (1 + 2 * sum(rho))
}
local({
  oldSeed <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (is.null(oldSeed)) rm(".Random.seed", envir = .GlobalEnv)
          else assign(".Random.seed", oldSeed, envir = .GlobalEnv))
  set.seed(20261203L)
  draw_covariance <- stan4bart:::mvbart_draw_covariance
  for (q in 2:3) {
    sigest <- c(0.3, 5, 1.2)[seq_len(q)]
    prior <- list(dist = "half_t", df = 2, quant = 0.9, A = sigest / qt(0.95, 2))
    E <- matrix(0.0, 0L, q)
    cov <- list(a = 2 / prior$A^2)
    n.draws <- 20000L
    sds <- matrix(0.0, n.draws %/% 10L, q)
    cors <- matrix(0.0, n.draws %/% 10L, q * (q - 1L) / 2L)
    ok <- tryCatch({
      for (it in seq_len(n.draws)) {
        cov <- draw_covariance(E, cov, prior)
        if (it %% 10L == 0L) {
          sds[it %/% 10L, ] <- sqrt(diag(cov$Sigma))
          R <- cov2cor(cov$Sigma)
          cors[it %/% 10L, ] <- R[upper.tri(R)]
        }
      }
      TRUE
    }, error = function(e) conditionMessage(e))
    expect_true(isTRUE(ok), info = sprintf("q = %d: the update stopped: %s", q, ok))
    if (!isTRUE(ok)) next
    for (k in seq_len(q)) {
      below <- as.numeric(sds[, k] < sigest[k])
      se <- sqrt(0.9 * 0.1 / ess(below))
      expect_true(abs(mean(below) - 0.9) < 4 * se,
                  info = sprintf("q = %d: P(sd_%d < sigest) = %.3f, se %.4f", q, k, mean(below), se))
    }
    for (j in seq_len(ncol(cors))) {
      p <- suppressWarnings(ks.test(cors[, j], "punif", -1, 1)$p.value)
      expect_true(p > 0.001, info = sprintf("q = %d: correlation %d KS p = %.4f", q, j, p))
    }
  }
})

# The exact gate of the inverse-Wishart: with no rows each draw is the prior's
# own, independent of the last, so each sd lies below its sigest with
# probability quant and each correlation r has density proportional to
# (1 - r^2)^((df - 2) / 2), (1 + r) / 2 being Beta(df / 2, df / 2) (Barnard,
# McCulloch and Meng, 2000, eq. 7); at the default df 3 and at df 5 with quant
# 0.75. At q = 1 the variance is bart()'s sigma prior, df sigest^2 rawScale /
# chisq(df) with rawScale = qchisq(1 - quant, df) / df as dbarts calibrates it,
# checked against draws of that formula. A wrong scale, df or quantile moves
# the first reading; a scale that is not diagonal, the second.
local({
  oldSeed <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (is.null(oldSeed)) rm(".Random.seed", envir = .GlobalEnv)
          else assign(".Random.seed", oldSeed, envir = .GlobalEnv))
  set.seed(20261210L)
  for (setting in list(list(q = 2L, df = 3, quant = 0.9), list(q = 3L, df = 3, quant = 0.9),
                       list(q = 2L, df = 5, quant = 0.75), list(q = 1L, df = 3, quant = 0.9))) {
    q <- setting$q; df <- setting$df; quant <- setting$quant
    sigest <- c(0.3, 5, 1.2)[seq_len(q)]
    Y <- matrix(rnorm(20L * q), 20L, q, dimnames = list(NULL, paste0("y", seq_len(q))))
    prior <- stan4bart:::mvbart_covariance_prior(stan4bart:::inv_wishart(df, quant),
                                                 sigest, Y, data.frame(x = runif(20L)), colnames(Y))
    E <- matrix(0.0, 0L, q)
    n.draws <- 20000L
    draws <- replicate(n.draws, stan4bart:::mvbart_draw_covariance(E, NULL, prior)$Sigma)
    dim(draws) <- c(q, q, n.draws)
    label <- sprintf("inverse-Wishart, q = %d, df %g, quant %g", q, df, quant)
    for (k in seq_len(q)) {
      below <- mean(sqrt(draws[k, k, ]) < sigest[k])
      se <- sqrt(quant * (1 - quant) / n.draws)
      expect_true(abs(below - quant) < 4 * se,
                  info = sprintf("%s: P(sd_%d < sigest) = %.4f, se %.4f", label, k, below, se))
    }
    if (q > 1L) for (j in seq_len(q - 1L)) for (k in (j + 1L):q) {
      r <- draws[j, k, ] / sqrt(draws[j, j, ] * draws[k, k, ])
      p <- suppressWarnings(ks.test((1 + r) / 2, "pbeta", df / 2, df / 2)$p.value)
      expect_true(p > 0.001, info = sprintf("%s: correlation %d-%d KS p = %.4f", label, j, k, p))
    }
    if (q == 1L) {
      rawScale <- qchisq(1 - quant, df) / df
      bart <- df * sigest^2 * rawScale / rchisq(n.draws, df)
      p <- suppressWarnings(ks.test(draws[1L, 1L, ], bart)$p.value)
      expect_true(p > 0.001, info = sprintf("%s: against bart()'s sigma prior, KS p = %.4f", label, p))
      expect_equal(prior$scale, df * sigest^2 * rawScale, check.attributes = FALSE)
    }
  }
})

# a univariate response is rejected
expect_error(mvbart(y1 ~ x1 + x2 + x3, data = df[tr, ],
                    n.samples = 10L, n.burn = 5L, n.chains = 1L),
             "multivariate")

# seed: one integer reproduces bitwise, two differ, and the caller's generator
# is left where it was; NULL, the default, runs from R's generator, so
# set.seed() before two unseeded fits gives the same fit; NA, a non-integer and
# two numbers are refused, naming NULL
fitSeed <- function(...)
  mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ],
         n.samples = 40L, n.burn = 20L, n.chains = 2L, n.trees = 25L, ...)
fit.a <- fitSeed(seed = 99L)
fit.b <- fitSeed(seed = 99)
fit.c <- fitSeed(seed = 100L)
expect_identical(fit.a$Sigma, fit.b$Sigma)
expect_identical(fit.a$train, fit.b$train)
expect_false(identical(fit.a$Sigma, fit.c$Sigma))
set.seed(3L); u <- runif(1L)
set.seed(3L); invisible(fitSeed(seed = 99L)); expect_identical(runif(1L), u)

set.seed(7L); fit.d <- fitSeed()
set.seed(7L); fit.e <- fitSeed(seed = NULL)
expect_identical(fit.d$Sigma, fit.e$Sigma)
expect_identical(fit.d$train, fit.e$train)
expect_false(identical(fitSeed()$Sigma, fit.d$Sigma))
for (bad in list(NA, NA_integer_, "a", c(1, 2), 1.5, Inf))
  expect_error(fitSeed(seed = bad), "'seed' must be NULL or one integer", fixed = TRUE)

# rows: a row missing a predictor is kept, as bart() keeps it, and one missing
# an outcome is dropped and recorded as "exclude"; na.omit drops both. A test
# row missing a value is predicted in a column that had missing values in
# training and refused, naming the column, in one that had none, unless the
# na.action drops it
local({
  set.seed(4L)
  d80 <- data.frame(x1 = rnorm(80L), x2 = rnorm(80L))
  d80$y1 <- d80$x1 + rnorm(80L)
  d80$y2 <- d80$x2 + 0.5 * d80$y1 + rnorm(80L)
  d80$x1[1:5] <- NA
  fitRows <- function(data, ...)
    mvbart(cbind(y1, y2) ~ x1 + x2, data, n.samples = 3L, n.burn = 2L, n.chains = 1L,
           n.trees = 5L, seed = 1L, ...)
  f <- fitRows(d80)
  expect_equal(dim(f$train)[1L], 80L)
  expect_null(f$na.action)
  f <- fitRows(d80, na.action = na.omit)
  expect_equal(dim(f$train)[1L], 75L)
  expect_inherits(f$na.action, "omit")

  d80$y2[10L] <- NA
  f <- fitRows(d80)
  expect_equal(dim(f$train)[1L], 79L)
  expect_inherits(f$na.action, "exclude")
  expect_equal(as.vector(f$na.action), 10L)
  # fitted and residuals come back on the 80 rows given, the excluded row NA
  # in both columns, under the default as under na.exclude
  for (f in list(f, fitRows(d80, na.action = na.exclude))) {
    dropped <- as.vector(f$na.action)
    expect_equal(dim(f$train)[1L], 80L - length(dropped))
    for (x in list(fitted(f), fitted(f, "ppd"), residuals(f))) {
      expect_equal(dim(x), c(80L, 2L))
      expect_true(all(is.na(x[dropped, ])))
      expect_false(anyNA(x[-dropped, ]))
    }
    expect_equal(unname(residuals(f)[-dropped, ]),
                 unname(as.matrix(d80[-dropped, c("y1", "y2")]) - fitted(f)[-dropped, ]))
  }
  f <- fitRows(d80, na.action = na.omit)
  expect_equal(dim(fitted(f)), c(74L, 2L))
  expect_equal(dim(residuals(f)), c(74L, 2L))

  te <- d80[c(1L, 20L, 30L, 40L), c("x1", "x2")]
  f <- fitRows(d80, test = te)
  expect_equal(dim(f$test)[1L], 4L)
  expect_true(all(is.finite(f$test)))
  te$x2[3L] <- NA
  expect_error(fitRows(d80, test = te), "'x2'")
  omitted <- fitRows(d80, test = te, na.action = na.omit)
  expect_equal(dim(omitted$test)[1L], 2L)
  # na.exclude drops the same rows and returns each as a row of NA
  excluded <- fitRows(d80, test = te, na.action = na.exclude)
  expect_equal(dim(excluded$test)[1L], 4L)
  # the positions are asserted by mask, so a misplaced row fails here by name
  naRows <- which(apply(is.na(excluded$test), 1L, all))
  expect_equal(naRows, c(1L, 3L))
  expect_false(anyNA(excluded$test[-naRows, , , ]))
  expect_identical(excluded$test[-naRows, , , , drop = FALSE], omitted$test)
  expect_equal(dim(fitted(excluded, sample = "test")), c(4L, 2L))
  expect_equal(which(is.na(fitted(excluded, sample = "test")[, 1L])), c(1L, 3L))
  # a padded row draws no noise: the kept rows' ppd is the na.omit fit's, at
  # the same seed
  set.seed(8L)
  ppdOmit <- extract(omitted, "ppd", sample = "test")
  set.seed(8L)
  ppdExcl <- extract(excluded, "ppd", sample = "test")
  expect_equal(which(apply(is.na(ppdExcl), 1L, all)), c(1L, 3L))
  expect_identical(ppdExcl[-naRows, , , drop = FALSE], ppdOmit)
})

# trees and samplers: under keepTrees each outcome's sampler, one per chain,
# holds the sampling draws' forests and none of burn-in's, so its prediction at
# the training rows is the stored fit, draw for draw, and after a reload too;
# varcount is each draw's split count per predictor; keeping the trees moves no
# draw; without them the fit keeps no sampler
local({
  fitKept <- mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], test = df[te, c("x1", "x2", "x3")],
                    n.samples = 12L, n.burn = 9L, n.chains = 2L, n.trees = 10L, seed = 3L,
                    bart_args = list(keepTrees = TRUE))
  fitNot <- mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], test = df[te, c("x1", "x2", "x3")],
                   n.samples = 12L, n.burn = 9L, n.chains = 2L, n.trees = 10L, seed = 3L)
  expect_identical(fitKept$Sigma, fitNot$Sigma)
  expect_identical(fitKept$train, fitNot$train)
  expect_identical(fitKept$test, fitNot$test)
  expect_null(fitNot$samplers)
  expect_equal(dim(fitKept$samplers), c(2L, 2L))
  expect_equal(dimnames(fitKept$samplers), list(c("y1", "y2"), c("chain:1", "chain:2")))
  expect_equal(dim(fitKept$varcount), c(3L, 2L, 12L, 2L))
  expect_equal(dimnames(fitKept$varcount)$predictor, c("x1", "x2", "x3"))
  x <- df[tr, c("x1", "x2", "x3")]
  reloaded <- unserialize(serialize(fitKept, NULL))
  for (k in 1:2) for (chain in 1:2) {
    sampler <- fitKept$samplers[[k, chain]]
    trees <- sampler$getTrees()
    expect_equal(sort(unique(trees$sample)), 1:12)
    expect_equal(sampler$predict(x, offset.test = rep(0, nrow(x))), unname(fitKept$train[, k, , chain]),
                 tolerance = 1e-10)
    expect_equal(reloaded$samplers[[k, chain]]$predict(x, offset.test = rep(0, nrow(x))),
                 unname(fitKept$train[, k, , chain]), tolerance = 1e-10)
    splits <- trees[trees$var > 0L, ]
    counts <- vapply(1:12, function(s) tabulate(splits$var[splits$sample == s], 3L), integer(3L))
    expect_equal(unname(fitKept$varcount[, k, , chain]), counts)
  }

  # predict: at the training rows it is each sampling draw's stored fit, at the
  # test rows the fit's test draws, and the same after a reload; without kept
  # trees it refuses, naming bart_args, and without new data it is extract
  expect_equal(predict(fitKept, x), extract(fitKept), tolerance = 1e-10)
  expect_equal(predict(fitKept, x, combine_chains = FALSE), fitKept$train, tolerance = 1e-10)
  expect_equal(predict(fitKept, df[te, ]), extract(fitKept, sample = "test"), tolerance = 1e-10)
  expect_equal(predict(reloaded, df[te, ]), extract(fitKept, sample = "test"), tolerance = 1e-10)
  expect_error(predict(fitNot, x), "bart_args = list(keepTrees = TRUE)", fixed = TRUE)
  expect_error(extract(fitNot, "trees"), "bart_args = list(keepTrees = TRUE)", fixed = TRUE)
  expect_identical(predict(fitNot), extract(fitNot))

  # shapes: observations x outcomes x draws, chains stacked or kept last
  draws <- "iterations:chains"
  for (type in c("ev", "ppd")) {
    expect_equal(dim(extract(fitKept, type)), c(120L, 2L, 24L))
    expect_equal(names(dimnames(extract(fitKept, type))), c("observation", "outcome", draws))
    expect_equal(dimnames(extract(fitKept, type))$outcome, c("y1", "y2"))
    expect_equal(dim(extract(fitKept, type, "test")), c(30L, 2L, 24L))
    expect_equal(dim(extract(fitKept, type, combine_chains = FALSE)), c(120L, 2L, 12L, 2L))
    expect_equal(dim(predict(fitKept, df[te, ], type)), c(30L, 2L, 24L))
  }
  expect_error(extract(mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 2L,
                              n.burn = 1L, n.chains = 1L, n.trees = 3L, seed = 5L), sample = "test"),
               "no test rows")
  expect_equal(dim(extract(fitKept, "sigma")), c(2L, 24L))
  expect_equal(dimnames(extract(fitKept, "sigma"))$outcome, c("y1", "y2"))
  expect_equal(dim(extract(fitKept, "sigma", combine_chains = FALSE)), c(2L, 12L, 2L))
  expect_equal(extract(fitKept, "sigma")[2L, ], sqrt(as.vector(fitKept$Sigma[2L, 2L, , ])))
  for (type in c("Sigma", "cor")) {
    expect_equal(dim(extract(fitKept, type)), c(2L, 2L, 24L))
    expect_equal(dim(extract(fitKept, type, combine_chains = FALSE)), c(2L, 2L, 12L, 2L))
  }
  expect_equal(extract(fitKept, "cor")[1L, 2L, ],
               as.vector(fitKept$Sigma[1L, 2L, , ] /
                         sqrt(fitKept$Sigma[1L, 1L, , ] * fitKept$Sigma[2L, 2L, , ])))
  expect_equal(extract(fitKept, "cor")[2L, 2L, ], rep(1, 24L))
  expect_equal(dim(extract(fitKept, "varcount")), c(3L, 2L, 24L))
  expect_equal(dimnames(extract(fitKept, "varcount"))[1:2],
               list(predictor = c("x1", "x2", "x3"), outcome = c("y1", "y2")))

  # fitted is the mean of the matching extract, averaged last
  expect_equal(fitted(fitKept), apply(extract(fitKept), 1:2, mean))
  expect_equal(dimnames(fitted(fitKept))$outcome, c("y1", "y2"))
  expect_equal(fitted(fitKept, sample = "test"), apply(fitKept$test, 1:2, mean))
  expect_equal(fitted(fitKept, "sigma"), c(y1 = mean(sqrt(fitKept$Sigma[1L, 1L, , ])),
                                           y2 = mean(sqrt(fitKept$Sigma[2L, 2L, , ]))))
  expect_equal(fitted(fitKept, "Sigma"), apply(fitKept$Sigma, 1:2, mean), check.attributes = FALSE)
  expect_equal(dimnames(fitted(fitKept, "Sigma")), list(c("y1", "y2"), c("y1", "y2")))
  expect_equal(fitted(fitKept, "cor"), apply(extract(fitKept, "cor"), 1:2, mean),
               check.attributes = FALSE)
  expect_equal(dimnames(fitted(fitKept, "cor")), list(c("y1", "y2"), c("y1", "y2")))
  expect_equal(fitted(fitKept, "varcount"), apply(fitKept$varcount, 1:2, mean))
  expect_equal(residuals(fitKept), fitKept$y - fitted(fitKept))

  # the mean correlation is the mean of each draw's, not that of the mean Sigma
  planted <- fitKept
  planted$Sigma <- array(c(1, 0.9, 0.9, 1, 100, 0, 0, 1), c(2L, 2L, 2L, 1L),
                         dimnames = dimnames(fitKept$Sigma[, , 1:2, 1L, drop = FALSE]))
  expect_equal(fitted(planted, "cor")[1L, 2L], 0.45)
  expect_true(abs(fitted(planted, "cor")[1L, 2L] - cov2cor(fitted(planted, "Sigma"))[1L, 2L]) > 0.3)

  # trees: outcome and chain columns first, the chain always present
  trees <- extract(fitKept, "trees")
  expect_equal(names(trees)[1:3], c("outcome", "chain", "sample"))
  expect_equal(levels(trees$outcome), c("y1", "y2"))
  expect_equal(nrow(trees), sum(vapply(fitKept$samplers, function(s) nrow(s$getTrees()), 0L)))
  expect_equal(unique(extract(fitKept, "trees", chainNums = 2L)$chain), 2L)
  expect_equal(unique(extract(fitKept, "trees", sampleNums = 3L)$sample), 3L)
  one <- mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 3L, n.burn = 1L,
                n.chains = 1L, n.trees = 3L, seed = 5L, bart_args = list(keepTrees = TRUE))
  expect_equal(names(extract(one, "trees"))[1:2], c("outcome", "chain"))
  expect_equal(unique(extract(one, "trees")$chain), 1L)
})

# ppd: one joint N_q(0, Sigma) draw per posterior draw and row, Sigma that
# draw's own, chain by chain. Four planted draws, two per chain, with distinct
# covariances; over 4000 rows each draw's sample covariance entry lies within 4
# standard errors, sigma_j sigma_k sqrt((1 + rho_jk^2) / 4000), of its own
# draw's, so noise taken from another draw or chain, or without the
# correlation, fails
local({
  S <- list(matrix(c(1, 0.9, 0.9, 1), 2L), matrix(c(1, -0.9, -0.9, 1), 2L),
            matrix(c(25, 0, 0, 0.04), 2L), matrix(c(4, 1.9, 1.9, 1), 2L))
  planted <- structure(list(train = array(0.0, c(4000L, 2L, 2L, 2L)),
                            Sigma = array(unlist(S), c(2L, 2L, 2L, 2L))),
                       class = "mvbartFit")
  set.seed(18L)
  e <- extract(planted, "ppd", combine_chains = FALSE)
  for (chain in 1:2) for (s in 1:2) {
    Ss <- S[[2L * (chain - 1L) + s]]
    C <- crossprod(e[, , s, chain]) / 4000
    se <- sqrt(outer(diag(Ss), diag(Ss)) * (1 + cov2cor(Ss)^2) / 4000)
    expect_true(all(abs(C - Ss) < 4 * se),
                info = sprintf("draw %d chain %d: %s", s, chain, paste(round(C, 3), collapse = " ")))
  }
})

# rows on predict: a new row missing a value in a column that had missing values
# in training is predicted; one missing in a column that had none is refused,
# naming the column; under na.action = na.omit that row is dropped
local({
  set.seed(5L)
  d <- data.frame(x1 = rnorm(60L), x2 = rnorm(60L))
  d$y1 <- d$x1 + rnorm(60L)
  d$y2 <- d$x2 + rnorm(60L)
  d$x1[1:4] <- NA
  f <- mvbart(cbind(y1, y2) ~ x1 + x2, d, n.samples = 4L, n.burn = 2L, n.chains = 1L,
              n.trees = 5L, seed = 1L, bart_args = list(keepTrees = TRUE))
  new <- data.frame(x1 = c(NA, 0.5, 1), x2 = c(0, 0.2, -1))
  expect_true(all(is.finite(predict(f, new))))
  expect_equal(dim(predict(f, new)), c(3L, 2L, 4L))
  new$x2[2L] <- NA
  expect_error(predict(f, new), "'x2'")
  # na.omit drops every row missing a value, the one taken above too
  kept <- predict(f, new, na.action = na.omit)
  expect_equal(dim(kept), c(1L, 2L, 4L))
  expect_equal(kept[1L, , ], predict(f, new[3L, ])[1L, , ])
  # na.exclude drops them too and returns each as a row of NA, as predict.bart
  # does, in every type and chain layout
  excluded <- predict(f, new, na.action = na.exclude)
  expect_equal(dim(excluded), c(3L, 2L, 4L))
  naRows <- which(apply(is.na(excluded), 1L, all))
  expect_equal(naRows, c(1L, 2L))
  expect_equal(excluded[-naRows, , ], kept[1L, , ])
  set.seed(6L)
  ppd <- predict(f, new, type = "ppd", combine_chains = FALSE, na.action = na.exclude)
  expect_equal(dim(ppd), c(3L, 2L, 4L, 1L))
  expect_equal(which(apply(is.na(ppd), 1L, all)), c(1L, 2L))
  expect_false(anyNA(ppd[-which(apply(is.na(ppd), 1L, all)), , , ]))
  # the padded rows draw no noise: the kept row's ppd is the na.omit result's
  # at the same seed
  set.seed(6L)
  ppdOmit <- predict(f, new, type = "ppd", combine_chains = FALSE, na.action = na.omit)
  expect_identical(ppd[-which(apply(is.na(ppd), 1L, all)), , , , drop = FALSE], ppdOmit)
})

# directional sanity: strongly positively correlated data -> positive rho
S <- fit$Sigma
rho.draws <- S[1L, 2L, , ] / sqrt(S[1L, 1L, , ] * S[2L, 2L, , ])
expect_true(mean(rho.draws) > 0.3)


# ---------------------------------------------------------------------------
# (a) SUR-oracle recovery + (b) value case  (heavier; local only)
# ---------------------------------------------------------------------------
if (at_home()) {
  # A linear-SUR Gibbs sampler under the same prior, given the linear truth:
  # coefficients flat (a small ridge), then Sigma and a from conditionals
  # written here, apart from the package's
  oracleSUR <- function(Y, X, A, df = 2, ndraw = 3000L, nburn = 300L, kappa = 1e-4) {
    Y <- as.matrix(Y); Xd <- cbind(1.0, as.matrix(X))
    n <- nrow(Y); q <- ncol(Y); pp <- ncol(Xd)
    XtX <- crossprod(Xd) + kappa * diag(pp)
    L <- chol(solve(XtX)); Bhat <- solve(XtX, crossprod(Xd, Y))
    Sig <- crossprod(Y - Xd %*% Bhat) / n; a <- 2 / A^2
    out <- numeric(ndraw)
    for (it in seq_len(nburn + ndraw)) {
      B <- Bhat + t(L) %*% matrix(rnorm(pp * q), pp, q) %*% chol(Sig)
      E <- Y - Xd %*% B
      Sig <- riwishart(df + q - 1 + n, 2 * df * diag(1 / a, q) + crossprod(E))
      a <- 1 / rgamma(q, (df + q) / 2, rate = df * diag(solve(Sig)) + 1 / A^2)
      if (it > nburn) out[it - nburn] <- cov2rho(Sig)
    }
    out
  }

  # (a) rho recovered at rho in {0, 0.5, 0.9} at the scales above, and at 0.5
  #     with the residual sd scaled by 0.05, where the trees explain nearly all
  #     of each outcome and holding a fixed moves rho from about 0.56 to 0.13:
  #     agrees with the oracle and lands within a band of the truth. There the
  #     forests' misfits, at the same rows, are a visible share of each residual
  #     and correlate, so the composition reads rho near 0.6 against the
  #     oracle's 0.5; its band is 0.2, against 0.43 with a held fixed
  for (cell in list(c(0.0, 1, 0.05), c(0.5, 1, 0.05), c(0.9, 1, 0.05), c(0.5, 0.05, 0.2))) {
    rho <- cell[1L]; scale <- cell[2L]; band <- cell[3L]
    d <- simSUR(350L, rho, s1 = scale, s2 = 1.3 * scale, seed = 100L + round(100 * rho))
    Y <- cbind(y1 = d$Y[, 1L], y2 = d$Y[, 2L])
    df <- data.frame(Y, d$X)

    fit <- mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df,
                  n.samples = 350L, n.burn = 150L, n.chains = 1L,
                  n.trees = 60L, seed = 7L)
    S <- fit$Sigma
    rc <- S[1L, 2L, , ] / sqrt(S[1L, 1L, , ] * S[2L, 2L, , ])
    ro <- oracleSUR(Y, d$X, fit$prior$A)
    label <- paste0(" at rho=", rho, ", scale ", scale)

    # composition posterior agrees with the oracle
    expect_true(abs(mean(rc) - mean(ro)) < band,
                info = paste0("comp-vs-oracle rho", label, ": ", round(mean(rc), 3), " vs ", round(mean(ro), 3)))
    # and recovers the true correlation within a tolerance band
    expect_true(abs(mean(rc) - rho) < 0.15, info = paste0("rho recovery", label))
    # credible intervals overlap the oracle's
    expect_true(ci(rc)[1L] <= ci(ro)[2L] && ci(rc)[2L] >= ci(ro)[1L],
                info = paste0("CI overlap", label))
  }

  # (b) value case: on strongly correlated nonlinear data, the composed joint
  #     log predictive score beats q independent BARTs
  f1 <- function(X) 10 * sin(pi * X[, 1L] * X[, 2L]) + 20 * (X[, 3L] - 0.5)^2 +
                    10 * X[, 4L] + 5 * X[, 5L]
  f2 <- function(X) 14 * cos(pi * X[, 1L] * X[, 3L]) + 18 * (X[, 2L] - 0.5)^2 +
                    8 * X[, 5L] + 6 * X[, 4L]
  simFried <- function(n, rho, s1, s2, p = 6L, seed = 1L) {
    set.seed(seed)
    X <- matrix(runif(n * p), n, p); colnames(X) <- paste0("x", seq_len(p))
    Fm <- cbind(f1(X), f2(X))
    Sig <- matrix(c(s1^2, rho * s1 * s2, rho * s1 * s2, s2^2), 2L, 2L)
    list(X = as.data.frame(X), Y = Fm + matrix(rnorm(n * 2L), n, 2L) %*% chol(Sig))
  }
  lse <- function(v) { m <- max(v); m + log(sum(exp(v - m))) }
  jointFull <- function(fTest, Sig, Yt) {
    nT <- nrow(Yt); Sn <- dim(fTest)[3L]; LD <- matrix(0.0, nT, Sn)
    for (s in seq_len(Sn)) {
      Ss <- Sig[, , s]; inv <- solve(Ss); ld <- log(Ss[1L, 1L] * Ss[2L, 2L] - Ss[1L, 2L]^2)
      r1 <- Yt[, 1L] - fTest[, 1L, s]; r2 <- Yt[, 2L] - fTest[, 2L, s]
      qd <- inv[1L, 1L] * r1^2 + 2 * inv[1L, 2L] * r1 * r2 + inv[2L, 2L] * r2^2
      LD[, s] <- -log(2 * pi) - 0.5 * ld - 0.5 * qd
    }
    sum(apply(LD, 1L, lse) - log(Sn))
  }
  jointDiag <- function(fTest, sigma, Yt) {
    nT <- nrow(Yt); Sn <- dim(fTest)[3L]; LD <- matrix(0.0, nT, Sn)
    for (s in seq_len(Sn))
      LD[, s] <- dnorm(Yt[, 1L], fTest[, 1L, s], sigma[s, 1L], log = TRUE) +
                 dnorm(Yt[, 2L], fTest[, 2L, s], sigma[s, 2L], log = TRUE)
    sum(apply(LD, 1L, lse) - log(Sn))
  }
  indepBart <- function(Y, X, Xtest, n.trees, n.burn, n.save, seed = 21L) {
    q <- ncol(Y); nT <- nrow(Xtest)
    ctrl <- dbarts::dbartsControl(n.chains = 1L, n.threads = 1L,
                                  n.burn = 0L, n.samples = 1L, updateState = FALSE,
                                  verbose = FALSE)
    fTest <- array(0.0, c(nT, q, n.save)); sigma <- matrix(0.0, n.save, q)
    for (k in seq_len(q)) {
      dfk <- data.frame(.y = Y[, k], X)
      s <- eval(bquote(dbarts::dbarts(.y ~ ., data = dfk, test = Xtest,
                                      control = ctrl, seed = .(as.integer(seed + k)),
                                      forests = list(dbarts::dbartsForests$forest(n.trees = .(n.trees))))))
      for (it in seq_len(n.burn)) s$run(0L, 1L)
      for (it in seq_len(n.save)) {
        r <- s$run(0L, 1L); fTest[, k, it] <- r$test[, 1L]; sigma[it, k] <- r$sigma[1L]
      }
    }
    list(fTest = fTest, sigma = sigma)
  }

  rho <- 0.8; s1 <- 3.0; s2 <- 3.0
  dTr <- simFried(400L, rho, s1, s2, seed = 2080L)
  dTe <- simFried(500L, rho, s1, s2, seed = 8080L)
  Y <- cbind(y1 = dTr$Y[, 1L], y2 = dTr$Y[, 2L])
  dfTr <- data.frame(Y, dTr$X)

  fit <- mvbart(cbind(y1, y2) ~ x1 + x2 + x3 + x4 + x5 + x6, data = dfTr,
                test = dTe$X, n.samples = 300L, n.burn = 150L, n.chains = 1L,
                n.trees = 75L, seed = 21L)
  ifit <- indepBart(Y, dTr$X, dTe$X, 75L, 150L, 300L, seed = 21L)

  scC <- jointFull(fit$test[, , , 1L], fit$Sigma[, , , 1L], as.matrix(dTe$Y))
  scI <- jointDiag(ifit$fTest, ifit$sigma, as.matrix(dTe$Y))

  # composed model wins the joint predictive by a clear margin
  expect_true(scC - scI > 50,
              info = paste0("joint log-score gain = ", round(scC - scI, 1)))
  # and recovers the strong correlation (up to the small positive shared-X bias)
  rc <- fit$Sigma[1L, 2L, , 1L] / sqrt(fit$Sigma[1L, 1L, , 1L] * fit$Sigma[2L, 2L, , 1L])
  expect_true(abs(mean(rc) - rho) < 0.1,
              info = paste0("value-case rho_hat = ", round(mean(rc), 3)))
}

# an unrecognized bart_args name is refused by name rather than dropped, and
# so is one mvbart sets itself, naming where it is set
expect_error(mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ],
                    n.samples = 2L, n.burn = 1L, n.chains = 1L, n.trees = 3L,
                    seed = 5L, bart_args = list(notAnArgument = 1)),
             "'notAnArgument'")
expect_error(mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ],
                    n.samples = 2L, n.burn = 1L, n.chains = 1L, n.trees = 3L,
                    seed = 5L, bart_args = list(seed = 5L)),
             "bart_args cannot set 'seed'; use mvbart's own 'seed' argument", fixed = TRUE)
# each refusal's text is pinned, the shared ones as the sibling stan4bart() words them
mvRefusals <- c(
  n.samples = "use mvbart's own 'n.samples' argument",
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
  updateState = "mvbart keeps each sampler's state itself",
  keepTrainingFits = "mvbart reads each sampler's fits, so they are always kept",
  keepFits = "mvbart reads each sampler's fits, so they are always kept",
  categoricalExhaustiveCap = "only the grow-from-root scan reads it, and mvbart never runs one",
  testFitParallelCutoff = "it routes a chain's test fit to threads beyond one per chain, and mvbart runs no more threads than chains",
  predictParallelCutoff = "it spreads a prediction over a sampler's threads, and mvbart predicts with samplers of one thread",
  sparseDensityThreshold = "it lays out a sparse design, and mvbart builds dense ones")
for (nm in names(mvRefusals))
  expect_error(mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ],
                      n.samples = 2L, n.burn = 1L, n.chains = 1L, n.trees = 3L,
                      seed = 5L, bart_args = setNames(list(3L), nm)),
               paste0("bart_args cannot set '", nm, "'; ", mvRefusals[[nm]]),
               fixed = TRUE, info = nm)

# a named vector gives its elements as a list would; an entry without a name
# gives no argument and is refused, not dropped
expect_identical(
  mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 2L, n.burn = 1L,
         n.chains = 1L, n.trees = 3L, seed = 5L, bart_args = c(n.cuts = 20))$train,
  mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 2L, n.burn = 1L,
         n.chains = 1L, n.trees = 3L, seed = 5L, bart_args = list(n.cuts = 20))$train)
# a NULL is read by dbarts, for which no split.probs is the default
expect_identical(
  mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 2L, n.burn = 1L,
         n.chains = 1L, n.trees = 3L, seed = 5L, bart_args = list(split.probs = NULL))$train,
  mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 2L, n.burn = 1L,
         n.chains = 1L, n.trees = 3L, seed = 5L)$train)
for (ba in list(list(5), list(n.cuts = 20L, 5), c(5)))
  expect_error(mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ],
                      n.samples = 2L, n.burn = 1L, n.chains = 1L, n.trees = 3L,
                      seed = 5L, bart_args = ba),
               "every element of 'bart_args' must be named", fixed = TRUE)

# the tree count reaches each equation's forest, and bart_args cannot state one
fitTrees <- function(n.trees)
  mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ],
         n.samples = 5L, n.burn = 2L, n.chains = 1L, n.trees = n.trees, seed = 5L)
expect_false(identical(fitTrees(7L)$train, fitTrees(8L)$train))
expect_error(mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ],
                    n.samples = 2L, n.burn = 1L, n.chains = 1L, n.trees = 7L,
                    seed = 5L, bart_args = list(n.trees = 99L)),
             "'n.trees'")

# ---------------------------------------------------------------------------
# bart_args carries the forest settings to every outcome's forest
# ---------------------------------------------------------------------------
# Pinned by draws: at a fixed seed mvbart() gives draws identical to a plain loop of
# one dbarts() sampler per outcome run at the same setting, so an outcome that
# missed the setting would move its own fit and, through the offsets, the others'.
# The loop is the one the study harness runs (benchmarks/R/mvbart-prior-study.R),
# one chain and no test rows.
refLoop <- function(setting, seed, n.samples, n.burn, n.trees, step = NULL)
{
  Y <- as.matrix(df[tr, c("y1", "y2")]); X <- df[tr, c("x1", "x2", "x3")]
  n <- nrow(Y); q <- ncol(Y)
  prior <- stan4bart:::mvbart_covariance_prior(NULL, NULL, Y, X, colnames(Y))
  control <- dbarts::dbartsControl(n.chains = 1L, n.threads = 1L, n.burn = 0L, n.samples = 1L,
                                   updateState = FALSE, verbose = FALSE)
  set.seed(seed)
  chainSeed <- sample.int(.Machine$integer.max - q - 2L, 1L)
  set.seed(chainSeed)
  samplers <- vector("list", q)
  for (k in seq_len(q)) {
    seedk <- as.integer((chainSeed %% (.Machine$integer.max - q - 1L)) + k)
    dfk <- data.frame(.y = Y[, k], X)
    call <- bquote(dbarts::dbarts(.y ~ ., data = dfk,
      family = gaussian(sigma = fixed(.(var(Y[, k])))), control = control, seed = .(seedk),
      forests = list(dbarts::dbartsForests$forest(n.trees = .(n.trees)))))
    for (nm in names(setting)) call[[nm]] <- setting[[nm]]
    samplers[[k]] <- eval(call)
  }
  E <- matrix(0.0, n, q)
  for (k in seq_len(q)) {
    samplers[[k]]$setSigma(sd(Y[, k]))
    E[, k] <- Y[, k] - samplers[[k]]$run(0L, 1L)$train[, 1L]
  }
  if (is.null(step))
    step <- list(start = stan4bart:::mvbart_covariance_start,
                 draw = function(E, covariance, prior) stan4bart:::mvbart_draw_covariance(E, covariance, prior))
  covariance <- step$start(E, prior)
  Sigma <- array(0.0, c(q, q, n.samples)); train <- array(0.0, c(n, q, n.samples))
  for (it in seq_len(n.burn + n.samples)) {
    S <- covariance$Sigma
    for (k in seq_len(q)) {
      oth <- seq_len(q)[-k]
      beta <- solve(S[oth, oth, drop = FALSE], S[k, oth])
      m <- as.numeric(E[, oth, drop = FALSE] %*% beta)
      v <- max(S[k, k] - sum(S[k, oth] * beta), 1e-8)
      samplers[[k]]$setOffset(m)
      samplers[[k]]$setSigma(sqrt(v))
      fk <- samplers[[k]]$run(0L, 1L)$train[, 1L] - m
      E[, k] <- Y[, k] - fk
      if (it > n.burn) train[, k, it - n.burn] <- fk
    }
    covariance <- step$draw(E, covariance, prior)
    if (it > n.burn) Sigma[, , it - n.burn] <- covariance$Sigma
  }
  list(Sigma = Sigma, train = train)
}
fitSetting <- function(bart_args)
  eval(bquote(mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 12L, n.burn = 6L,
                     n.chains = 1L, n.trees = 8L, seed = 31L, bart_args = .(bart_args))))
default <- fitSetting(quote(list()))
settings <- list(
  power = list(written = quote(list(power = 3)), loop = list(power = 3)),
  base = list(written = quote(list(base = 0.5)), loop = list(base = 0.5)),
  split.probs = list(written = quote(list(split.probs = c(x1 = 4, x2 = 1, x3 = 1))),
                     loop = list(split.probs = c(x1 = 4, x2 = 1, x3 = 1))),
  leaf.prior = list(written = quote(list(leaf.prior = normal(k = 4))),
                    loop = list(leaf.prior = quote(normal(k = 4)))),
  k = list(written = quote(list(k = 4)), loop = list(leaf.prior = quote(normal(k = 4)))),
  monotone = list(written = quote(list(monotone = c(x1 = 1))), loop = list(monotone = c(x1 = 1))),
  interactions = list(written = quote(list(interactions = interactions(max.order = 1L))),
                      loop = list(interactions = quote(interactions(max.order = 1L)))),
  blocks = list(written = quote(list(blocks = blocks(groups = list(c("x1", "x2"), "x3")))),
                loop = list(blocks = quote(blocks(groups = list(c("x1", "x2"), "x3"))))))
for (nm in names(settings)) {
  fitted <- fitSetting(settings[[nm]]$written)
  ref <- refLoop(settings[[nm]]$loop, 31L, 12L, 6L, 8L)
  expect_identical(unname(fitted$Sigma[, , , 1L]), ref$Sigma, info = nm)
  expect_identical(unname(fitted$train[, , , 1L]), ref$train, info = nm)
  expect_false(identical(fitted$train, default$train), info = nm)
}
# and the loop at no setting is the default fit, so the comparison above has no other difference
ref0 <- refLoop(list(), 31L, 12L, 6L, 8L)
expect_identical(unname(default$train[, , , 1L]), ref0$train)

# The inverse-Wishart option's step given the data, written out here rather than
# taken from the package: Sigma ~ IW(df + q - 1, S), S = diag(sigest^2 qchisq(1 - quant, df)),
# starts at the posterior mean given the first residuals and draws from the full
# conditional IW(df + q - 1 + n, S + E'E), so a step that loses E'E or n, or starts
# elsewhere, moves every draw.
iwStep <- function(df, quant)
  list(start = function(E, prior) {
         n <- nrow(E); q <- ncol(E)
         S <- diag(prior$sigest^2 * qchisq(1 - quant, df), q)
         list(Sigma = (crossprod(E) + S) / (n + df + q - 1))
       },
       draw = function(E, covariance, prior) {
         n <- nrow(E); q <- ncol(E)
         S <- diag(prior$sigest^2 * qchisq(1 - quant, df), q)
         list(Sigma = solve(rWishart(1L, df + q - 1 + n, solve(S + crossprod(E)))[, , 1L]))
       })
for (iw in list(list(prior = quote(inv_wishart()), df = 3, quant = 0.9),
                list(prior = quote(inv_wishart(df = 5, quant = 0.75)), df = 5, quant = 0.75))) {
  fitted <- eval(bquote(mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 12L,
                               n.burn = 6L, n.chains = 1L, n.trees = 8L, seed = 31L,
                               prior = .(iw$prior))))
  ref <- refLoop(list(), 31L, 12L, 6L, 8L, step = iwStep(iw$df, iw$quant))
  expect_identical(unname(fitted$Sigma[, , , 1L]), ref$Sigma, info = paste("df", iw$df))
  expect_identical(unname(fitted$train[, , , 1L]), ref$train, info = paste("df", iw$df))
}

# k and a leaf prior object are two spellings of one prior, refused as dbarts refuses them
expect_error(fitSetting(quote(list(k = 3, leaf.prior = normal(k = 3)))),
             "'leaf.prior' cannot be combined with 'k'", fixed = TRUE)

# the settings mvbart sets itself, or that its call shape cannot use, stay refused
for (nm in c("family", "forests", "sigest", "variance", "tree.prior", "weights.type", "survival"))
  expect_error(fitSetting(bquote(setNames(list(1), .(nm)))), paste0("'", nm, "'"), info = nm)

# ---------------------------------------------------------------------------
# a prior in bart_args is read where the call wrote it
# ---------------------------------------------------------------------------
# Every name in a prior argument is looked up in the frame the user wrote it in, so
# neither mvbart()'s own variables (k, q, n, seed) nor any other frame's stand for
# a user's, and the prior forms dbarts() reads keep working.
mk <- function(written, env = parent.frame())
  eval(bquote(mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df[tr, ], n.samples = 6L,
                     n.burn = 3L, n.chains = 1L, n.trees = 6L, seed = 7L,
                     bart_args = .(written))), env)
literal <- mk(quote(list(leaf.prior = normal(k = 2))))$train
k <- 2; q <- 3
expect_identical(mk(quote(list(leaf.prior = normal(k = k))))$train, literal)
expect_identical(mk(quote(list(leaf.prior = normal(k = q))))$train,
                 mk(quote(list(leaf.prior = normal(k = 3))))$train)
rm(k, q)
inFunction <- function() { k <- 2; mk(quote(list(leaf.prior = normal(k = k))))$train }
expect_identical(inFunction(), literal)
fromDots <- function(...) mk(quote(list(leaf.prior = normal(...))))$train
expect_identical(fromDots(k = 2), literal)
nested <- function() { dd <- 2; mk(quote(list(leaf.prior = normal(k = chi(df = dd, Inf)))))$train }
expect_identical(nested(),
                 mk(quote(list(leaf.prior = normal(k = chi(df = 2, Inf)))))$train)
expect_identical(mk(quote(list(split.probs = dart(rho = num.vars - 1))))$train,
                 mk(quote(list(split.probs = dart(rho = 2))))$train)
expect_identical(mk(quote(list(monotone = monotone(c(x1 = 1)))))$train,
                 mk(quote(list(monotone = c(x1 = 1))))$train)
# a bare constructor and an empty argument are read as dbarts() reads them
expect_inherits(mk(quote(list(leaf.prior = normal(k = chi)))), "mvbartFit")
expect_inherits(mk(quote(list(leaf.prior = normal(k = chi(, Inf))))), "mvbartFit")
# a kept sampler does not carry its outcome's data in its recorded call
keptFit <- mk(quote(list(keepTrees = TRUE)))
expect_true(all(vapply(keptFit$samplers, function(s) !is.data.frame(s$control@call$data), NA)))

# the split counts are named by the columns the samplers split on: a factor is
# one, a matrix term one per column
local({
  set.seed(3L)
  n <- 60L
  d <- data.frame(y1 = rnorm(n), y2 = rnorm(n), a = rnorm(n), b = rnorm(n),
                  f = factor(sample(letters[1:3], n, TRUE)))
  fitFor <- function(formula)
    mvbart(formula, d, n.samples = 4L, n.burn = 2L, n.chains = 1L, n.trees = 5L, seed = 1L)
  expect_identical(dimnames(fitFor(cbind(y1, y2) ~ a + f + b)$varcount)$predictor, c("a", "f", "b"))
  matrixTerm <- fitFor(cbind(y1, y2) ~ poly(a, 2) + f + I(a * b))
  expect_identical(dimnames(matrixTerm$varcount)$predictor,
                   c("poly(a, 2).1", "poly(a, 2).2", "f", "I(a * b)"))
  expect_identical(dim(matrixTerm$varcount)[1L], 4L)
})
