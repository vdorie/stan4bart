# WALNUTS parametric target: gradient finite-difference gate

# Correctness gate for src/parametric_model.hpp on self-contained fixtures
# spanning every gradient tier:
#   (a) FD GATE: the hand-written gradient vs central finite differences of
#       the hand-written value, at fixed-seed random unconstrained points.
#   (b) INITIAL POSITION: the sampler's start, read through the internal
#       entry, has every column of the group effects centered over its levels,
#       and is the start a fitted chain draws from its seed.
#   (c) FIRST WARMUP STEP: the step the first warmup transition takes, read
#       through the internal entry, is the largest power of two at most 1 whose
#       leapfrog from rest keeps acceptance at least 0.8.
#   (d) SHRINKAGE PRIORS: under hs, hs_plus, laplace, lasso and product_normal
#       the gradient passes (a), the value is that of the densities written out
#       in R, and a stored row gives back the coefficients, the residual sd and
#       the fixed effects' part of the linear predictor.
#   (e) MOVES: under the same priors the ridge and level moves change the
#       group effects' coordinates and no other, the coefficients' latents
#       included.
#   (f) EFFECT MAP: a group term with a map of its effects has the target, the
#       moves and the linear predictor of the term whose design the map has
#       been multiplied into, and stores its effects and their covariance in
#       the units of its own design.
#   (g) RESIDUAL SD'S PRIOR: under a normal or student_t prior with a location
#       the target holds the prior's density at sigma on both sides of it.
#   (h) COVARIANCE PRIOR: each group term is given its own shape, scale,
#       regularization and concentration, terms of one column between the
#       others or not, and the covariance of a term of several columns has the
#       prior decov() describes, whatever the order of its columns.
#
# A second proof used to live here - a cross-check of value(mine) against
# Stan's own log_prob<false, true> at the same points (constant-difference
# oracle for the target itself). It was removed with the Stan machinery at C4
# (docs/design/walnuts.md); the target was validated against that oracle while
# Stan still compiled (see the C1 landing note, worst spread 9.1e-13), and the
# FD gate below continues to guard the gradient-vs-coded-target agreement.
#
# The data lists are hand-built (not from the full pipeline) so the gate tests
# the target math directly.

C_grad <- function(d, par) .Call(stan4bart:::C_stan4bart_logdensity_grad, d, par)

# the builder of the data lists and the layout of the unconstrained vector
source(system.file("common", "parametricData.R", package = "stan4bart"), local = TRUE)

# ---- fixtures: one per tier -----------------------------------------------
make_fixtures <- function() {
  set.seed(20260715L)
  N <- 50L
  X <- matrix(rnorm(N * 2L), N, 2L)
  yc <- rnorm(N, 0, 2)               # continuous response
  yl <- rnorm(N)                     # probit latents (binary)
  yb <- rbinom(N, 1L, 0.4)           # observed 0 or 1 (logit)
  mask <- rbinom(N, 1L, 0.8)         # 0/1 weights of a binary fit
  far <- 40 * sample(c(-1, 1), N, TRUE)  # an offset that puts |eta| near 40
  extreme <- 20 * far                    # and near 800, where exp(|eta|) overflows
  wts <- runif(N, 0.4, 2.5)
  g1 <- sample.int(6L, N, replace = TRUE)   # 6 levels
  g2 <- sample.int(4L, N, replace = TRUE)   # 4 levels
  s1 <- matrix(rnorm(N), N, 1L)             # one slope
  s2 <- matrix(rnorm(N * 2L), N, 2L)        # two slopes (nc=3)
  s4 <- matrix(rnorm(N * 4L), N, 4L)        # up to four slopes (nc=4, nc=5)

  nc1 <- list(nc = 1L, group = g1, slopes = NULL)
  nc2 <- list(nc = 2L, group = g1, slopes = s1)
  nc3 <- list(nc = 3L, group = g1, slopes = s2)
  nc1b <- list(nc = 1L, group = g2, slopes = NULL)
  # terms of 2, 1 and 3 columns, no two values of their prior alike
  own_priors <- list(c(nc2, shape = 1.5, scale = 0.7, regularization = 2.5, list(concentration = c(0.6, 4))),
                     c(nc1b, shape = 0.8, scale = 1.6),
                     c(replace(nc3, "group", list(g2)), shape = 3, scale = 1.3, regularization = 0.7,
                       list(concentration = c(5, 1.7, 0.9))))

  list(
    fe          = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(), FALSE)),
    nc1         = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(nc1), FALSE)),
    nc2         = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(nc2), FALSE)),
    nc3_onion   = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(nc3), FALSE)),
    nc2_weighted= list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(nc2), FALSE, weights = wts)),
    # continuous multi-block: the aux -> dispersion coupling must ACCUMULATE
    # across heterogeneous blocks (binary covers multi-block without aux)
    nc_mixed    = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(nc2, nc1b), FALSE)),
    binary      = list(is_binary = TRUE,  data = build_stan_data(N, X, yl, list(nc2, nc1b), TRUE)),
    studentt_beta = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(nc2), FALSE, prior_dist = 2L)),
    # coefficient coordinates measured in other than the prior's scale, as
    # under a wide prior, and under a flat one
    normal_beta_coord = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(nc1), FALSE,
                                                                       prior_scale = c(1e3, 1e8),
                                                                       prior_mean = c(3, -40),
                                                                       coef_coordinate_scale = c(2.5, 0.7))),
    studentt_beta_coord = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(nc1), FALSE,
                                                                         prior_dist = 2L, prior_scale = c(40, 1e4),
                                                                         prior_mean = c(-2, 500),
                                                                         coef_coordinate_scale = c(2.5, 3))),
    flat_beta   = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(nc1), FALSE, prior_dist = 0L,
                                                                 coef_coordinate_scale = c(2.5, 0.4))),
    normal_aux  = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(nc2), FALSE,
                                                                 prior_dist_for_aux = 1L,
                                                                 prior_scale_for_aux = 1.5,
                                                                 prior_mean_for_aux = 0.5)),
    studentt_aux= list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(nc1), FALSE,
                                                                 prior_dist_for_aux = 2L,
                                                                 prior_scale_for_aux = 1.2,
                                                                 prior_df_for_aux = 4.0)),
    # no group effects: given the latents the target is Gaussian
    binary_fe   = list(is_binary = TRUE,  data = build_stan_data(N, X, yl, list(), TRUE)),
    # the Bernoulli-logit likelihood on the observed response
    logit       = list(is_binary = TRUE,  data = build_stan_data(N, X, yb, list(nc2, nc1b), TRUE,
                                                                 is_logit = TRUE)),
    logit_nc3   = list(is_binary = TRUE,  data = build_stan_data(N, X, yb, list(nc3), TRUE, is_logit = TRUE)),
    logit_fe    = list(is_binary = TRUE,  data = build_stan_data(N, X, yb, list(), TRUE, is_logit = TRUE)),
    logit_weighted = list(is_binary = TRUE, data = build_stan_data(N, X, yb, list(nc2, nc1b), TRUE,
                                                                    is_logit = TRUE, weights = mask)),
    logit_far   = list(is_binary = TRUE,  data = build_stan_data(N, X, yb, list(nc2), TRUE, is_logit = TRUE,
                                                                 weights = mask, offset = far)),
    logit_extreme = list(is_binary = TRUE, data = build_stan_data(N, X, yb, list(nc2), TRUE, is_logit = TRUE,
                                                                   weights = mask, offset = extreme)),
    # every y 1, far in the tail, under a flat prior
    logit_tail  = list(is_binary = TRUE, data = build_stan_data(N, X, rep(1, N), list(), TRUE, is_logit = TRUE,
                                                                offset = rep(40, N), prior_dist = 0L,
                                                                coef_coordinate_scale = c(2.5, 0.4))),
    own_priors  = list(is_binary = FALSE, data = build_stan_data(N, X, yc, own_priors, FALSE)),
    nc4         = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(list(nc = 4L, group = g1,
                                                                                     slopes = s4[, 1:3])), FALSE)),
    nc5         = list(is_binary = FALSE, data = build_stan_data(N, X, yc, list(list(nc = 5L, group = g1,
                                                                                     slopes = s4)), FALSE))
  )
}

fixtures <- make_fixtures()
n_points <- 4L

# the largest error of the gradient at par against central differences of the
# value at step h, relative where the gradient is above 1
fd_error <- function(d, par, h = 1e-5) {
  g <- C_grad(d, par)$gradient
  fd <- vapply(seq_along(par), function(j) {
    pp <- par; pp[j] <- pp[j] + h
    pm <- par; pm[j] <- pm[j] - h
    (C_grad(d, pp)$value - C_grad(d, pm)$value) / (2 * h)
  }, 0)
  max(abs(fd - g) / pmax(abs(g), 1))
}

# one fixture per shrinkage family, link and weighting: a correlated pair of
# group effects, four coefficients, nonzero locations where the family has
# them, and values that differ between coefficients and between parameters. The
# coordinate scales are equal to, below and above the prior's scales; hs,
# hs_plus and product_normal do not read them.
SHRINKAGE <- c(hs = 3L, hs_plus = 4L, laplace = 5L, lasso = 6L, product_normal = 7L)

shrinkage_data <- function(family, link = c("identity", "probit", "logit"), weighted = FALSE) {
  link <- match.arg(link)
  set.seed(20261226L)
  N <- 50L
  X <- matrix(rnorm(N * 4L), N, 4L)
  y <- switch(link, identity = rnorm(N, 0, 2), probit = rnorm(N), logit = rbinom(N, 1L, 0.4))
  block <- list(nc = 2L, group = sample.int(6L, N, replace = TRUE), slopes = matrix(rnorm(N), N, 1L))
  weights <- runif(N, 0.4, 2.5) * (runif(N) > 0.2)
  build_stan_data(N, X, y, list(block), link != "identity", weights = if (weighted) weights,
                  is_logit = link == "logit", prior_dist = SHRINKAGE[[family]],
                  prior_df = if (family == "product_normal") c(2, 3, 1, 4) else c(3, 1, 2, 5),
                  prior_scale = c(2.5, 1, 2, 0.5),
                  prior_mean = if (family %in% c("hs", "hs_plus")) double(4L) else c(0, 0.3, -0.2, 0),
                  coef_coordinate_scale = c(2.5, 0.2, 5, 0.1), prior_scale_for_aux = 1.5,
                  global_prior_df = 1.5, global_prior_scale = 0.05, slab_df = 4, slab_scale = 2.5,
                  prior_df2 = if (family == "hs_plus") c(4, 1, 3, 1.5) else double(0),
                  num_normals = if (family == "product_normal") c(2L, 3L, 1L, 4L) else integer(0))
}

# ---- (a) FD GATE -----------------------------------------------------------
# central differences of the hand value vs the hand gradient; require
# max |fd - grad| / max(|grad|, 1) < fd_tol per fixture.
fd_tol <- 1e-6

# gradient matches central finite differences on every tier
local({
  worst_overall <- 0
  for (nm in names(fixtures)) {
    d <- fixtures[[nm]]$data
    worst <- max(vapply(seq_len(n_points), function(pt)
      fd_error(d, gen_point(d, 20260715L + pt * 101L + which(names(fixtures) == nm))), 0))
    cat(sprintf("  FD [%-19s] dim=%2d worst rel err = %.2e\n", nm, model_dim(d), worst))
    expect_true(worst < fd_tol)
    worst_overall <- max(worst_overall, worst)
  }
  cat(sprintf("  FD worst across all tiers = %.2e (tol %.0e)\n", worst_overall, fd_tol))
})

# The Stan log_prob cross-check that formerly ran here was removed with the
# Stan machinery (C4); see the header comment above.

# The logit likelihood itself: the log density less its value with every
# weight 0, which leaves the prior alone, is sum_i w_i (y_i eta_i -
# log(1 + exp(eta_i))), eta the offset plus X beta plus Z b, at positions with
# |eta| near 40 and near 800. Its gradient less the prior's is X' and Z' of w
# (y - plogis(eta)). A row of weight 0 changes neither, whatever its y.
local({
  for (nm in c("logit", "logit_far", "logit_extreme", "logit_fe")) {
    d <- fixtures[[nm]]$data
    weights <- if (d$has_weights == 1L) d$weights else rep(1, d$N)
    prior_only <- d
    prior_only$has_weights <- 1L
    prior_only$weights <- double(d$N)
    for (pt in 1:3) {
      par <- gen_point(d, 3L * pt)
      at <- C_grad(d, par)
      constrained <- C_grad(prior_only, par)
      # X beta + Z b, as the level move's entry reports it
      eta <- d$offset_ + .Call(stan4bart:::C_stan4bart_level_factor, d, par,
                               double(sum(d$has_level_direction)))$mean
      expect_true(max(abs(eta)) > 30 || nm != "logit_far", info = nm)
      expect_true(min(abs(eta)) > 710 || nm != "logit_extreme", info = nm)
      likelihood <- sum(weights * (d$y * eta - ifelse(eta > 0, eta + log1p(exp(-eta)), log1p(exp(eta)))))
      expect_equal(at$value - constrained$value, likelihood, tolerance = 1e-12, scale = max(1, abs(likelihood)),
                   info = paste(nm, pt))
      score <- weights * (d$y - plogis(eta))
      expected <- c(as.vector(crossprod(d$X, score)) * d$prior_scale)
      expect_equal((at$gradient - constrained$gradient)[seq_len(d$K)], expected, tolerance = 1e-10,
                   info = paste(nm, pt))
    }
  }
  # a held-out row's y does not reach the target
  d <- fixtures[["logit_weighted"]]$data
  held <- which(d$weights == 0)
  flipped <- d
  flipped$y[held] <- 1 - flipped$y[held]
  expect_true(length(held) > 0L)
  for (pt in 1:3) {
    par <- gen_point(d, 7L * pt)
    expect_identical(C_grad(flipped, par), C_grad(d, par))
  }
  flipped <- d
  flipped$y[-held][1L] <- 1 - flipped$y[-held][1L]
  par <- gen_point(d, 7L)
  expect_false(identical(C_grad(flipped, par)$value, C_grad(d, par)$value))
  # a link the data cannot name is refused
  d$link <- 3L
  expect_error(C_grad(d, par), "'link' must be 0, 1 or 2")
  # nor is a group block without a column or a level, or one that is not there
  for (field in c("p", "l")) for (value in list(0L, -1L, integer(), c(1L, 1L))) {
    d <- fixtures[["nc1"]]$data
    d[[field]] <- value
    expect_error(C_grad(d, par), "must each hold one positive count per block", info = paste(field, length(value)))
  }
})

# A row of weight 0 leaves the Gaussian target too, its count in the residual
# sd's normalizer with it: the value and the gradient are those of the data
# without the row, and its y reaches neither. A row of positive weight counts
# once whatever its weight: at n more rows whose response is their fitted
# value, the value falls by n log(sigma) at any weights.
local({
  set.seed(17L)
  N <- 60L
  X <- matrix(rnorm(N * 2L), N, 2L)
  y <- rnorm(N, 0, 2)
  g <- rep_len(1:6, N)
  s <- matrix(rnorm(N), N, 1L)
  weights <- ifelse(seq_len(N) %% 4L == 0L, 0, runif(N, 0.4, 2.5))
  target <- function(rows, y, weights)
    build_stan_data(length(rows), X[rows, , drop = FALSE], y[rows],
                    list(list(nc = 2L, group = g[rows], slopes = s[rows, , drop = FALSE])), FALSE,
                    weights = weights[rows])
  all_rows <- target(seq_len(N), y, weights)
  held <- which(weights == 0)
  rows_in <- target(which(weights > 0), y, weights)
  y_far <- replace(y, held, 1e6)
  for (pt in 1:3) {
    par <- gen_point(all_rows, 13L * pt)
    at <- C_grad(all_rows, par)
    expect_equal(at, C_grad(rows_in, par), tolerance = 1e-12, info = pt)
    expect_identical(C_grad(target(seq_len(N), y_far, weights), par), at, info = pt)

    # the exponential prior at scale 1 puts sigma at exp of its coordinate
    eta <- .Call(stan4bart:::C_stan4bart_level_factor, all_rows, par, double(1L))$mean
    y_fitted <- replace(y, held, eta[held])
    for (weight in c(0.5, 3)) {
      counted <- C_grad(target(seq_len(N), y_fitted, replace(weights, held, weight)), par)
      expect_equal(counted$value - at$value, -length(held) * par[length(par)], tolerance = 1e-10, info = pt)
    }
  }
})

# Far in the tail, y - plogis(eta) is the smaller of plogis(eta) and its
# complement, without cancellation: with every y 1, eta near 40 and a flat
# prior, the coefficients' gradient is X' plogis(-eta) times their coordinate
# scale, below 1e-10, where 1 - plogis(eta) would keep few correct digits or
# none.
local({
  d <- fixtures[["logit_tail"]]$data
  for (pt in 1:3) {
    par <- gen_point(d, 11L * pt)
    eta <- d$offset_ + as.vector(d$X %*% (d$coef_coordinate_scale * par))
    expected <- as.vector(crossprod(d$X, plogis(-eta))) * d$coef_coordinate_scale
    expect_true(all(abs(expected) < 1e-10) && all(expected != 0))
    # relative, element by element: all.equal measures numbers this small
    # absolutely
    expect_equal(C_grad(d, par)$gradient / expected, rep(1, d$K), tolerance = 1e-12, info = pt)
  }
})

# ---- (b) INITIAL POSITION --------------------------------------------------
# A chain starts with every coordinate drawn within init_r of zero, then the
# standardized group effects centered over their factor's levels, coefficient
# by coefficient, so every column of b = T z_b starts with mean zero at any
# drawn T. The effects keep their spread, and the start is a function of the
# chain's seed. The radius scales every coordinate, the scale coordinates (the
# covariance shares, concentrations, group scales and residual sd) included.
C_start <- function(d, seed, init_r) .Call(stan4bart:::C_stan4bart_initial_position, d, seed, init_r)

local({
  init_r <- 2
  starts <- c(lapply(fixtures[c("nc_mixed", "nc3_onion", "binary")], `[[`, "data"),
              sapply(names(SHRINKAGE), shrinkage_data, simplify = FALSE))
  for (nm in names(starts)) {
    d <- starts[[nm]]
    z_b_index <- num_coef_coordinates(d) + seq_len(d$q)
    boff <- c(0L, cumsum(d$p * d$l))
    for (seed in 1:3) {
      par <- C_start(d, seed, init_r)
      expect_identical(par, C_start(d, seed, init_r))
      expect_equal(length(par), model_dim(d))
      expect_true(all(abs(par[-z_b_index]) < init_r & par[-z_b_index] != 0), info = nm)
      for (bi in seq_len(d$t)) {
        # coefficient x level, the layout make_b reads
        z <- matrix(par[z_b_index][boff[bi] + seq_len(d$p[bi] * d$l[bi])], d$p[bi])
        expect_true(all(abs(rowMeans(z)) < 1e-12),
                    info = sprintf("%s, seed %d, block %d: column means of z_b %s", nm, seed, bi,
                                   paste(format(rowMeans(z), digits = 3), collapse = ", ")))
        expect_true(all(apply(z, 1L, sd) > 0.1),
                    info = sprintf("%s, seed %d, block %d: spread of z_b kept", nm, seed, bi))
      }
    }
    expect_false(identical(C_start(d, 1L, init_r), C_start(d, 2L, init_r)))
  }
  # the radius scales the whole draw
  for (nm in names(fixtures)) {
    d <- fixtures[[nm]]$data
    at_2 <- C_start(d, 1L, 2)
    expect_identical(C_start(d, 1L, 1), at_2 / 2, info = nm)
    expect_equal(C_start(d, 1L, 100), 50 * at_2, tolerance = 1e-12, info = nm)
  }
  # a negative or missing radius is refused
  d <- fixtures[["nc1"]]$data
  expect_error(C_start(d, 1L, -1), "init_r")
  expect_error(C_start(d, 1L, NA_real_), "init_r")
})

# The entry's start is the sampler's: frozen before any transition, a chain's
# inverse mass is its seed, 1 / ((1 - s) |gradient| + s) with s = 1e-5, the
# gradient taken at the start the chain drew from its seed.
local({
  captured <- NULL
  # at exit, so control.stan carries the chain's seed
  invisible(suppressMessages(trace("stan4bart_fit_chains", where = asNamespace("stan4bart"),
                                   print = FALSE,
                                   exit = function() captured <<- as.list(parent.frame()))))
  set.seed(3L)
  df <- data.frame(x = rnorm(200L), u = runif(200L), g = factor(sample.int(10L, 200L, TRUE)))
  df$y <- df$x + rnorm(10L)[df$g] + rnorm(200L, 0, 0.3)
  fit <- tryCatch(stan4bart(y ~ x + (1 + x | g) + bart(u), df, cores = 1L, verbose = -1L,
                            chains = 1L, warmup = 2L, iter = 3L, seed = 11L,
                            bart_args = list(n.trees = 10L)),
                  finally = invisible(suppressMessages(
                    untrace("stan4bart_fit_chains", where = asNamespace("stan4bart")))))
  expect_inherits(fit, "stan4bartFit")

  control.stan <- captured$control.stan
  sampler <- new("dbartsSampler", captured$control.bart, captured$model.bart, captured$data.bart)
  if (!is.null(captured$control.common$range_bart))
    sampler$setResponseRange(captured$control.common$range_bart, updateState = FALSE)
  handle <- .Call(stan4bart:::C_stan4bart_create, sampler$getPointer(), captured$control.bart,
                  captured$data.stan, control.stan, captured$control.common)
  .Call(stan4bart:::C_stan4bart_disengageAdaptation, handle)
  inv_mass <- .Call(stan4bart:::C_stan4bart_getAdaptationInfo, handle)[[1L]]$inv_mass

  seeded_inv_mass <- function(seed) {
    start <- C_start(captured$data.stan, seed, control.stan$init_r)
    1 / ((1 - 1e-5) * abs(C_grad(captured$data.stan, start)$gradient) + 1e-5)
  }
  expect_equal(inv_mass, seeded_inv_mass(control.stan$seed), tolerance = 1e-12)
  # PRECONDITION: the readout tells a neighboring seed's start apart
  expect_true(max(abs(inv_mass / seeded_inv_mass(control.stan$seed + 1L) - 1)) > 1e-3)
})

# ---- (c) FIRST WARMUP STEP -------------------------------------------------
# On a Gaussian target with curvature L along an eigendirection, a start there
# at energy H0 above the mode has, after one leapfrog of step e from rest, log
# acceptance -H0 (a^3 / 16 - a^2 / 4) with a = e^2 L: positive for a < 4,
# falling with e beyond. The starts below are on the top eigendirection, with
# h the largest power of two such that h^2 L <= 4. Where the acceptance at 2h
# is 0.65 the search stops at h, and one that stopped at acceptance 0.5 would
# return 2h; where it is 0.85 the search stops at 2h, and one that required
# 0.9 would return h.
C_step <- function(d, par) .Call(stan4bart:::C_stan4bart_unit_metric_step, d, par)

local({
  d <- fixtures[["binary_fe"]]$data
  k <- model_dim(d)
  g0 <- C_grad(d, numeric(k))$gradient
  A <- -sapply(seq_len(k), function(j) C_grad(d, replace(numeric(k), j, 1))$gradient - g0)
  mode <- solve(A, g0)
  # PRECONDITION: the target is quadratic, so A and the mode are exact
  u <- c(0.3, -1.7)
  expect_true(max(abs(C_grad(d, u)$gradient + A %*% (u - mode))) < 1e-9)
  e <- eigen((A + t(A)) / 2, symmetric = TRUE)
  L <- e$values[1L]
  h <- 2^-ceiling(log2(sqrt(L) / 2))
  a <- (2 * h)^2 * L
  log_acceptance <- function(start, eps) {
    from <- C_grad(d, start)
    rho <- 0.5 * eps * from$gradient
    to <- C_grad(d, start + eps * rho)
    rho <- rho + 0.5 * eps * to$gradient
    to$value - 0.5 * sum(rho^2) - from$value
  }
  for (acceptance in c(0.65, 0.85)) {
    H0 <- -log(acceptance) / (a^3 / 16 - a^2 / 4)
    start <- mode + sqrt(2 * H0 / L) * e$vectors[, 1L]
    expected <- if (acceptance < 0.8) h else 2 * h
    # PRECONDITION: h is stable, 2h is accepted at the given rate and 4h at
    # below 0.5
    expect_true(h < 1 && log_acceptance(start, h) > 0 && log_acceptance(start, 4 * h) < log(0.5))
    expect_equal(log_acceptance(start, 2 * h), log(acceptance), tolerance = 1e-9)
    expect_identical(C_step(d, start), expected,
                     info = sprintf("acceptance %g at 2h: searched step %g, expected %g", acceptance,
                                    C_step(d, start), expected))
  }
  # a position of the wrong length or type is refused, by both entries
  for (entry in list(C_grad, C_step)) {
    expect_error(entry(d, numeric(k + 1L)), "does not match model dimension")
    expect_error(entry(d, integer(k)), "double vector")
  }
})

# ---- (d) SHRINKAGE PRIORS --------------------------------------------------

# The coefficients at par and the log density of their coordinates, each
# latent's log Jacobian included, from the families' densities. The latents
# are returned by name.
shrinkage_oracle <- function(d, par) {
  z <- par[seq_len(num_z(d))]
  u <- setNames(par[num_z(d) + seq_along(latent_names(d))], latent_names(d))
  x <- exp(u)
  sigma <- if (d$link != 0L) 1 else d$prior_scale_for_aux * exp(par[length(par)])
  half_normal <- function(x) log(2) + dnorm(x, log = TRUE)
  # df / x is chi-square(df)
  inverse_gamma <- function(x, df) dchisq(df / x, df, log = TRUE) + log(df) - 2 * log(x)
  local <- function(j) unname(x[startsWith(names(x), sprintf("local.%d.", j))])

  if (d$prior_dist %in% 5:6) {
    # the coordinates' map: a unit of u is coef_coordinate_scale units of beta,
    # under lasso at a one_over_lambda of 1, from beta = 0, unless that is no
    # smaller than the prior's scale
    ratio <- d$coef_coordinate_scale / d$prior_scale
    z <- ifelse(ratio < 1, (d$coef_coordinate_scale * z - d$prior_mean) / d$prior_scale, ratio * z)
    lp <- sum(dexp(abs(z), log = TRUE) - log(2)) + sum(u)
  } else {
    lp <- sum(dnorm(z, log = TRUE)) + sum(u)
  }
  if (d$prior_dist %in% 3:4) {
    lambda <- local(1) * sqrt(local(2))
    lp <- lp + sum(half_normal(c(x[["global.1"]], local(1)))) + sum(inverse_gamma(local(2), d$prior_df)) +
      inverse_gamma(x[["global.2"]], d$global_prior_df) + inverse_gamma(x[["caux.1"]], d$slab_df)
    if (d$prior_dist == 4L) {
      lambda <- lambda * local(3) * sqrt(local(4))
      lp <- lp + sum(half_normal(local(3))) + sum(inverse_gamma(local(4), d$prior_df2))
    }
    t <- x[["global.1"]] * sqrt(x[["global.2"]]) * d$global_prior_scale * sigma
    c2 <- d$slab_scale^2 * x[["caux.1"]]
    beta <- d$prior_scale * z * t * lambda * sqrt(c2 / (c2 + t^2 * lambda^2))
  } else if (d$prior_dist %in% 5:6) {
    common <- 1
    if (d$prior_dist == 6L) {
      common <- x[["one_over_lambda.1"]]
      lp <- lp + dchisq(common, d$prior_df[1L], log = TRUE)
    }
    beta <- d$prior_mean + common * d$prior_scale * z
  } else {
    of_coef <- rep(seq_len(d$K), d$num_normals)
    beta <- d$prior_mean + as.vector(tapply(d$prior_scale[of_coef] * z, of_coef, prod))
  }
  list(beta = beta, lp = lp, z = z, latents = x, sigma = sigma)
}

# The whole target: the oracle's part, and the rest as the engine gives it under
# a flat prior at the oracle's coefficients.
shrinkage_value <- function(d, par) {
  oracle <- shrinkage_oracle(d, par)
  flat <- d
  flat$prior_dist <- 0L
  flat$coef_coordinate_scale <- rep(1, d$K)
  oracle$lp + C_grad(flat, c(oracle$beta, par[-seq_len(num_coef_coordinates(d))]))$value
}

C_row <- function(d, par, save_raw) .Call(stan4bart:::C_stan4bart_stored_row, d, par, save_raw)

# four moderate points, and four with every latent's log 3 to 5 in size
shrinkage_points <- function(d) {
  moderate <- lapply(1:4, function(pt) gen_point(d, 100L * d$prior_dist + pt))
  latent <- num_z(d) + seq_along(latent_names(d))
  extreme <- lapply(5:8, function(pt) {
    par <- gen_point(d, 100L * d$prior_dist + pt)
    par[latent] <- sample(c(-1, 1), length(latent), TRUE) * runif(length(latent), 3, 5)
    par
  })
  list(moderate = moderate, extreme = extreme)
}

local({
  for (family in names(SHRINKAGE)) for (link in c("identity", "probit", "logit")) for (weighted in c(FALSE, TRUE)) {
    info <- paste(family, link, if (weighted) "weighted")
    d <- shrinkage_data(family, link, weighted)
    points <- shrinkage_points(d)

    # the gradient against the value; at the extreme points the value reaches
    # 1e8, whose rounding a longer step keeps below the tolerance, unless that
    # step crosses the corner of laplace's and lasso's density, which a shorter
    # one stays clear of
    worst <- c(moderate = max(vapply(points$moderate, function(par) fd_error(d, par), 0)),
               extreme = max(vapply(points$extreme, function(par) min(fd_error(d, par, h = 1e-4), fd_error(d, par)), 0)))
    cat(sprintf("  FD [%-32s] dim=%2d worst rel err = %.2e, %.2e\n", info, model_dim(d), worst[1L], worst[2L]))
    expect_true(worst[["moderate"]] < fd_tol, info = info)
    expect_true(worst[["extreme"]] < 1e-3, info = info)

    # the value against the densities, up to one constant, each point to the
    # rounding of its own value
    points <- c(points$moderate, points$extreme)
    values <- vapply(points, function(par) C_grad(d, par)$value, 0)
    constants <- values - vapply(points, function(par) shrinkage_value(d, par), 0)
    off <- abs(constants - constants[1L]) / pmax(abs(values), abs(values[1L]))
    expect_true(max(off) < 1e-12, info = sprintf("%s: the constant varies by %.2g of the value", info, max(off)))

    # a stored draw read back
    for (par in points) {
      oracle <- shrinkage_oracle(d, par)
      stored <- C_row(d, par, FALSE)
      raw <- C_row(d, par, TRUE)
      expect_equal(unname(stored$row[paste0("beta.", 1:4)]), oracle$beta, tolerance = 1e-12, info = info)
      expect_equal(stored$fixed, as.vector(d$X %*% oracle$beta), tolerance = 1e-12, info = info)
      expect_equal(stored$aux, if (link == "identity") oracle$sigma, tolerance = 1e-12, info = info)
      expect_identical(raw[c("fixed", "aux")], stored[c("fixed", "aux")], info = info)
      # the raw rows lead, one per coordinate, and the others follow unchanged
      expect_identical(names(raw$row), c(names(raw$row)[seq_along(par)], names(stored$row)), info = info)
      expect_identical(raw$row[-seq_along(par)], stored$row, info = info)
      expect_equal(raw$row[seq_len(num_coef_coordinates(d))],
                   c(setNames(oracle$z, paste0("z_beta.", seq_along(oracle$z))), oracle$latents),
                   tolerance = 1e-12, info = info)
      expect_identical(names(raw$row)[num_coef_coordinates(d) + 1L], "z_b.1", info = info)
    }
  }
})

# A horseshoe coefficient whose scale before the slab is past exp(709) times the
# slab's takes the slab's own, with a finite value and gradient.
local({
  for (family in c("hs", "hs_plus")) {
    d <- shrinkage_data(family)
    par <- gen_point(d, 9L)
    at <- setNames(seq_along(latent_names(d)), latent_names(d)) + num_z(d)
    par[at[["local.2.3"]]] <- 1600
    beta <- C_row(d, par, FALSE)$row[["beta.3"]]
    expect_equal(beta, d$prior_scale[3L] * par[3L] * d$slab_scale * exp(par[at[["caux.1"]]] / 2), tolerance = 1e-12, info = family)
    result <- C_grad(d, par)
    expect_true(is.finite(result$value) && all(is.finite(result$gradient)), info = family)
    expect_true(fd_error(d, par) < fd_tol, info = family)
  }
})

# A factor of exactly 0 zeroes its coefficient's product and not its own
# derivative.
local({
  d <- shrinkage_data("product_normal")
  par <- gen_point(d, 10L)
  zero <- 4L  # the second factor of the second coefficient
  par[zero] <- 0
  expect_identical(C_row(d, par, FALSE)$row[["beta.2"]], d$prior_mean[2L])
  expect_true(abs(C_grad(d, par)$gradient[zero]) > 0.1)
  expect_true(fd_error(d, par) < fd_tol)
})

# laplace's and lasso's densities are those of rstanarm's, a normal with
# variance 2 scale^2 mix, mix exponential(1), with mix integrated out; under
# lasso scale is the coefficient's times one_over_lambda.
local({
  for (family in c("laplace", "lasso")) {
    d <- shrinkage_data(family)
    par <- gen_point(d, 14L)
    latent <- num_z(d) + seq_along(latent_names(d))
    scale <- d$prior_scale * exp(sum(par[latent]))
    flat <- replace(d, c("prior_dist", "coef_coordinate_scale"), list(0L, rep(1, d$K)))
    flat_at <- function(beta) C_grad(flat, c(beta, par[-c(1:4, latent)]))
    # the prior's log density at coefficients beta, up to a constant
    log_prior <- function(beta) {
      z <- (beta - d$prior_mean) / scale
      origin <- ifelse(d$coef_coordinate_scale < d$prior_scale, d$prior_mean, 0)
      C_grad(d, replace(par, 1:4, (d$prior_scale * z + origin) / d$coef_coordinate_scale))$value - flat_at(beta)$value
    }
    mixture <- function(beta) sum(vapply(1:4, function(k)
      log(integrate(function(mix) dnorm(beta[k], d$prior_mean[k], scale[k] * sqrt(2 * mix)) * dexp(mix), 0, Inf,
                    rel.tol = 1e-10)$value), 0))
    at <- list(c(1, -0.5, 0.4, 0.2), c(-3, 1.5, 6, -0.9), c(9, 2.4, -5, 1.6))
    off <- vapply(at, log_prior, 0) - vapply(at, mixture, 0)
    expect_equal(off, rep(off[1L], 3L), tolerance = 1e-7, info = family)

    # its corner: at the location the prior adds nothing to the gradient, and to
    # either side it pulls back by 1 in the coordinate's unit
    k <- 1L  # location 0, coordinate scale the prior's
    slope <- function(u) {
      at_u <- replace(par, k, u)
      beta <- C_row(d, at_u, FALSE)$row[paste0("beta.", 1:4)]
      C_grad(d, at_u)$gradient[k] - flat_at(beta)$gradient[k] * scale[k]
    }
    expect_equal(vapply(c(-1e-3, 0, 1e-3), slope, 0), c(1, 0, -1), tolerance = 1e-9, info = family)
  }
})

# With no coefficient there is nothing to add: the target is a normal prior's.
local({
  for (family in names(SHRINKAGE)) {
    d <- shrinkage_data(family)
    d$K <- 0L
    d$X <- d$X[, 0L]
    for (field in c("prior_scale", "prior_mean", "prior_df", "prior_df2", "coef_coordinate_scale")) d[[field]] <- double(0)
    d$num_normals <- integer(0)
    normal <- d
    normal$prior_dist <- 1L
    par <- gen_point(d, 11L)
    expect_identical(C_grad(d, par), C_grad(normal, par), info = family)
    expect_identical(C_row(d, par, TRUE), C_row(normal, par, TRUE), info = family)
  }
})

# A family the engine does not know is refused, as are counts of normals that
# do not fit the coefficients.
local({
  d <- shrinkage_data("product_normal")
  par <- gen_point(d, 12L)
  for (counts in list(c(2L, 3L, 1L), c(2L, 3L, 0L, 5L))) {
    d$num_normals <- counts
    expect_error(C_grad(d, par), "num_normals must hold one positive count per coefficient")
  }
  for (code in c(-1L, 8L)) {
    d$prior_dist <- code
    expect_error(C_grad(d, par), "unsupported beta prior_dist")
  }
  d <- shrinkage_data("hs_plus")
  par <- gen_point(d, 12L)
  d$prior_df2 <- 1
  expect_error(C_grad(d, par), "'prior_df2' must hold one value per coefficient")
})

# A horseshoe's scale is the predictor's unit: the coefficient of a column
# divided by s is s times that of the column at the scale 1, the slab and the
# global scale as they are.
local({
  for (family in c("hs", "hs_plus")) for (link in c("identity", "logit")) {
    d <- shrinkage_data(family, link)
    spread <- 1 / d$prior_scale
    divided <- replace(d, c("X", "prior_scale"), list(sweep(d$X, 2L, spread, "/"), rep(1, d$K)))
    par <- gen_point(d, 13L)
    expect_equal(C_grad(divided, par), C_grad(d, par), tolerance = 1e-12, info = paste(family, link))
    beta <- paste0("beta.", 1:4)
    expect_equal(C_row(divided, par, FALSE)$row[beta], C_row(d, par, FALSE)$row[beta] * spread, tolerance = 1e-12,
                 info = paste(family, link))
  }
})

# ---- (e) MOVES -------------------------------------------------------------
# The latents of the coefficients' prior lie between the coefficients and the
# group effects, where the other priors have nothing, so a move that counted
# its place from the coefficients would change them. The ridge move changes the
# standardized effects and the group scales, and the level move the standardized
# effects; every other coordinate stays as it was. The first leaves the linear
# predictor alone, the second lowers it by the shift, and with the offset raised
# by the shift changes the log density by its factor's quadratic.
local({
  ridge_move_check <- function(d, par, seed) .Call(stan4bart:::C_stan4bart_ridge_move_check, d, par, seed)
  level_factor <- function(d, par, shift) .Call(stan4bart:::C_stan4bart_level_factor, d, par, shift)
  level_move_check <- function(d, par, seed, shift)
    .Call(stan4bart:::C_stan4bart_level_move_check, d, par, seed, shift)
  shift <- 0.7
  for (family in names(SHRINKAGE)) for (link in c("identity", "probit", "logit")) {
    d <- shrinkage_data(family, link)
    raised <- replace(d, "offset_", list(d$offset_ + shift))
    z_b <- num_coef_coordinates(d) + seq_len(d$q)
    tau <- model_dim(d) - (link == "identity") - d$t + seq_len(d$t)
    for (pt in 1:3) {
      info <- paste(family, link, pt)
      par <- gen_point(d, 200L * d$prior_dist + pt)

      ridge <- ridge_move_check(d, par, pt)
      expect_identical(which(ridge$after != par), c(z_b, tau), info = info)
      expect_equal(ridge$eta_after, ridge$eta_before, tolerance = 1e-12, info = info)

      level <- level_factor(d, par, shift)
      expect_identical(which(level$moved != par), z_b, info = info)
      expect_equal(level$moved_mean, level$mean - shift, tolerance = 1e-12, info = info)
      before <- C_grad(d, par)$value
      change <- C_grad(raised, level$moved)$value - before
      quadratic <- level$omega * shift * (level$a - shift / 2)
      expect_true(abs(change - quadratic) <= 1e-11 * (1 + abs(before)),
                  info = sprintf("%s: %.6g against %.6g", info, change, quadratic))
      # the sampler's own move, whose one block takes the whole shift
      expect_identical(level_move_check(d, par, pt, shift)$moved, level$moved, info = info)
    }
  }
})

# ---- (f) EFFECT MAP --------------------------------------------------------
# A block (design R, map A) and the block (design R A, no map) have one
# likelihood and one prior in the same coordinates. The maps are what centering
# and scaling two slopes beside an intercept gives: the first slope far from
# zero and of another scale than the second. The last block is two shares that
# add up to 1 with no intercept, whose map changes the direction of its level:
# (1, 1) for the design, and the units for the design as read.
local({
  set.seed(20261227L)
  N <- 60L
  X <- matrix(rnorm(N * 2L), N, 2L)
  slopes <- cbind(30 + 4 * rnorm(N), -2 + 0.05 * rnorm(N))
  g <- sample.int(6L, N, replace = TRUE)
  map_of <- function(from, unit) rbind(c(1, -from / unit), cbind(0, diag(1 / unit, length(unit))))
  as_read <- function(slopes, from, unit) sweep(sweep(slopes, 2L, from), 2L, unit, "/")
  from <- c(29, -2.1)
  unit <- c(3.9, 0.06)
  one <- 1L
  shares <- cbind(runif(N), 0)
  shares[, 2L] <- 1 - shares[, 1L]
  share_unit <- c(0.3, 0.2)
  mapped <- list(list(nc = 3L, group = g, slopes = slopes, map = map_of(from, unit)),
                 list(nc = 1L, group = rep_len(1:4, N), slopes = NULL),
                 list(nc = 2L, group = rep_len(1:5, N), slopes = slopes[, one, drop = FALSE],
                      map = map_of(from[one], unit[one])),
                 list(nc = 2L, group = rep_len(1:7, N), design = shares, map = diag(1 / share_unit),
                      direction = share_unit))
  read <- list(list(nc = 3L, group = g, slopes = as_read(slopes, from, unit)),
               mapped[[2L]],
               list(nc = 2L, group = rep_len(1:5, N),
                    slopes = as_read(slopes[, one, drop = FALSE], from[one], unit[one])),
               list(nc = 2L, group = rep_len(1:7, N), design = sweep(shares, 2L, share_unit, "/"),
                    direction = share_unit))
  level_factor <- function(d, par, shift) .Call(stan4bart:::C_stan4bart_level_factor, d, par, shift)
  covariance <- function(theta, nc) tcrossprod(replace(matrix(0, nc, nc), lower.tri(diag(nc), TRUE), theta))

  for (link in c("identity", "probit", "logit")) {
    y <- switch(link, identity = rnorm(N, 0, 2), probit = rnorm(N), logit = rbinom(N, 1L, 0.4))
    data_of <- function(blocks) build_stan_data(N, X, y, blocks, link != "identity", is_logit = link == "logit")
    d <- data_of(mapped)
    reference <- data_of(read)
    for (pt in 1:4) {
      info <- paste(link, pt)
      par <- gen_point(d, 300L + pt)
      expect_true(fd_error(d, par) < fd_tol, info = info)
      expect_equal(C_grad(d, par), C_grad(reference, par), tolerance = 1e-10, info = info)

      row <- C_row(d, par, FALSE)$row
      row_read <- C_row(reference, par, FALSE)$row
      own <- !startsWith(names(row), "b.") & !startsWith(names(row), "theta_L.")
      expect_identical(row[own], row_read[own], info = info)
      b_end <- cumsum(d$p * d$l)
      theta_end <- cumsum(choose(d$p + 1L, 2L))
      for (i in seq_len(d$t)) {
        nc <- d$p[i]
        map <- if (is.null(mapped[[i]]$map)) diag(nc) else mapped[[i]]$map
        effects <- function(row) matrix(row[paste0("b.", seq.int(to = b_end[i], length.out = nc * d$l[i]))], nc)
        factor <- function(row) unname(row[paste0("theta_L.", seq.int(to = theta_end[i], length.out = choose(nc + 1L, 2L)))])
        expect_equal(effects(row), map %*% effects(row_read), tolerance = 1e-12, info = paste(info, "block", i))
        expect_equal(covariance(factor(row), nc), map %*% covariance(factor(row_read), nc) %*% t(map),
                     tolerance = 1e-10, info = paste(info, "block", i))
        expect_true(all(diag(replace(matrix(0, nc, nc), lower.tri(diag(nc), TRUE), factor(row))) > 0),
                    info = paste(info, "block", i))
      }

      # the moves: one coordinate change under either form, and the linear
      # predictor held or lowered by the shift under the mapped one
      shift <- c(0.7, -0.2, 0.4, 0.3)
      level <- level_factor(d, par, shift)
      expect_equal(level, level_factor(reference, par, shift), tolerance = 1e-10, info = info)
      expect_equal(level$moved_mean, level$mean - sum(shift), tolerance = 1e-10, info = info)
      ridge <- .Call(stan4bart:::C_stan4bart_ridge_move_check, d, par, pt)
      expect_false(identical(ridge$after, par), info = info)
      expect_equal(ridge$eta_after, ridge$eta_before, tolerance = 1e-10, info = info)
    }
  }

  # a map that does not fit the blocks is refused
  d$effect_map <- d$effect_map[-1L]
  expect_error(C_grad(d, par), "'effect_map' must hold one square matrix per block")
})

# ---- (g) RESIDUAL SD'S PRIOR ------------------------------------------------

# The prior on the residual sd is its density at sigma, whatever its location:
# the log density less the flat prior's at the same sigma and the same other
# parameters is the log of the prior's at sigma and of sigma's derivative in the
# coordinate, which is a constant times sigma. The points hold sigma on both
# sides of each positive location; hs reads sigma as its coefficients' scale.
local({
  point_at <- function(d, par, sigma) {
    # log(sigma) is linear in the coordinate, the last
    log_sigma_at <- function(u) log(C_row(d, c(par[-length(par)], u), FALSE)$aux)
    from <- log_sigma_at(0)
    c(par[-length(par)], (log(sigma) - from) / (log_sigma_at(1) - from))
  }
  targets <- list(groups = fixtures$nc2$data, hs = shrinkage_data("hs"))
  sigmas <- c(0.02, 0.3, 0.9, 1, 1.4, 3, 8)
  for (nm in names(targets)) for (location in c(-2, 0, 0.3, 1, 6)) for (scale in c(0.2, 1, 5)) for (df in c(NA, 3)) {
    info <- sprintf("%s, %s(%g, %g)", nm, if (is.na(df)) "normal" else "student_t", location, scale)
    d <- targets[[nm]]
    d$prior_dist_for_aux <- if (is.na(df)) 1L else 2L
    d$prior_mean_for_aux <- location
    d$prior_scale_for_aux <- scale
    d$prior_df_for_aux <- if (is.na(df)) 0 else df
    flat <- d
    flat$prior_dist_for_aux <- 0L
    flat$prior_scale_for_aux <- 0
    par <- gen_point(d, 17L)
    prior <- function(sigma) {
      z <- (sigma - location) / scale
      if (is.na(df)) dnorm(z, log = TRUE) else dt(z, df, log = TRUE)
    }
    points <- lapply(sigmas, function(sigma) point_at(d, par, sigma))
    expect_equal(vapply(points, function(at) C_row(d, at, FALSE)$aux, 0), sigmas, tolerance = 1e-12, info = info)
    off <- vapply(seq_along(sigmas), function(i)
      C_grad(d, points[[i]])$value - C_grad(flat, point_at(flat, par, sigmas[i]))$value - prior(sigmas[i]), 0)
    size <- abs(vapply(points, function(at) C_grad(d, at)$value, 0))
    expect_true(max(abs(off - off[4L]) / pmax(size, size[4L], 1)) < 1e-12, info = info)
    # sigma of 0.02 puts the likelihood's slope far above the rest
    expect_true(max(vapply(points[-1L], function(at) fd_error(d, at), 0)) < fd_tol, info = info)
    # the raw row is the value the prior reads
    raw <- vapply(points, function(at) C_row(d, at, TRUE)$row[["aux_unscaled.1"]], 0)
    expect_equal(raw, (sigmas - location) / scale, tolerance = 1e-12, info = info)
  }
})

# Without group effects the target in sigma is closed: n rows of positive
# weight, S the weighted sum of squared residuals at the coefficients,
# -n log(sigma) - S / (2 sigma^2), the log of the prior's density and
# log(sigma), sigma's derivative in a coordinate linear in log(sigma). The
# comparison above, with a flat prior in the same build, cannot see that last
# term missing.
local({
  priors <- list(
    flat = list(0L, 0, 0, 0, function(sigma) 0 * sigma),
    exponential = list(3L, 0, 2, 0, function(sigma) dexp(sigma, 1 / 2, log = TRUE)),
    normal = list(1L, 1, 0.5, 0, function(sigma) dnorm(sigma, 1, 0.5, log = TRUE)),
    "normal below 0" = list(1L, -1, 2, 0, function(sigma) dnorm(sigma, -1, 2, log = TRUE)),
    student_t = list(2L, 1, 0.5, 3, function(sigma) dt((sigma - 1) / 0.5, 3, log = TRUE)))
  for (nm in names(priors)) {
    d <- fixtures$fe$data
    d[paste0("prior_", c("dist", "mean", "scale", "df"), "_for_aux")] <- priors[[nm]][1:4]
    par <- gen_point(d, 19L)
    rest <- vapply(seq(-2, 2, by = 0.5), function(u) {
      par[length(par)] <- u
      stored <- C_row(d, par, FALSE)
      sigma <- stored$aux
      S <- sum((d$y - d$offset_ - stored$fixed)^2)
      C_grad(d, par)$value - (-d$N * log(sigma) - S / (2 * sigma^2) + priors[[nm]][[5L]](sigma) + log(sigma))
    }, 0)
    expect_equal(rest, rep(rest[1L], length(rest)), tolerance = 1e-10, info = nm)
  }
})

# ---- (h) COVARIANCE PRIOR --------------------------------------------------
# Against the same target with every shape, regularization and concentration 1,
# the value holds each term's own: shape - 1 times the log of its tau,
# concentration - 1 of each of its columns times the log of that column's zeta,
# and regularization - 1 times the logs of the partial correlations' Beta
# densities, log(rho (1 - rho)) for its first and log(1 - rho) for the others.
# Its own scale multiplies its factor and its effects.
local({
  d <- fixtures$own_priors$data
  ones <- d
  for (field in c("shape", "regularization", "concentration")) ones[[field]][] <- 1
  unscaled <- d
  unscaled$scale[] <- 1
  # PRECONDITION: no term's values are another's
  for (field in c("shape", "scale", "regularization", "concentration"))
    expect_identical(anyDuplicated(d[[field]]), 0L, info = field)
  expect_identical(d$p, c(2L, 1L, 3L))

  sizes <- c(before = num_coef_coordinates(d) + d$q + len_z_T(d), rho = sum(d$p) - d$t,
             zeta = length(d$concentration), tau = d$t, aux = 1L)
  part <- factor(rep(names(sizes), sizes), names(sizes))
  for (pt in 1:3) {
    par <- gen_point(d, 23L * pt)
    free <- split(par, part)
    log_rho <- plogis(free$rho, log.p = TRUE)
    log_rest <- plogis(-free$rho, log.p = TRUE)
    expected <- sum((d$shape - 1) * free$tau) + sum((d$concentration - 1) * free$zeta) +
      # the first of these for the pair, the other two for the three
      sum((d$regularization - 1) * c(log_rho[1L] + log_rest[1L], log_rho[2L] + sum(log_rest[2:3])))
    expect_equal(C_grad(d, par)$value - C_grad(ones, par)$value, expected, tolerance = 1e-10, info = pt)

    own <- C_row(d, par, FALSE)$row
    unit <- C_row(unscaled, par, FALSE)$row
    ratio <- function(name) unname((own / unit)[startsWith(names(own), name)])
    expect_equal(ratio("theta_L"), rep(d$scale, d$p * (d$p + 1L) / 2L), tolerance = 1e-12, info = pt)
    expect_equal(ratio("b."), rep(d$scale, d$p * d$l), tolerance = 1e-12, info = pt)
  }

  # a value too few or too many is refused, not read past
  for (field in c("shape", "scale", "regularization", "concentration"))
    for (values in list(d[[field]][-1L], c(d[[field]], 1))) {
      wrong <- d
      wrong[[field]] <- values
      expect_error(C_grad(wrong, par), "must hold one value per block", info = field)
    }
})

# The prior of a term's covariance is the one decov() describes. With s the
# term's tau times its scale and sigma, the variances of its p columns add up to
# p s^2 and are split in shares that are Dirichlet(concentration), and the
# correlations are LKJ(regularization), of density det(R)^(regularization - 1),
# independent of the shares.
#   The coordinates: with every weight 0 the target is the prior alone, which is
# the density of the independent draws below.
#   The variances: at any point the shares are the column's zetas over their sum.
#   The correlations: over draws of the coordinates each one, r, has (1 + r) / 2
# Beta(b, b), b = regularization + (p - 2) / 2, and the squared multiple
# correlation of each column on the others is Beta((p - 1) / 2, regularization).
# Both hold of an LKJ matrix for every pair and every column, so a prior that
# depends on the order of the columns fails them in one of its places.
local({
  set.seed(20261228L)
  N <- 12L
  sigma <- 1.7
  n_draws <- 4000L
  lower <- function(theta, p) replace(matrix(0, p, p), lower.tri(diag(p), TRUE), theta)
  for (p in 2:5) for (own in c(FALSE, TRUE)) {
    info <- paste(p, "columns", if (own) "with their own values")
    regularization <- if (own) 2.5 else 1
    concentration <- if (own) c(0.8, 3, 1.5, 2, 1.2)[seq_len(p)] else rep(1, p)
    shape <- if (own) 3 else 1
    scale <- if (own) 0.6 else 1
    d <- build_stan_data(N, matrix(0, N, 0L), rnorm(N),
                         list(list(nc = p, group = rep_len(1:2, N), slopes = matrix(rnorm(N * (p - 1L)), N),
                                   shape = shape, scale = scale, regularization = regularization,
                                   concentration = concentration)), FALSE, weights = double(N))
    # the partial correlations' Beta densities: the first pair's, then one for
    # each further row of the factor
    later <- seq_len(p - 2L)
    beta_1 <- c(regularization + (p - 2) / 2, (later + 1) / 2)
    beta_2 <- c(regularization + (p - 2) / 2, regularization + (p - 2 - later) / 2)
    draw <- function() list(normal = rnorm(d$q + len_z_T(d)), rho = rbeta(p - 1L, beta_1, beta_2),
                            zeta = rgamma(p, concentration), tau = rgamma(1L, shape))
    free <- function(at) c(at$normal, qlogis(at$rho), log(at$zeta), log(at$tau), log(sigma))
    draws <- lapply(seq_len(n_draws), function(i) draw())

    log_prior <- function(at)
      sum(dnorm(at$normal, log = TRUE)) + sum(dbeta(at$rho, beta_1, beta_2, log = TRUE) + log(at$rho * (1 - at$rho))) +
      sum(dgamma(at$zeta, concentration, log = TRUE) + log(at$zeta)) + dgamma(at$tau, shape, log = TRUE) + log(at$tau)
    rest <- vapply(draws[1:20], function(at) C_grad(d, free(at))$value - log_prior(at), 0)
    expect_equal(rest, rep(rest[1L], 20L), tolerance = 1e-9, info = info)

    Sigma <- vapply(draws, function(at) {
      row <- C_row(d, free(at), FALSE)$row
      tcrossprod(lower(row[startsWith(names(row), "theta_L.")], p))
    }, matrix(0, p, p))
    variances <- matrix(apply(Sigma, 3L, diag), p)
    shares <- sweep(variances, 2L, colSums(variances), "/")
    expect_equal(shares, vapply(draws, function(at) at$zeta / sum(at$zeta), double(p)), tolerance = 1e-10, info = info)
    expect_equal(colSums(variances), vapply(draws, function(at) p * (at$tau * scale * sigma)^2, 0), tolerance = 1e-10,
                 info = info)

    correlations <- array(apply(Sigma, 3L, cov2cor), dim(Sigma))
    multiple <- matrix(1 - 1 / apply(correlations, 3L, function(R) diag(solve(R))), p)
    far <- function(x, ...) ks.test(x, ...)$p.value
    p_values <- c(
      share = vapply(seq_len(p), function(j)
        far(shares[j, ], pbeta, concentration[j], sum(concentration[-j])), 0),
      multiple = vapply(seq_len(p), function(j) far(multiple[j, ], pbeta, (p - 1) / 2, regularization), 0),
      correlation = combn(p, 2L, function(jk) far((1 + correlations[jk[1L], jk[2L], ]) / 2, pbeta, beta_1[1L], beta_1[1L])))
    expect_true(all(p_values > 1e-4),
                info = paste0(info, ": ", paste(names(p_values), signif(p_values, 2), collapse = ", ")))
  }
})
