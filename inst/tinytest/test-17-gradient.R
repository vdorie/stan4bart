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

# ---- build a marshaled Stan data list -------------------------------------
#
# blocks: list of list(nc =, group = <int 1..n_levels>, slopes = N x (nc-1) or
# NULL). Z columns follow make_b's convention: block bi, level j (0-based), coef
# c -> col boff[bi] + j*nc + c, so the hand functor's make_b and this Z agree.
build_stan_data <- function(N, X, y, blocks, is_binary,
                            weights = NULL, is_logit = FALSE, offset = numeric(N),
                            prior_dist = 1L, prior_scale = NULL, prior_df = NULL,
                            prior_mean = NULL, coef_coordinate_scale = NULL,
                            prior_dist_for_aux = 3L, prior_scale_for_aux = 1.0,
                            prior_mean_for_aux = 0.0, prior_df_for_aux = 0.0) {
  K <- ncol(X)
  t <- length(blocks)
  if (is.null(prior_scale)) prior_scale <- rep(2.5, K)
  if (is.null(prior_df))    prior_df    <- rep(3, K)
  if (is.null(prior_mean))  prior_mean  <- rep(0, K)
  if (is.null(coef_coordinate_scale)) coef_coordinate_scale <- prior_scale

  if (t > 0L) {
    p <- vapply(blocks, function(b) as.integer(b$nc), integer(1))
    l <- vapply(blocks, function(b) as.integer(max(b$group)), integer(1))
    boff <- c(0L, cumsum(p * l))
    cols <- vector("list", N); vals <- vector("list", N)
    for (i in seq_len(N)) {
      ci <- integer(0); vi <- numeric(0)
      for (bi in seq_len(t)) {
        b <- blocks[[bi]]; nc <- b$nc
        lev <- b$group[i] - 1L
        design <- c(1, if (nc > 1L) as.numeric(b$slopes[i, ]) else numeric(0))
        base <- boff[bi] + lev * nc
        ci <- c(ci, base + 0:(nc - 1L)); vi <- c(vi, design)
      }
      o <- order(ci); cols[[i]] <- ci[o]; vals[[i]] <- vi[o]
    }
    w <- unlist(vals); v <- as.integer(unlist(cols))
    u <- c(0L, cumsum(vapply(cols, length, integer(1))))
    q <- sum(p * l)
    len_theta_L <- sum(choose(p, 2) + p)
    len_concentration <- sum(p[p > 1])
    len_regularization <- sum(p > 1)
    shape <- rep(1, t); scale <- rep(1, t)
    concentration <- rep(1, len_concentration)
    regularization <- rep(1, len_regularization)
  } else {
    p <- integer(0); l <- integer(0); q <- 0L
    w <- numeric(0); v <- integer(0); u <- rep(0L, N + 1L)
    len_theta_L <- 0L; len_concentration <- 0L; len_regularization <- 0L
    shape <- numeric(0); scale <- numeric(0)
    concentration <- numeric(0); regularization <- numeric(0)
  }

  has_weights <- !is.null(weights)
  list(
    N = as.integer(N), K = as.integer(K), X = X,
    len_y = as.integer(N), lb_y = -Inf, ub_y = Inf, y = as.numeric(y),
    # the response's link: 0 identity, 1 probit, 2 logit
    has_intercept = 0L, link = if (is_logit) 2L else if (is_binary) 1L else 0L,
    prior_dist = as.integer(prior_dist), prior_dist_for_intercept = 0L,
    prior_dist_for_aux = as.integer(prior_dist_for_aux),
    has_weights = as.integer(has_weights),
    weights = if (has_weights) as.numeric(weights) else numeric(0),
    offset_ = as.numeric(offset),
    prior_scale = as.numeric(prior_scale), prior_scale_for_intercept = 1.0,
    prior_scale_for_aux = as.numeric(prior_scale_for_aux),
    prior_mean = as.numeric(prior_mean), prior_mean_for_intercept = 0.0,
    prior_mean_for_aux = as.numeric(prior_mean_for_aux),
    prior_df = as.numeric(prior_df), prior_df_for_intercept = 1.0,
    coef_coordinate_scale = as.numeric(coef_coordinate_scale),
    prior_df_for_aux = as.numeric(prior_df_for_aux),
    global_prior_df = 1.0, global_prior_scale = 1.0, slab_df = 1.0, slab_scale = 1.0,
    num_normals = integer(0),
    t = as.integer(t), p = as.integer(p), l = as.integer(l), q = as.integer(q),
    len_theta_L = as.integer(len_theta_L),
    shape = as.numeric(shape), scale = as.numeric(scale),
    len_concentration = as.integer(len_concentration),
    concentration = as.numeric(concentration),
    len_regularization = as.integer(len_regularization),
    regularization = as.numeric(regularization),
    num_non_zero = as.integer(length(w)),
    w = as.numeric(w), v = as.integer(v), u = as.integer(u),
    # every block's design leads with its intercept
    has_level_direction = rep(1L, t),
    level_direction = as.numeric(unlist(lapply(p, function(nc) c(1, double(nc - 1L)))))
  )
}

# length of the onion directions z_T implied by the block sizes
len_z_T <- function(d) sum(vapply(d$p, function(pi) if (pi >= 3L) (pi - 2L) * (pi - 1L) else 0L, integer(1)))

# unconstrained-vector dimension implied by the geometry
model_dim <- function(d) {
  len_rho <- sum(d$p) - d$t
  d$K + d$q + len_z_T(d) + len_rho + d$len_concentration + d$t + (if (d$link != 0L) 0L else 1L)
}

# a random unconstrained point with well-conditioned per-segment scales
gen_point <- function(d, seed) {
  set.seed(seed)
  p <- d$p; t <- d$t
  len_rho <- sum(p) - t
  c(rnorm(d$K, 0, 0.7),                # u_beta
    rnorm(d$q, 0, 0.7),                # z_b
    rnorm(len_z_T(d), 0, 1.0),        # z_T
    rnorm(len_rho, 0, 0.9),           # rho_free
    rnorm(d$len_concentration, 0, 0.5),# zeta_free
    rnorm(t, 0, 0.5),                 # tau_free
    if (d$link != 0L) numeric(0) else rnorm(1, 0, 0.4))  # aux_unscaled_free
}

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

  nc1 <- list(nc = 1L, group = g1, slopes = NULL)
  nc2 <- list(nc = 2L, group = g1, slopes = s1)
  nc3 <- list(nc = 3L, group = g1, slopes = s2)
  nc1b <- list(nc = 1L, group = g2, slopes = NULL)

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
                                                                coef_coordinate_scale = c(2.5, 0.4)))
  )
}

fixtures <- make_fixtures()
n_points <- 4L
h <- 1e-5

# ---- (a) FD GATE -----------------------------------------------------------
# central differences of the hand value vs the hand gradient; require
# max |fd - grad| / max(|grad|, 1) < fd_tol per fixture.
fd_tol <- 1e-6

# gradient matches central finite differences on every tier
local({
  worst_overall <- 0
  for (nm in names(fixtures)) {
    d <- fixtures[[nm]]$data
    dim <- model_dim(d)
    worst <- 0
    for (pt in seq_len(n_points)) {
      par <- gen_point(d, 20260715L + pt * 101L + which(names(fixtures) == nm))
      g <- C_grad(d, par)$gradient
      fd <- numeric(dim)
      for (j in seq_len(dim)) {
        pp <- par; pp[j] <- pp[j] + h
        pm <- par; pm[j] <- pm[j] - h
        fd[j] <- (C_grad(d, pp)$value - C_grad(d, pm)$value) / (2 * h)
      }
      rel <- abs(fd - g) / pmax(abs(g), 1)
      worst <- max(worst, max(rel))
    }
    cat(sprintf("  FD [%-19s] dim=%2d worst rel err = %.2e\n", nm, dim, worst))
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
  for (nm in c("nc_mixed", "nc3_onion", "binary")) {
    d <- fixtures[[nm]]$data
    z_b_index <- d$K + seq_len(d$q)
    boff <- c(0L, cumsum(d$p * d$l))
    for (seed in 1:3) {
      par <- C_start(d, seed, init_r)
      expect_identical(par, C_start(d, seed, init_r))
      expect_equal(length(par), model_dim(d))
      expect_true(all(abs(par[-z_b_index]) < init_r), info = nm)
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
    stan4bart:::install_bart_range(sampler, captured$control.common$range_bart)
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
