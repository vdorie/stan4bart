# The shared level move: a constant added to the forest and taken off the
# random-effect blocks' levels leaves the likelihood alone, and the BART
# sampler draws it from the leaf prior and the factor the blocks give it. The
# engine's half is tested in dbarts; this file tests stan4bart's half.
#   (1) the factor: along the move with the offset raised by the same amount,
#       the log density changes by exactly the quadratic each block's factor
#       states, and the linear predictor not at all;
#   (2) the move: the sampler's factor is the blocks' combined, its split sums
#       to the shift and has the conditional it claims, and the frozen sampler
#       continues from the moved position with the offset raised by the shift;
#   (3) the fit: the move runs from the first sampling draw and on every one
#       after, not in warmup, and changes nothing where it cannot run.

level_factor <- function(d, par, shift) .Call(stan4bart:::C_stan4bart_level_factor, d, par, shift)
level_move_check <- function(d, par, seed, shift)
  .Call(stan4bart:::C_stan4bart_level_move_check, d, par, seed, shift)
ridge_move_check <- function(d, par, seed) .Call(stan4bart:::C_stan4bart_ridge_move_check, d, par, seed)
log_density <- function(d, par) .Call(stan4bart:::C_stan4bart_logdensity_grad, d, par)$value

set.seed(37)
n <- 150L
df <- data.frame(g1 = factor(sample(6L, n, TRUE)), g2 = factor(sample(5L, n, TRUE)),
                 g3 = factor(sample(4L, n, TRUE)), g4 = factor(sample(5L, n, TRUE)),
                 g5 = factor(sample(4L, n, TRUE)), f = factor(sample(c("a", "b", "c"), n, TRUE)),
                 x = rnorm(n), w = rnorm(n), x1 = runif(n), x2 = runif(n))
df$y <- with(df, sin(3 * x1) + x2 + 0.5 * x + rnorm(6L)[g1] + rnorm(5L)[g2] + rnorm(n, sd = 0.3))
df$yb <- as.integer(df$y > median(df$y))

# The parametric data list a fit builds, read where the chains are started.
fit_data <- function(formula, ...) {
  captured <- NULL
  invisible(suppressMessages(trace("stan4bart_fit_chains", where = asNamespace("stan4bart"),
                                   print = FALSE,
                                   tracer = function() captured <<- parent.frame()$data.stan)))
  tryCatch(stan4bart(formula, df, verbose = -1L, chains = 1L, cores = 1L, warmup = 1L, iter = 2L,
                     seed = 1L, bart_args = list(n.trees = 3L), ...),
           finally = invisible(suppressMessages(
             untrace("stan4bart_fit_chains", where = asNamespace("stan4bart")))))
  captured
}

# blocks: an intercept and a slope, an intercept and two slopes (the onion
# construction of T), a scalar intercept, (0 + f | g) on a three-level f, and
# (0 + x | g), which has no level direction
formula <- y ~ bart(x1 + x2) + x + (1 + x | g1) + (1 + x + w | g2) + (1 | g3) + (0 + f | g4) +
  (0 + x | g5)
data_continuous <- fit_data(formula)
data_binary <- fit_data(update(formula, yb ~ .))

# The directions, found from the block designs. lme4 orders the blocks by
# their level counts, so each is found by its size and its first coefficient.
block_directions <- function(d) {
  ends <- cumsum(d$p)
  lapply(seq_len(d$t), function(i) d$level_direction[seq.int(ends[i] - d$p[i] + 1L, ends[i])])
}
directions <- block_directions(data_continuous)
expect_equal(data_continuous$t, 5L)
expect_equal(data_continuous$has_level_direction,
             as.integer(vapply(directions, function(v) any(v != 0), NA)))
expect_equal(sort(vapply(directions, paste, "", collapse = " ")),
             sort(c("1 0", "1 0 0", "1", "1 1 1", "0")))
expect_identical(data_binary$level_direction, data_continuous$level_direction)

# a position away from the origin, every coordinate in play
position <- function(d, seed) .Call(stan4bart:::C_stan4bart_initial_position, d, seed, 1)
raise_offset <- function(d, shift) {
  d$offset_ <- d$offset_ + shift
  d
}

for (case in c("continuous", "binary")) {
  d <- if (case == "continuous") data_continuous else data_binary
  par <- position(d, 3L)
  base <- log_density(d, par)
  factors <- level_factor(d, par, double(4L))
  expect_equal(factors$block, which(d$has_level_direction == 1L), info = case)
  expect_identical(factors$moved, par, info = case)
  tolerance <- 1e-9 * (1 + abs(base))

  # (1) each block alone: the log density along its move is the quadratic its
  # factor states, recovered at four points, and the linear predictor holds
  for (g in seq_along(factors$block)) {
    for (amount in c(-0.7, -0.2, 0.3, 0.9)) {
      d_g <- replace(double(4L), g, amount)
      moved <- level_factor(d, par, d_g)
      change <- log_density(raise_offset(d, amount), moved$moved) - base
      expected <- -factors$omega[g] * amount^2 / 2 + factors$omega[g] * factors$a[g] * amount
      expect_true(abs(change - expected) <= tolerance,
                  info = sprintf("%s block %d at %g: %.3g against %.3g", case, factors$block[g],
                                 amount, change, expected))
      expect_true(max(abs(moved$moved_mean - (moved$mean - amount))) <= 1e-10 * (1 + max(abs(moved$mean))),
                  info = sprintf("%s block %d at %g: the linear predictor moved", case,
                                 factors$block[g], amount))
    }
  }
  # the block without a level direction is never moved
  no_direction <- which(d$has_level_direction == 0L)
  b_ends <- cumsum(d$p * d$l)
  segment <- ncol(d$X) + seq.int(b_ends[no_direction] - d$p[no_direction] * d$l[no_direction] + 1L,
                                 b_ends[no_direction])
  all_moved <- level_factor(d, par, c(0.4, -0.3, 0.2, 0.5))
  expect_identical(all_moved$moved[segment], par[segment], info = case)

  # (2) the sampler's factor is the blocks' combined; its split sums to the
  # shift and changes the log density by the blocks' factors at the split
  shift <- 0.37
  check <- level_move_check(d, par, 11L, shift)
  expect_equal(check$precision, 1 / sum(1 / factors$omega), tolerance = 1e-12, info = case)
  expect_equal(check$location, sum(factors$a), tolerance = 1e-12, info = case)
  expect_equal(sum(check$split), shift, tolerance = 1e-12, info = case)
  change <- log_density(raise_offset(d, shift), check$moved) - base
  expected <- sum(-factors$omega * check$split^2 / 2 + factors$omega * factors$a * check$split)
  expect_true(abs(change - expected) <= tolerance, info = sprintf("%s split: %.3g against %.3g",
                                                                  case, change, expected))
  expect_identical(check$moved, level_factor(d, par, check$split)$moved, info = case)
  # the frozen sampler continues from the moved position under the moved
  # target: its next transition is a fresh sampler's from there, and that
  # target is the data's with the offset raised by the shift
  expect_identical(check$`next`, check$reference, info = case)
  expect_identical(check$next_log_density, check$reference_log_density, info = case)
  gap <- check$next_log_density - log_density(raise_offset(d, shift), check$`next`)
  expect_true(abs(gap) <= tolerance, info = sprintf("%s offset after the move: %.3g", case, gap))
}

# The split given the shift: each block's part is normal with mean
# a_g - u_g (A - S) / U and variance u_g (1 - u_g / U), u_g = 1 / omega_g.
local({
  d <- data_continuous
  par <- position(d, 5L)
  factors <- level_factor(d, par, double(4L))
  shift <- -0.8
  splits <- t(vapply(seq_len(2000L), function(seed) level_move_check(d, par, seed, shift)$split,
                     double(4L)))
  u <- 1 / factors$omega
  mean <- factors$a - u * (sum(factors$a) - shift) / sum(u)
  variance <- u * (1 - u / sum(u))
  z <- (colMeans(splits) - mean) / sqrt(variance / nrow(splits))
  ratio <- apply(splits, 2L, var) / variance
  expect_true(all(abs(z) < 5), info = paste("split mean z", paste(round(z, 2), collapse = " ")))
  expect_true(all(abs(ratio - 1) < 5 * sqrt(2 / (nrow(splits) - 1L))),
              info = paste("split variance ratio", paste(round(ratio, 3), collapse = " ")))
})

# (3) the fit. The move is switched through an unexported option.
with_level_move <- function(value, expr) {
  op <- options(stan4bart.level_move = value)
  on.exit(options(op))
  expr
}
small_fit <- function(formula, ...)
  stan4bart(formula, df, verbose = -1L, warmup = 7L, iter = 13L, bart_args = list(n.trees = 11L),
            seed = 12345L, chains = 2L, cores = 1L, ...)
both <- function(formula, ...)
  list(on = with_level_move(TRUE, small_fit(formula, ...)),
       off = with_level_move(FALSE, small_fit(formula, ...)))

# A model with random intercepts takes the move from the first sampling draw
# of every chain; warmup draws and the frozen tuning are the same either way.
fits <- both(y ~ bart(x1 + x2) + x + (1 | g1), save_warmup = TRUE)
expect_identical(fits$on$warmup, fits$off$warmup)
expect_identical(fits$on$adaptation$step_size, fits$off$adaptation$step_size)
for (chain in 1:2) {
  expect_true(any(fits$on$bart_train[, 1L, chain] != fits$off$bart_train[, 1L, chain]),
              info = paste("chain", chain))
  expect_true(fits$on$parametric["b.1", 1L, chain] != fits$off$parametric["b.1", 1L, chain],
              info = paste("chain", chain))
}
# on by default
expect_identical(small_fit(y ~ bart(x1 + x2) + x + (1 | g1))$bart_train, fits$on$bart_train)
fits <- both(yb ~ bart(x1 + x2) + x + (1 | g1))
expect_true(any(fits$on$bart_train[, 1L, ] != fits$off$bart_train[, 1L, ]))

# Where the move cannot run the switch changes nothing: no random effects, a
# block with no level direction, a user offset that replaces a part of the
# model, and a leaf the BART sampler does not move (linear or gp).
offset <- rnorm(n)
unmoved <- list(
  no_ranef = function() small_fit(y ~ bart(x1 + x2) + x),
  no_direction = function() small_fit(y ~ bart(x1 + x2) + x + (0 + x | g1)),
  offset_bart = function() offset_fit("bart"),
  offset_ranef = function() offset_fit("ranef"),
  offset_parametric = function() offset_fit("parametric"),
  linear_leaf = function()
    stan4bart(y ~ bart(x1 + x2) + x + (1 | g1), df, verbose = -1L, warmup = 7L, iter = 13L,
              bart_args = list(n.trees = 11L, leaf.prior = linear(columns = "x1")),
              seed = 12345L, chains = 2L, cores = 1L),
  gp_leaf = function()
    stan4bart(y ~ bart(x1 + x2) + x + (1 | g1), df, verbose = -1L, warmup = 7L, iter = 13L,
              bart_args = list(n.trees = 11L, leaf.prior = gp(columns = "x1")),
              seed = 12345L, chains = 2L, cores = 1L))
offset_fit <- function(type)
  stan4bart(y ~ bart(x1 + x2) + x + (1 | g1), df, offset = offset, offset_type = type,
            verbose = -1L, warmup = 7L, iter = 13L, bart_args = list(n.trees = 11L),
            seed = 12345L, chains = 2L, cores = 1L)
for (name in names(unmoved)) {
  on <- with_level_move(TRUE, unmoved[[name]]())
  off <- with_level_move(FALSE, unmoved[[name]]())
  expect_identical(on$bart_train, off$bart_train, info = name)
  expect_identical(on$parametric, off$parametric, info = name)
}
# an offset that is added keeps the move, and so does one in place of the fixed
# effects, which leaves the intercepts and the forest
for (type in c("default", "fixef"))
  expect_true(any(with_level_move(TRUE, offset_fit(type))$bart_train !=
                  with_level_move(FALSE, offset_fit(type))$bart_train), info = type)

expect_error(with_level_move("yes", small_fit(y ~ bart(x1 + x2) + x + (1 | g1))),
             "'stan4bart.level_move' must be TRUE or FALSE")

# The move runs on every sampling iteration, not only the first: the
# intercepts' mean, which the two blocks alone trade only slowly (lag-1
# autocorrelation near 0.97 with the move off), mixes.
local({
  set.seed(38)
  df <- data.frame(g = factor(sample(10L, n, TRUE)), x = rnorm(n), x1 = runif(n), x2 = runif(n))
  df$y <- with(df, sin(3 * x1) + x2 + 0.5 * x + rnorm(10L)[g] + rnorm(n, sd = 0.1))
  fit <- stan4bart(y ~ bart(x1 + x2) + x + (1 | g), df, verbose = -1L, chains = 1L, cores = 1L,
                   warmup = 100L, iter = 400L, seed = 1L, bart_args = list(n.trees = 20L))
  level <- colMeans(fit$parametric[grepl("^b\\.", rownames(fit$parametric)), , 1L])
  autocorrelation <- acf(level, lag.max = 1L, plot = FALSE)$acf[2L]
  expect_true(autocorrelation < 0.3, info = sprintf("lag-1 autocorrelation %.3f", autocorrelation))
})

# The ridge move rescales each block's scale and its standardized effects
# together, so it leaves the linear predictor alone: on the five-block model,
# at several starts, the predictor after the move is the one before to
# rounding, and the move did change the position.
local({
  for (case in c("continuous", "binary")) {
    d <- if (case == "continuous") data_continuous else data_binary
    moved_any <- FALSE
    for (seed in 1:6) {
      par <- position(d, seed)
      check <- ridge_move_check(d, par, seed)
      expect_identical(check$before, par, info = case)
      expect_true(max(abs(check$eta_after - check$eta_before)) <=
                    1e-10 * (1 + max(abs(check$eta_before))),
                  info = sprintf("%s seed %d: the linear predictor moved", case, seed))
      moved_any <- moved_any || any(check$after != check$before)
    }
    expect_true(moved_any, info = case)
  }
})
