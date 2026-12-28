# The draw of the coefficients given the scales of their prior, and of the
# scales and the residual sd given the coefficients, which hs, hs_plus and
# lasso take beside the parametric sampler.
#   (1) the sampler continues from the drawn position: its next transition is
#       that of a sampler built there;
#   (2) parameters drawn from their priors, data drawn given them, and then one
#       draw and one transition at those data: the parameters still have their
#       priors, and the residuals their distribution given them;
#   (3) an offset, a response and weights given to a running sampler are the
#       ones in force;
#   (4) designs and scales no double can factor, or hold;
#   (5) the fit: the draw runs from the first sampling draw, not in warmup, and
#       changes nothing under the other priors.

source(system.file("common", "parametricData.R", package = "stan4bart"), local = TRUE)
coef_move_check <- function(d, par, seed, other = NULL)
  .Call(stan4bart:::C_stan4bart_coef_move_check, d, par, seed, other)
HS <- 3L; HS_PLUS <- 4L; LASSO <- 6L

# N rows, K coefficients that differ in every argument of their prior, a
# correlated pair of group effects and one of a scalar term
model_data <- function(prior, link = 0L, N = 12L, K = 3L, groups = TRUE, weights = NULL, twin = FALSE, aux = NULL,
                       slab_scale = 2, global_scale = 0.5, lasso_df = 3, scale = rep_len(c(1, 0.5, 2), K)) {
  X <- scale(matrix(rnorm(N * K), N, K), scale = FALSE)
  if (twin) X[, K] <- X[, 1L]
  horseshoe <- prior %in% c(HS, HS_PLUS)
  blocks <- if (groups) list(list(nc = 2L, group = rep_len(1:3, N), slopes = matrix(rnorm(N, 1), N, 1L),
                                  map = matrix(c(1, 0, -0.7, 0.6), 2L)),
                             list(nc = 1L, group = rep_len(rep(1:2, each = 3L), N))) else list()
  args <- list(N, X, double(N), blocks, link != 0L, weights = weights, is_logit = link == 2L, offset = rnorm(N),
               prior_dist = prior, prior_df = if (prior == LASSO) rep(lasso_df, K) else rep_len(c(3, 1, 2), K),
               prior_scale = scale, prior_mean = if (horseshoe) double(K) else rep_len(c(0, 0.5, -1), K),
               coef_coordinate_scale = scale * rep_len(c(1, 0.4, 1.5), K), global_prior_df = 1.5,
               global_prior_scale = global_scale, slab_df = 4, slab_scale = slab_scale, prior_df2 = rep_len(c(2, 1), K))
  do.call(build_stan_data, c(args, aux))
}

# sigma's prior as the target reads it
normal_aux <- function(location, scale)
  list(prior_dist_for_aux = 1L, prior_mean_for_aux = location, prior_scale_for_aux = scale)
exponential_aux <- function(scale) list(prior_dist_for_aux = 3L, prior_scale_for_aux = scale)

# n positions drawn from the priors, a row each, and the normal scores of the
# coordinates of such positions, which the priors make independent standard
# normals. The coordinates are read by the layout of parametric_model.hpp.
layout_of <- function(d) {
  sizes <- c(z = d$K, latents = length(latent_names(d)), z_b = d$q, rho = sum(d$p) - d$t,
             zeta = length(d$concentration), tau = d$t, aux = as.integer(d$link == 0L))
  ends <- cumsum(sizes)
  Map(function(end, size) seq.int(to = end, length.out = size), ends, sizes)
}
# u = (z + shift) / slope
coordinate_map <- function(d) {
  horseshoe <- d$prior_dist %in% c(HS, HS_PLUS)
  slope <- if (horseshoe) rep(1, d$K) else d$coef_coordinate_scale / d$prior_scale
  list(slope = slope, shift = ifelse(slope < 1, d$prior_mean / d$prior_scale, 0))
}
# the half-normal and the inverse-gamma latents of a horseshoe, with the
# degrees of freedom of the second
latent_df <- function(d) {
  local <- c(rbind(NA, seq_len(if (d$prior_dist == HS) 1L else 2L)))
  c(NA, d$global_prior_df, unlist(lapply(local, function(j) if (is.na(j)) rep(NA, d$K) else if (j == 1L) d$prior_df else d$prior_df2)),
    d$slab_df)
}
aux_rate <- function(d) 1 / (1 + max(d$prior_mean_for_aux / d$prior_scale_for_aux, 0))

draw_from_priors <- function(d, n) {
  at <- layout_of(d); map <- coordinate_map(d)
  P <- matrix(0, n, model_dim(d))
  fill <- function(draw, columns, par = NULL) matrix(draw(n * length(columns), par), n, byrow = TRUE)
  z <- matrix(rnorm(n * d$K), n)
  if (d$prior_dist == LASSO) z <- sign(z) * rexp(n * d$K)
  P[, at$z] <- sweep(sweep(z, 2L, map$shift, "+"), 2L, map$slope, "/")
  if (d$prior_dist %in% c(HS, HS_PLUS)) {
    df <- rep(latent_df(d), each = n)
    P[, at$latents] <- ifelse(is.na(df), log(abs(rnorm(length(df)))),
                              log(df / 2) - log(rgamma(length(df), ifelse(is.na(df), 1, df) / 2)))
  } else if (d$prior_dist == LASSO) {
    P[, at$latents] <- log(rchisq(n, d$prior_df[1L]))
  }
  P[, at$z_b] <- rnorm(n * d$q)
  P[, at$rho] <- qlogis(runif(n * length(at$rho)))
  P[, at$zeta] <- log(rexp(n * length(at$zeta)))
  P[, at$tau] <- log(rexp(n * d$t))
  if (d$link == 0L) {
    m <- d$prior_mean_for_aux; s <- d$prior_scale_for_aux
    sigma <- if (d$prior_dist_for_aux == 3L) s * rexp(n) else m - s * qnorm(runif(n) * pnorm(m / s))
    P[, at$aux] <- log(sigma * aux_rate(d) / s) / aux_rate(d)
  }
  P
}

# from the log of the probability above, the smaller tail where it matters
score <- function(log_upper) qnorm(log_upper, lower.tail = FALSE, log.p = TRUE)
prior_scores <- function(d, P) {
  at <- layout_of(d); map <- coordinate_map(d); n <- nrow(P)
  z <- sweep(sweep(P[, at$z, drop = FALSE], 2L, map$slope, "*"), 2L, map$shift)
  if (d$prior_dist == LASSO) z <- sign(z) * score(-abs(z) - log(2))
  U <- list(z = z)
  latents <- P[, at$latents, drop = FALSE]
  if (d$prior_dist %in% c(HS, HS_PLUS)) {
    df <- matrix(latent_df(d), n, ncol(latents), byrow = TRUE)
    U$latent <- ifelse(is.na(df), score(log(2) + pnorm(-exp(latents), log.p = TRUE)),
                       score(pgamma(exp(-latents), df / 2, df / 2, log.p = TRUE)))
  } else if (d$prior_dist == LASSO) {
    U$latent <- score(pchisq(exp(latents), d$prior_df[1L], lower.tail = FALSE, log.p = TRUE))
  }
  U$z_b <- P[, at$z_b, drop = FALSE]
  U$rho <- qnorm(plogis(P[, at$rho, drop = FALSE]))
  U$zeta <- score(-exp(P[, at$zeta, drop = FALSE]))
  U$tau <- score(-exp(P[, at$tau, drop = FALSE]))
  if (d$link == 0L) {
    m <- d$prior_mean_for_aux; s <- d$prior_scale_for_aux
    sigma <- s * exp(aux_rate(d) * P[, at$aux]) / aux_rate(d)
    U$sigma <- score(if (d$prior_dist_for_aux == 3L) -sigma / s
                     else pnorm((sigma - m) / s, lower.tail = FALSE, log.p = TRUE) - pnorm(m / s, log.p = TRUE))
  }
  do.call(cbind, lapply(names(U), function(nm) {
    u <- as.matrix(U[[nm]])
    colnames(u) <- if (ncol(u) > 0L) paste0(nm, seq_len(ncol(u)))
    u
  }))
}

design_z <- function(d) {
  Z <- matrix(0, d$N, d$q)
  Z[cbind(rep(seq_len(d$N), diff(d$u)), d$v + 1L)] <- d$w
  Z
}
# X beta + Z b and sigma at a position, from the row a draw is stored as
fit_at <- function(d, par, Z) {
  row <- .Call(stan4bart:::C_stan4bart_stored_row, d, par, FALSE)
  first <- as.integer(d$link == 0L) + d$K
  list(mean = row$fixed + if (d$q > 0L) drop(Z %*% row$row[first + seq_len(d$q)]) else 0,
       sigma = if (is.null(row$aux)) 1 else row$aux)
}

# The largest of the tests that the scores of n replicates are independent
# standard normals, as a p-value for all of them together: means, variances,
# products of pairs, and each score's distribution.
prior_check <- function(d, n) {
  Z <- design_z(d)
  weights <- if (d$has_weights == 1L) d$weights else rep(1, d$N)
  used <- weights > 0
  # orthonormal directions of the weighted design, along which the residuals
  # are independent
  Q <- if (d$link != 2L && sum(used) > d$K + 1L) qr.Q(qr((sqrt(weights) * d$X)[used, , drop = FALSE]))
  P <- draw_from_priors(d, n)
  residual <- matrix(0, n, if (is.null(Q)) 0L else ncol(Q) + 1L)
  for (i in seq_len(n)) {
    at <- fit_at(d, P[i, ], Z)
    eta <- d$offset_ + at$mean
    if (d$link == 2L) {
      d$y <- as.numeric(runif(d$N) < plogis(eta))
    } else {
      d$y <- eta + at$sigma * rnorm(d$N) / sqrt(ifelse(used, weights, 1))
      d$y[!used] <- 1e3  # which a row of weight 0 may hold
    }
    P[i, ] <- coef_move_check(d, P[i, ], i)$`next`
    if (!is.null(Q)) {
      at <- fit_at(d, P[i, ], Z)
      e <- (sqrt(weights) * (d$y - d$offset_ - at$mean) / at$sigma)[used]
      along <- drop(crossprod(Q, e))
      residual[i, ] <- c(along, score(pchisq(sum(e^2) - sum(along^2), length(e) - ncol(Q), lower.tail = FALSE,
                                             log.p = TRUE)))
    }
  }
  U <- prior_scores(d, P)
  if (!is.null(Q)) {
    colnames(residual) <- paste0("residual", seq_len(ncol(residual)))
    U <- cbind(U, residual)
  }
  if (anyNA(U)) return(list(p = 0, at = "a value that is not a number"))
  U[] <- pmin(pmax(U, -8), 8)
  products <- crossprod(U) / sqrt(n)
  pair <- lower.tri(products)
  p <- c(setNames(2 * pnorm(-abs(colMeans(U) * sqrt(n))), paste("mean of", colnames(U))),
         setNames(2 * pnorm(-abs((colMeans(U^2) - 1) * sqrt(n / 2))), paste("variance of", colnames(U))),
         setNames(2 * pnorm(-abs(products[pair])), outer(colnames(U), colnames(U), paste, sep = " with ")[pair]),
         setNames(apply(U, 2L, function(u) suppressWarnings(ks.test(u, "pnorm")$p.value)),
                  paste("distribution of", colnames(U))))
  list(p = min(1, length(p) * min(p)), at = names(which.min(p)))
}

set.seed(55L)
row_weights <- c(1.7, 0, 0.6, 0, 1, 0, 2.2, 0.8, 0, 1.3, 0, 0.5)
models <- list(
  "hs, weights, sigma's prior above 0" = model_data(HS, weights = row_weights, aux = normal_aux(1.5, 0.7)),
  "hs, no slab, more coefficients than rows, no groups" =
    model_data(HS, N = 6L, K = 9L, groups = FALSE, twin = TRUE, slab_scale = Inf, aux = exponential_aux(0.8)),
  # sds of the order of the slab's, and coefficients many times what the data
  # leave open
  "hs, wide" = model_data(HS, N = 20L, global_scale = 5, slab_scale = 5, aux = exponential_aux(1)),
  # the slab binds, and nine coefficients say more of sigma than six rows do
  "hs, bound by the slab" =
    model_data(HS, N = 6L, K = 9L, groups = FALSE, twin = TRUE, global_scale = 50, slab_scale = 2, aux = exponential_aux(0.8)),
  "hs, logit" = model_data(HS, 2L),
  "hs_plus, probit, weights" = model_data(HS_PLUS, 1L, weights = as.numeric(row_weights > 0)),
  "lasso, weights" = model_data(LASSO, weights = row_weights, aux = exponential_aux(0.8)),
  "lasso, more coefficients than rows, weights" =
    model_data(LASSO, N = 7L, K = 10L, twin = TRUE, weights = c(1.7, 0, 0.6, 1, 1.3, 0.5, 0.9), aux = normal_aux(0, 1)),
  "lasso, sigma's prior below 0" = model_data(LASSO, aux = normal_aux(-0.4, 0.8)),
  "lasso, logit" = model_data(LASSO, 2L))

# (1) and (2)
for (nm in names(models)) {
  d <- models[[nm]]
  for (seed in 1:5) {
    par <- drop(draw_from_priors(d, 1L))
    check <- coef_move_check(d, par, seed)
    # without a slab its own latent, the last, is not drawn; sigma's draw moves
    # the standardized group effects and not the effects
    at <- layout_of(d)
    drawn <- c(at$z, if (is.infinite(d$slab_scale)) head(at$latents, -1L) else at$latents, if (d$link == 0L) c(at$z_b, at$aux))
    expect_identical(which(check$moved != par), as.integer(drawn), info = nm)
    effects <- function(par) .Call(stan4bart:::C_stan4bart_stored_row, d, par, FALSE)$row[as.integer(d$link == 0L) + d$K + seq_len(d$q)]
    expect_equal(effects(check$moved), effects(par), tolerance = 1e-12, info = nm)
    expect_identical(check$`next`, check$reference, info = nm)
    expect_identical(check$next_log_density, check$reference_log_density, info = nm)
  }
}
for (nm in names(models)) {
  check <- prior_check(models[[nm]], if (at_home()) 4000L else 1000L)
  expect_true(check$p > 1e-4, info = sprintf("%s: p %.2g, %s", nm, check$p, check$at))
}

# (3)
for (nm in c("hs, weights, sigma's prior above 0", "lasso, more coefficients than rows, weights")) {
  d <- models[[nm]]
  par <- drop(draw_from_priors(d, 1L))
  d$y <- rnorm(d$N)
  others <- list(offset_ = rnorm(d$N), y = rnorm(d$N), weights = rev(d$weights) + 0.1)
  first <- coef_move_check(d, par, 3L)$moved
  for (changed in c(as.list(names(others)), list(names(others)))) {
    other <- replace(d, changed, others[changed])
    # the transition after differs, its tuning being from the first data
    from_new <- coef_move_check(other, par, 3L)$moved
    expect_identical(coef_move_check(d, par, 3L, other)$moved, from_new, info = paste(c(nm, changed), collapse = ", "))
    expect_false(identical(first, from_new), info = paste(c(nm, changed), collapse = ", "))
  }
}

# (4) Two equal columns, and more columns than rows, at sds near 1e10 times
# sigma's: the coefficients stay where they are. At 1e6 they move. The lasso's own
# scale is held near its degrees of freedom, by their number.
for (K in c(3L, 9L)) for (scale in c(1e6, 1e10)) {
  d <- model_data(LASSO, N = 6L, K = K, groups = FALSE, twin = TRUE, scale = rep(scale / 1e6, K), lasso_df = 1e6,
                  aux = exponential_aux(1))
  d$coef_coordinate_scale <- d$prior_scale
  beta <- function(par) par[seq_len(K)] * exp(par[K + 1L]) * scale / 1e6
  par <- c(rep_len(c(0.5, -1, 0.3), K) / scale, log(1e6), 0)
  moved <- coef_move_check(d, par, 1L)$moved
  expect_true(all(is.finite(moved)), info = paste(K, scale))
  expect_identical(abs(beta(moved) - beta(par)) < 1e-10, rep(scale == 1e10, K), info = paste(K, scale))
}

# A local scale of exp(-800), under which a coefficient and its sd are 0.
local({
  d <- models[["hs, weights, sigma's prior above 0"]]
  par <- replace(gen_point(d, 5L), d$K + 2L + 2L, -800)
  check <- coef_move_check(d, par, 2L)
  expect_true(all(is.finite(check$moved)) && check$moved[d$K + 2L + 2L] != -800)
  expect_identical(check$`next`, check$reference)
})

# A coefficient's sd of 1e308, beside a column of 1e-308: some draws raise it
# past the largest double, where the density is not finite, and the sampler goes
# back to where it was in place of stopping the fit.
local({
  d <- model_data(HS, N = 8L, K = 2L, groups = FALSE, slab_scale = Inf, scale = c(1e308, 1), aux = exponential_aux(1))
  d$X[, 1L] <- d$X[, 1L] * 1e-308
  d$global_prior_scale <- 1
  log_scale <- function(par) par[3L] + par[4L] / 2 + par[5L] + par[7L] / 2  # of the first, beside 1e308
  par <- replace(double(model_dim(d)), 1:2, c(1, 0.5))
  checks <- lapply(1:100, function(seed) coef_move_check(d, par, seed))
  overflows <- vapply(checks, function(check) is.infinite(1e308 * exp(log_scale(check$moved))), NA)
  expect_true(any(overflows) && !all(overflows))
  expect_true(all(vapply(checks[overflows], function(check) check$reference_log_density == -Inf, NA)))
  expect_true(all(vapply(checks[overflows], function(check)
    is.finite(check$next_log_density) && is.finite(1e308 * exp(log_scale(check$`next`))), NA)))
})

# (5) The draw is switched through an unexported option.
set.seed(551L)
n <- 80L
df <- data.frame(x1 = rnorm(n), x2 = rnorm(n), xb = runif(n), g = gl(8L, 1L, n))
df$y <- df$x1 + sin(6 * df$xb) + rnorm(8L, 0, 0.5)[df$g] + rnorm(n, 0, 0.5)
df$yb <- as.integer(df$y > median(df$y))
both <- function(prior, formula = y ~ x1 + x2 + (1 | g) + bart(xb), ...) {
  fit <- function(on) {
    old <- options(stan4bart.coef_move = on)
    on.exit(options(old))
    eval(bquote(stan4bart(formula, df, prior = .(prior), verbose = -1L, warmup = 7L, iter = 13L, seed = 5L, chains = 2L, cores = 1L,
              bart_args = list(n.trees = 5L), save_warmup = TRUE, ...)))
  }
  list(on = fit(NULL), off = fit(FALSE))
}
for (nm in c("hs", "hs_plus", "lasso", "hs, logit", "lasso, logit")) {
  prior <- call(sub(",.*", "", nm))
  fits <- if (grepl("logit", nm)) both(prior, yb ~ x1 + x2 + (1 | g) + bart(xb), family = binomial("logit")) else both(prior)
  expect_identical(fits$on$warmup, fits$off$warmup, info = nm)
  expect_identical(fits$on$adaptation$step_size, fits$off$adaptation$step_size, info = nm)
  # in every chain the first sampling draw's coefficients already differ, so
  # the draw comes before the transitions, whose last one is stored
  expect_true(all(fits$on$parametric["beta.1", 1L, ] != fits$off$parametric["beta.1", 1L, ]), info = nm)
}
for (prior in expression(normal(), student_t(4), laplace(), product_normal(), NULL)) {
  nm <- deparse(prior)
  fits <- both(prior)
  expect_identical(fits$on$parametric, fits$off$parametric, info = nm)
  expect_identical(fits$on$bart_train, fits$off$bart_train, info = nm)
}
fits <- both(quote(hs()), y ~ (1 | g) + bart(xb))
expect_identical(fits$on$parametric, fits$off$parametric, info = "no coefficients")
old <- options(stan4bart.coef_move = "yes")
expect_error(stan4bart(y ~ x1 + bart(xb), df, verbose = -1L), "'stan4bart.coef_move' must be TRUE or FALSE")
options(old)
