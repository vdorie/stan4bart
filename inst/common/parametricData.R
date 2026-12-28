# The data list the parametric target reads, built by hand, and the layout of its
# unconstrained vector, for the tests that call the target's internal entries.
#
# blocks: list of list(nc =, group = <int 1..n_levels>, slopes = N x (nc-1) or
# NULL, map = the nc x nc effect map, the identity by default), with design = N
# x nc in place of an intercept and the slopes, and direction = the v that takes
# the design as read to 1 on every row, the intercept's by default, and with the
# covariance prior's shape, scale, regularization and concentration (nc values),
# each 1 by default. Z columns follow make_b's convention: block bi, level j (0-based), coef c -> col boff[bi] + j*nc
# + c, so the hand functor's make_b and this Z agree.
build_stan_data <- function(N, X, y, blocks, is_binary,
                            weights = NULL, is_logit = FALSE, offset = numeric(N),
                            prior_dist = 1L, prior_scale = NULL, prior_df = NULL,
                            prior_mean = NULL, coef_coordinate_scale = NULL,
                            prior_dist_for_aux = 3L, prior_scale_for_aux = 1.0,
                            prior_mean_for_aux = 0.0, prior_df_for_aux = 0.0,
                            global_prior_df = 1.0, global_prior_scale = 1.0,
                            slab_df = 1.0, slab_scale = 1.0, prior_df2 = double(0),
                            num_normals = integer(0)) {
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
        design <- if (!is.null(b$design)) as.numeric(b$design[i, ])
                  else c(1, if (nc > 1L) as.numeric(b$slopes[i, ]) else numeric(0))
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
    maps <- lapply(blocks, function(b) if (is.null(b$map)) diag(b$nc) else b$map)
    # a block's own values of one of the covariance prior's parameters, or 1s
    prior_values <- function(blocks, field, n = function(b) 1L)
      unlist(lapply(blocks, function(b) if (is.null(b[[field]])) rep(1, n(b)) else b[[field]]))
    shape <- prior_values(blocks, "shape"); scale <- prior_values(blocks, "scale")
    concentration <- prior_values(blocks[p > 1], "concentration", function(b) b$nc)
    regularization <- prior_values(blocks[p > 1], "regularization")
  } else {
    p <- integer(0); l <- integer(0); q <- 0L
    w <- numeric(0); v <- integer(0); u <- rep(0L, N + 1L)
    len_theta_L <- 0L; len_concentration <- 0L; len_regularization <- 0L
    maps <- list()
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
    global_prior_df = global_prior_df, global_prior_scale = global_prior_scale,
    slab_df = slab_df, slab_scale = slab_scale, prior_df2 = as.numeric(prior_df2), num_normals = as.integer(num_normals),
    t = as.integer(t), p = as.integer(p), l = as.integer(l), q = as.integer(q),
    len_theta_L = as.integer(len_theta_L),
    shape = as.numeric(shape), scale = as.numeric(scale),
    len_concentration = as.integer(len_concentration),
    concentration = as.numeric(concentration),
    len_regularization = as.integer(len_regularization),
    regularization = as.numeric(regularization),
    num_non_zero = as.integer(length(w)),
    w = as.numeric(w), v = as.integer(v), u = as.integer(u),
    effect_map = as.numeric(unlist(maps)),
    has_level_direction = rep(1L, t),
    level_direction = as.numeric(unlist(lapply(blocks, function(b)
      if (is.null(b$direction)) c(1, double(b$nc - 1L)) else b$direction)))
  )
}

# length of the onion directions z_T implied by the block sizes
len_z_T <- function(d) sum(vapply(d$p, function(pi) if (pi >= 3L) (pi - 2L) * (pi - 1L) else 0L, integer(1)))

# the coefficients' standard normals, and the names of the positive latents of
# their prior that follow them, in the order of the unconstrained vector
num_z <- function(d) if (d$prior_dist == 7L) sum(d$num_normals) else d$K
latent_names <- function(d) {
  k <- seq_len(d$K)
  if (d$K == 0L) return(character(0))
  switch(as.character(d$prior_dist),
         "3" =, "4" = c("global.1", "global.2",
                        paste0("local.", rep(seq_len(if (d$prior_dist == 3L) 2L else 4L), each = d$K), ".", k),
                        "caux.1"),
         "6" = "one_over_lambda.1",
         character(0))
}
num_coef_coordinates <- function(d) num_z(d) + length(latent_names(d))

# unconstrained-vector dimension implied by the geometry
model_dim <- function(d) {
  len_rho <- sum(d$p) - d$t
  num_coef_coordinates(d) + d$q + len_z_T(d) + len_rho + d$len_concentration + d$t + (if (d$link != 0L) 0L else 1L)
}

# a random unconstrained point with well-conditioned per-segment scales
gen_point <- function(d, seed) {
  set.seed(seed)
  p <- d$p; t <- d$t
  len_rho <- sum(p) - t
  c(rnorm(num_z(d), 0, 0.7),           # u_beta
    rnorm(length(latent_names(d)), 0, 0.6),  # logs of the prior's latents
    rnorm(d$q, 0, 0.7),                # z_b
    rnorm(len_z_T(d), 0, 1.0),        # z_T
    rnorm(len_rho, 0, 0.9),           # rho_free
    rnorm(d$len_concentration, 0, 0.5),# zeta_free
    rnorm(t, 0, 0.5),                 # tau_free
    if (d$link != 0L) numeric(0) else rnorm(1, 0, 0.4))  # aux_unscaled_free
}
