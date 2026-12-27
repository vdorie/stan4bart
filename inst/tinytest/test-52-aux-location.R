# prior_aux with a location: the prior is its density at sigma, for every sigma
# above 0, so sigma can go below the location.
#   (1) with the forest's part fixed, sigma's posterior against quadrature;
#   (2) a fit with a forest and group effects, whose sigma goes below it.
# That the target holds the density is tested, without draws, in test-17.

# (1) y = f + x beta + e with f known and beta's prior flat. Integrated over
# beta, sigma's posterior is sigma^-(n - 1) exp(-rss / (2 sigma^2)) times the
# prior, rss that of least squares on x from its mean.
local({
  make_data <- function(n, sd) {
    set.seed(52)
    d <- data.frame(x = rnorm(n), z = runif(n))
    d$f <- 2 * d$z
    d$y <- d$f + 0.7 * d$x + sd * rnorm(n)
    d
  }
  # the posterior's distribution over a grid of log(sigma)
  posterior <- function(d, log_prior) {
    rss <- sum(lm.fit(cbind(d$x - mean(d$x)), d$y - d$f)$residuals^2)
    u <- seq(log(1e-3), log(1e5), length.out = 1e6)
    lp <- u - (nrow(d) - 1) * u - rss / (2 * exp(2 * u)) + log_prior(exp(u))
    p <- exp(lp - max(lp))
    list(sigma = exp(u), p = p / sum(p))
  }
  normal_at <- function(m, s) function(sigma) dnorm(sigma, m, s, log = TRUE)
  t_at <- function(df, m, s) function(sigma) dt((sigma - m) / s, df, log = TRUE)

  few <- make_data(20L, 0.5)
  many <- make_data(200L, 0.5)
  large <- make_data(200L, 5000)
  cells <- list(
    "normal, none" = list(few, quote(normal(0, 0.5)), normal_at(0, 0.5)),
    "normal, near" = list(few, quote(normal(0.6, 0.1)), normal_at(0.6, 0.1)),
    "normal, above" = list(many, quote(normal(1, 1, autoscale = FALSE)), normal_at(1, 1)),
    "normal, far" = list(many, quote(normal(20, 5)), normal_at(20, 5)),
    # narrow beside its location, which only a start near it reaches
    "normal, narrow" = list(large, quote(normal(5000, 1)), normal_at(5000, 1)),
    "normal, below 0" = list(few, quote(normal(-1, 0.2)), normal_at(-1, 0.2)),
    # the response's standard deviation scales the scale and not the location
    "normal, scaled" = list(few, quote(normal(1)), normal_at(1, sd(few$y))),
    "student_t, near" = list(few, quote(student_t(3, 0.6, 0.1)), t_at(3, 0.6, 0.1)),
    "student_t, above" = list(few, quote(student_t(4, 1, 0.3)), t_at(4, 1, 0.3)),
    "cauchy, far" = list(many, quote(cauchy(100, 1)), t_at(1, 100, 1)),
    "student_t, below 0" = list(few, quote(student_t(3, -1, 0.2)), t_at(3, -1, 0.2)))

  for (nm in names(cells)) {
    d <- cells[[nm]][[1L]]
    fit <- eval(bquote(stan4bart(y ~ x + bart(z), d, offset = f, offset_type = "bart",
                                 prior = NULL, prior_aux = .(cells[[nm]][[2L]]),
                                 chains = 4L, cores = 1L, iter = 2500L, warmup = 500L, seed = 52L,
                                 verbose = -1L, bart_args = list(n.trees = 1L))))
    sigma <- extract(fit, "sigma", combine_chains = FALSE)
    exact <- posterior(d, cells[[nm]][[3L]])
    mean_exact <- sum(exact$p * exact$sigma)
    sd_exact <- sqrt(sum(exact$p * (exact$sigma - mean_exact)^2))
    # A chain's 2000 draws are worth 400 or more, so its mean has a standard
    # error of at most 0.05 posterior sds and the share of all the draws below
    # a quantile one of at most 0.0125.
    expect_true(max(abs(colMeans(matrix(sigma, ncol = 4L)) - mean_exact)) < 0.3 * sd_exact, info = nm)
    for (level in c(0.1, 0.5, 0.9)) {
      quantile_exact <- exact$sigma[findInterval(level, cumsum(exact$p)) + 1L]
      expect_true(abs(mean(sigma < quantile_exact) - level) < 0.07, info = paste(nm, level))
    }
  }
})

# (2)
local({
  set.seed(521)
  n <- 200L
  d <- data.frame(x = rnorm(n), z = runif(n), g = factor(rep_len(1:10, n)))
  d$y <- 2 * d$z + 0.7 * d$x + rnorm(10L, 0, 0.5)[d$g] + rnorm(n, 0, 0.5)
  sigma_under <- function(prior)
    extract(eval(bquote(stan4bart(y ~ x + (1 | g) + bart(z), d, prior_aux = .(prior),
                                  chains = 2L, cores = 1L, iter = 600L, warmup = 300L, seed = 3L, verbose = -1L,
                                  bart_args = list(n.trees = 20L)))), "sigma")
  # 200 rows say more than any of these priors, so sigma is near its value, 0.5
  for (prior in list(quote(normal(1, 1)), quote(student_t(3, 1, 1)), quote(cauchy(1, 1)), quote(normal(-1, 1)),
                     quote(exponential(1)))) {
    sigma <- sigma_under(prior)
    expect_true(all(sigma > 0.3 & sigma < 0.75), info = deparse(prior))
  }
})
