# The prior constructors are copies of rstanarm's but for the arguments named
# in own_formals, below. The table is rstanarm 2.32.2's
# formals (name, deparsed default), read once from the package; the nightly
# gates leg compares it with the current CRAN release
# (benchmarks/R/check-rstanarm-priors.R).
rstanarm_formals <- list(
  normal         = c(location = "0", scale = "NULL", autoscale = "FALSE"),
  student_t      = c(df = "1", location = "0", scale = "NULL", autoscale = "FALSE"),
  cauchy         = c(location = "0", scale = "NULL", autoscale = "FALSE"),
  hs             = c(df = "1", global_df = "1", global_scale = "0.01",
                     slab_df = "4", slab_scale = "2.5"),
  hs_plus        = c(df1 = "1", df2 = "1", global_df = "1", global_scale = "0.01",
                     slab_df = "4", slab_scale = "2.5"),
  laplace        = c(location = "0", scale = "NULL", autoscale = "FALSE"),
  lasso          = c(df = "1", location = "0", scale = "NULL", autoscale = "FALSE"),
  product_normal = c(df = "2", location = "0", scale = "1"),
  exponential    = c(rate = "1", autoscale = "FALSE"),
  decov          = c(regularization = "1", concentration = "1", shape = "1",
                     scale = "1"),
  lkj            = c(regularization = "1", scale = "10", df = "1", autoscale = "TRUE"),
  dirichlet      = c(concentration = "1"),
  R2             = c(location = "NULL", what = 'c("mode", "mean", "median", "log")')
)

# What differs, constructor by constructor: a scale, or a rate, that is not
# written follows the data, and 'autoscale' says so; decov() reads its
# predictors in standard deviations.
# benchmarks/R/check-rstanarm-priors.R holds the same table.
follows <- c(autoscale = "is.null(scale)")
follows_slab <- c(slab_scale = "NULL", autoscale = "is.null(slab_scale) || isTRUE(is.infinite(slab_scale))")
own_formals <- list(
  normal = follows, student_t = follows, cauchy = follows, laplace = follows, lasso = follows,
  hs = follows_slab, hs_plus = follows_slab, product_normal = c(scale = "NULL", follows),
  exponential = c(rate = "NULL", autoscale = "is.null(rate)"),
  decov = c(autoscale = "TRUE"))

formals_of <- function(f)
  vapply(formals(f), function(x) paste(deparse(x), collapse = ""), "")

for (nm in names(rstanarm_formals)) {
  f <- get(nm, envir = asNamespace("stan4bart"), inherits = FALSE)
  expected <- rstanarm_formals[[nm]]
  expected[names(own_formals[[nm]])] <- own_formals[[nm]]
  expect_identical(formals_of(f), expected, info = nm)
}

# a prior is autoscaled where its scale is not written, and where 'autoscale'
# says so; decov(), whose scale is a multiple of sigma, by 'autoscale' alone
for (nm in setdiff(names(own_formals), "decov")) {
  f <- get(nm, envir = asNamespace("stan4bart"), inherits = FALSE)
  scale <- switch(nm, hs = , hs_plus = "slab_scale", exponential = "rate", "scale")
  prior <- function(...) do.call(f, list(...))
  expect_true(prior()$autoscale, info = nm)
  expect_false(prior(autoscale = FALSE)$autoscale, info = nm)
  written <- do.call(f, setNames(list(3), scale))
  expect_false(written$autoscale, info = nm)
  expect_equal(if (nm == "exponential") 1 / written$scale else written[[scale]], 3, info = nm)
  expect_true(do.call(f, setNames(list(3, TRUE), c(scale, "autoscale")))$autoscale, info = nm)
  for (value in list(NA, NULL, "yes", c(TRUE, TRUE)))
    expect_error(do.call(f, list(autoscale = value)), "autoscale should be TRUE or FALSE", info = nm)
}

# the defaults of a fit that writes no prior are autoscaled
expect_true(stan4bart:::default_prior_coef_gaussian()$autoscale)
expect_true(stan4bart:::default_prior_intercept_gaussian()$autoscale)
