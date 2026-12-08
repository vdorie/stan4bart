# A student_t coefficient prior is drawn through rstanarm's Cornish-Fisher
# approximation to the t quantile, which is not the t below df 1: such a df
# is refused before any fitting, however the prior reaches the fit. prior_aux
# takes the exact t density and is not limited.

set.seed(31)
n <- 40L
df <- data.frame(x1 = rnorm(n), x2 = rnorm(n), xb = runif(n))
df$y <- 1 + df$x1 - df$x2 + sin(3 * df$xb) + rnorm(n, sd = 0.5)

fit_call <- function(formula = y ~ x1 + x2 + bart(xb), ...)
  stan4bart(formula, df, cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
            seed = 1, bart_args = list(n.trees = 3), ...)

msg <- "student_t() needs df of at least 1"

# below 1, as one value or anywhere in a vector
expect_error(fit_call(prior = student_t(0.5)), msg, fixed = TRUE)
expect_error(fit_call(prior = student_t(0.999, 0, 2)), msg, fixed = TRUE)
expect_error(fit_call(prior = student_t(c(1, 0.5))), msg, fixed = TRUE)

# no df, which the sampler would read as 0
expect_error(fit_call(prior = student_t(NULL)), msg, fixed = TRUE)

# with no coefficient to apply it to, as the shrinkage priors are refused
expect_error(fit_call(y ~ bart(x1 + x2 + xb), prior = student_t(0.5)), msg, fixed = TRUE)

# before the data are read, so also where no sampling is asked for
expect_error(stan4bart(y ~ x1 + x2 + bart(xb), df, iter = 0, prior = student_t(0.5)),
             msg, fixed = TRUE)

# the list rstanarm's student_t() returns is held to the same bound
expect_error(fit_call(prior = list(dist = "t", df = 0.5, location = 0, scale = NULL,
                                   autoscale = FALSE)),
             msg, fixed = TRUE)

# 0.0-13's spelling, through stan_args: refused after the deprecation warning
local({
  warnings <- character()
  err <- tryCatch(
    withCallingHandlers(fit_call(stan_args = list(prior = student_t(0.5))),
                        warning = function(w) {
                          warnings <<- c(warnings, conditionMessage(w))
                          invokeRestart("muffleWarning")
                        }),
    error = function(e) conditionMessage(e))
  expect_identical(err, msg)
  expect_true(all(grepl("'stan_args' is deprecated", warnings)))
})

# the constructor's own checks are unchanged
expect_error(fit_call(prior = student_t(0)), "df should be positive", fixed = TRUE)
expect_error(fit_call(prior = student_t("3")), "df should be NULL or numeric", fixed = TRUE)

# df of 1 and above fits, as do cauchy() and a low df on prior_aux
expect_inherits(fit_call(prior = student_t(1)), "stan4bartFit")
expect_inherits(fit_call(prior = student_t(3, 0, 2)), "stan4bartFit")
expect_inherits(fit_call(prior = student_t(Inf)), "stan4bartFit")
expect_inherits(fit_call(prior = student_t(c(1, 3))), "stan4bartFit")
expect_inherits(fit_call(prior = cauchy()), "stan4bartFit")
# an NA df in a list is read as 1, as in rstanarm; the constructor refuses one
expect_inherits(fit_call(prior = list(dist = "t", df = NA_real_, location = 0, scale = NULL,
                                      autoscale = FALSE)),
                "stan4bartFit")
expect_inherits(fit_call(prior_aux = student_t(0.5)), "stan4bartFit")
