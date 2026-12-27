# The family argument: gaussian, or binomial with the logit or the probit link,
# read as written in dbarts' vocabulary; NULL follows the response. A logit
# fit runs dbarts' logistic forest with the Bernoulli-logit parametric step
# and reports probabilities by plogis. The logit likelihood's value and
# gradient are pinned in test-17, the logit start in test-25.

options(mc.cores = 2L)

set.seed(39)
n <- 120L
df <- data.frame(x = rnorm(n), u = runif(n), v = runif(n), g = factor(sample(6L, n, TRUE)))
df$yb <- rbinom(n, 1L, plogis(0.8 * df$x + sin(3 * df$u) + rnorm(6L)[df$g]))
df$y <- df$x + df$u + rnorm(n)
df$f3 <- factor(sample(c("a", "b", "c"), n, TRUE))

shape <- function(...) stan4bart(yb ~ bart(u + v) + x + (1 | g), df, iter = 0L, ...)
label <- function(fit) paste0(fit$family$family, " [", fit$family$link, "]")

# ---- each spelling, read as written ----------------------------------------
spellings <- list(
  `binomial [logit]` = list(quote(binomial), quote(binomial()), "binomial", quote(binomial("logit")),
                            quote(binomial(link = "logit")), "logistic", quote(logistic()),
                            quote(logistic), quote(stats::binomial())),
  `binomial [probit]` = list(quote(binomial("probit")), "probit", quote(probit()), quote(probit)),
  `gaussian [identity]` = list(quote(gaussian), quote(gaussian()), "gaussian",
                               quote(gaussian(link = "identity")), quote(stats::gaussian())))
for (expected in names(spellings)) for (written in spellings[[expected]]) {
  fit <- eval(bquote(shape(family = .(written))))
  expect_identical(label(fit), expected, info = deparse(written))
}
# no family follows the response, as it did before the argument
expect_identical(label(shape()), "binomial [probit]")
expect_identical(label(shape(family = NULL)), "binomial [probit]")
expect_identical(label(stan4bart(y ~ bart(u + v) + x + (1 | g), df, iter = 0L)), "gaussian [identity]")
# gaussian on a 0/1 response is fit, a linear probability model
expect_identical(shape(family = gaussian())$y, as.double(df$yb))

# a variable holding a string or a family object, and a wrapper that forwards
# the argument through its dots or a formal of its own
spelled <- "logistic"
expect_identical(label(shape(family = spelled)), "binomial [logit]")
object <- binomial("probit")
expect_identical(label(shape(family = object)), "binomial [probit]")
dots <- function(...) stan4bart(yb ~ bart(u + v) + x + (1 | g), df, iter = 0L, ...)
expect_identical(label(dots(family = logistic())), "binomial [logit]")
expect_identical(label(dots(family = probit())), "binomial [probit]")
outer <- function(...) dots(...)
expect_identical(label(outer(family = logistic())), "binomial [logit]")
formal <- function(fam) stan4bart(yb ~ bart(u + v) + x + (1 | g), df, family = fam, iter = 0L)
expect_identical(label(formal("probit")), "binomial [probit]")
# a caller's own variable is found past the vocabulary
local({
  my_family <- binomial()
  expect_identical(label(shape(family = my_family)), "binomial [logit]")
})

# ---- refusals, each before any fit ----------------------------------------
refused <- function(written) tryCatch(eval(bquote(shape(family = .(written)))), error = conditionMessage)
choices <- "; use gaussian, binomial (link \"logit\" or \"probit\"), \"probit\" or \"logistic\""
# glm's own words for a value that is not a family; a subset given third by
# position is one
expect_identical(tryCatch(stan4bart(yb ~ bart(u + v) + x + (1 | g), df, df, iter = 0L),
                          error = conditionMessage), "'family' not recognized")
expect_identical(refused(3), "'family' not recognized")
expect_identical(refused(quote(rep(TRUE, 3L))), "'family' not recognized")
expect_identical(refused(quote(c("binomial", "gaussian"))), "'family' not recognized")
# a residual specification is dbarts' gaussian, read in dbarts' vocabulary
# rather than stopping with an unused argument
aux <- paste0("stan4bart draws the residual standard deviation under prior_aux; use family = gaussian ",
              "and set its prior with prior_aux")
expect_identical(refused(quote(gaussian(sigma = fixed(1)))), aux)
expect_identical(refused(quote(gaussian(sigma = chisq(3, 0.9)))), aux)
expect_identical(refused(quote(gaussian(fixed(1)))), aux)
expect_identical(refused(quote(gaussian("log"))), "stan4bart fits gaussian with link \"identity\", not \"log\"")
expect_identical(refused(quote(binomial("cloglog"))),
                 "stan4bart fits binomial with link \"logit\" or \"probit\", not \"cloglog\"")
for (name in c("nbinom", "ordinal", "student", "multinomial", "poisson"))
  expect_identical(refused(name), paste0("stan4bart cannot fit family \"", name, "\"", choices), info = name)
for (written in list(quote(poisson()), quote(nbinom()), quote(ordinal()), quote(student(df = 3)),
                     quote(quasibinomial()), quote(Gamma())))
  expect_true(startsWith(refused(written), "stan4bart cannot fit family \""), info = deparse(written))
expect_identical(refused(quote(poisson())), paste0("stan4bart cannot fit family \"poisson\"", choices))

# binomial needs a 0/1 response, of numbers, a logical or a factor, as glm
# reads it; text is refused before R would read it as numbers, two values of it
# with the message of the character response (test-41)
not_binary <- "family binomial needs a response of 0 and 1"
df$text <- ifelse(df$yb == 1, "yes", "no")
df$digits <- as.character(df$yb)
df$text3 <- c("a", "b", "c")[seq_len(nrow(df)) %% 3L + 1L]
for (formula in list(y ~ bart(u + v) + x, cbind(yb, 1 - yb) ~ bart(u + v) + x, f3 ~ bart(u + v) + x,
                     text3 ~ bart(u + v) + x))
  for (family in list(binomial(), binomial("probit")))
    expect_identical(tryCatch(stan4bart(formula, df, family = family, iter = 0L), error = conditionMessage,
                              warning = conditionMessage),
                     not_binary, info = deparse(formula))
for (formula in list(text ~ bart(u + v) + x, digits ~ bart(u + v) + x))
  for (family in list(binomial(), binomial("probit")))
    expect_true(startsWith(tryCatch(stan4bart(formula, df, family = family, iter = 0L), error = conditionMessage),
                           "the response must be binary, and a character response does not say"),
                info = deparse(formula))
# gaussian does not fit a factor's codes, as dbarts' gaussian does not
for (formula in list(f3 ~ bart(u + v) + x, factor(yb) ~ bart(u + v) + x))
  expect_identical(tryCatch(stan4bart(formula, df, family = gaussian, iter = 0L), error = conditionMessage),
                   "family gaussian cannot fit a factor response; use binomial for a factor of two levels",
                   info = deparse(formula))
# so do its weights, which keep a row or hold it out, under either link
for (family in list(binomial(), binomial("probit")))
  expect_identical(tryCatch(stan4bart(yb ~ bart(u + v) + x, df, family = family, weights = rep(2, n),
                                      iter = 0L), error = conditionMessage),
                   "the weights of a binary fit must be 0 or 1, which keep a row or hold it out")

# ---- the response ----------------------------------------------------------
# a two-level factor is coded as glm codes it, its first level 0: probit by
# default, the link given under binomial
df$fb <- factor(ifelse(df$yb == 1, "no", "yes"), levels = c("yes", "no"))
coded <- as.double(df$yb)
fit <- stan4bart(fb ~ bart(u + v) + x, df, iter = 0L)
expect_identical(fit$y, coded)
expect_identical(label(fit), "binomial [probit]")
fit <- stan4bart(fb ~ bart(u + v) + x, df, family = binomial, iter = 0L)
expect_identical(fit$y, coded)
expect_identical(label(fit), "binomial [logit]")
# PRECONDITION: the levels are not in sorted order, so coding by sorted labels
# would differ
expect_false(identical(coded, as.double(df$fb == sort(levels(df$fb))[2L])))
# a constant 0/1 response is binary under binomial and, as before, gaussian by
# default
df$y0 <- 0L
expect_identical(label(stan4bart(y0 ~ bart(u + v) + x, df, family = binomial, iter = 0L)), "binomial [logit]")
expect_identical(label(stan4bart(y0 ~ bart(u + v) + x, df, iter = 0L)), "gaussian [identity]")
# dbarts says that the prior alone drives such a fit
expect_warning(fit <- stan4bart(y0 ~ bart(u + v) + x, df, family = binomial, verbose = -1L, chains = 1L,
                                cores = 1L, warmup = 5L, iter = 10L, seed = 1L, bart_args = list(n.trees = 5L)),
               "fitted to a response with a single class")
expect_identical(label(fit), "binomial [logit]")
expect_true(all(is.finite(extract(fit, "ev"))))

# ---- a logit fit -----------------------------------------------------------
small_fit <- function(...)
  stan4bart(yb ~ bart(u + v) + x + (1 | g), df, verbose = -1L, chains = 2L, cores = 1L, warmup = 20L,
            iter = 40L, seed = 39L, bart_args = list(n.trees = 15L, keepTrees = TRUE), ...)
fit <- small_fit(family = binomial)

# print and summary name the link, for each family
expect_true("family:  binomial [logit]" %in% capture.output(print(fit)))
expect_true("family:  binomial [logit]" %in% capture.output(print(summary(fit))))
fit_probit <- small_fit()
expect_true("family:  binomial [probit]" %in% capture.output(print(fit_probit)))
expect_true("family:  binomial [probit]" %in% capture.output(print(summary(fit_probit))))
fit_gaussian <- stan4bart(y ~ bart(u + v) + x + (1 | g), df, verbose = -1L, chains = 1L, cores = 1L,
                          warmup = 5L, iter = 10L, seed = 1L, bart_args = list(n.trees = 5L))
expect_true("family:  gaussian [identity]" %in% capture.output(print(fit_gaussian)))
expect_true("family:  gaussian [identity]" %in% capture.output(print(summary(fit_gaussian))))

# the forest is dbarts' logistic model
expect_identical(stan4bart:::getBartSampler(fit)$model@family, "logistic")
expect_identical(stan4bart:::getBartSampler(fit_probit)$model@family, "probit")

# probabilities are plogis of the linear predictor, in extract, fitted and
# predict, and the stored in-sample error is taken on them
linear <- extract(fit, "indiv.bart") + extract(fit, "indiv.fixef") + extract(fit, "indiv.ranef")
ev <- extract(fit, "ev")
expect_equal(ev, plogis(linear), tolerance = 1e-12)
# PRECONDITION: pnorm would be far off
expect_true(max(abs(ev - pnorm(linear))) > 0.05)
expect_equal(fitted(fit), rowMeans(ev), tolerance = 1e-12)
expect_equal(predict(fit, df, type = "ev"), ev, tolerance = 1e-12)
ev_chains <- extract(fit, "ev", combine_chains = FALSE)
rmse <- apply(ev_chains, c(2L, 3L), function(p) sqrt(mean((p - df$yb)^2)))
expect_equal(unname(fit$fit_rmse), unname(rmse), tolerance = 1e-10)
# the kept trees give the same probabilities
fit_trees <- small_fit(family = binomial, store = "trees")
expect_equal(fitted(fit_trees), fitted(fit), tolerance = 1e-10)
# a predictive draw is 0 or 1 at the probability
ppd <- extract(fit, "ppd")
expect_true(all(ppd %in% c(0L, 1L)))

# ---- the shared level move -------------------------------------------------
# It runs on a logit fit where dbarts' version moves a logistic forest, and
# the fit runs without it otherwise; dbarts is asked directly, on the sampler
# the fit builds.
level_move_supported <- function(..., bart_args = list(n.trees = 3L)) {
  captured <- NULL
  invisible(suppressMessages(trace("stan4bart_fit_chains", where = asNamespace("stan4bart"), print = FALSE,
                                   tracer = function() captured <<- as.list(parent.frame()))))
  tryCatch(stan4bart(yb ~ bart(u + v) + x + (1 | g), df, verbose = -1L, chains = 1L, cores = 1L,
                     warmup = 1L, iter = 2L, seed = 1L, bart_args = bart_args, ...),
           finally = invisible(suppressMessages(untrace("stan4bart_fit_chains",
                                                        where = asNamespace("stan4bart")))))
  sampler <- new("dbartsSampler", captured$control.bart, captured$model.bart, captured$data.bart)
  .Call(stan4bart:::C_stan4bart_level_move_supported, sampler$getPointer())
}
# PRECONDITION: the question tells the two answers apart
expect_true(level_move_supported())
expect_false(level_move_supported(family = gaussian(),
                                  bart_args = list(n.trees = 3L, leaf.prior = quote(linear(columns = "u")))))
with_level_move <- function(value, expr) {
  op <- options(stan4bart.level_move = value)
  on.exit(options(op))
  expr
}
on <- with_level_move(TRUE, small_fit(family = binomial))
off <- with_level_move(FALSE, small_fit(family = binomial))
expect_identical(on$bart_train, fit$bart_train)
if (level_move_supported(family = binomial)) {
  expect_true(any(on$bart_train[, 1L, ] != off$bart_train[, 1L, ]))
} else {
  expect_identical(on$bart_train, off$bart_train)
  expect_identical(on$parametric, off$parametric)
}

# ---- the logit reference ---------------------------------------------------
# The option stan4bart.logit_reference, for tests only, has a logit fit's
# parametric step condition on the forest's Polya-Gamma precisions omega, a
# Gaussian at sd 1 with weights omega on w (y - 1/2) / omega, for a row of
# weight w. Off logit it changes nothing; on logit it is another sampler of the
# same posterior.
with_reference <- function(value, expr) {
  op <- options(stan4bart.logit_reference = value)
  on.exit(options(op))
  expr
}
if (at_home()) local({
  same_draws <- function(on, off, what) {
    expect_identical(on$parametric, off$parametric, info = what)
    expect_identical(on$bart_train, off$bart_train, info = what)
  }
  same_draws(with_reference(TRUE, small_fit()), with_reference(FALSE, small_fit()), "probit")
  gaussian_fit <- function()
    stan4bart(y ~ bart(u + v) + x + (1 | g), df, verbose = -1L, chains = 1L, cores = 1L, warmup = 10L,
              iter = 20L, seed = 1L, bart_args = list(n.trees = 5L))
  same_draws(with_reference(TRUE, gaussian_fit()), with_reference(FALSE, gaussian_fit()), "gaussian")

  logit_fit <- function()
    stan4bart(yb ~ bart(u + v) + x + (1 | g), df, family = binomial, verbose = -1L, chains = 2L, cores = 1L,
              warmup = 300L, iter = 2300L, seed = 39L, bart_args = list(n.trees = 15L))
  on <- with_reference(TRUE, logit_fit())
  off <- with_reference(FALSE, logit_fit())
  expect_identical(on$family$link, "logit")
  expect_true(any(on$bart_train != off$bart_train))
  # a coarse band: the two samplers' means differ here by under a tenth of a
  # posterior sd, and a parametric step conditioned wrongly moves them by many
  for (name in "x") {
    draws_on <- extract(on, "fixef")[name, ]
    draws_off <- extract(off, "fixef")[name, ]
    expect_true(abs(mean(draws_on) - mean(draws_off)) < 0.4 * sd(draws_off),
                info = sprintf("%s: mean %.3f under the reference, %.3f off it, sd %.3f", name,
                               mean(draws_on), mean(draws_off), sd(draws_off)))
  }
  scale_on <- sqrt(c(extract(on, "Sigma")$g))
  scale_off <- sqrt(c(extract(off, "Sigma")$g))
  expect_true(abs(mean(scale_on) - mean(scale_off)) < 0.4 * sd(scale_off),
              info = sprintf("the group sd: mean %.3f under the reference, %.3f off it, sd %.3f",
                             mean(scale_on), mean(scale_off), sd(scale_off)))
})

# Both samplers against the exact posterior at counts for weights, which dbarts'
# logistic model takes and stan4bart() refuses, so they are put in past the
# refusal. A forest whose leaves are held at zero, by a prior sd of 0.001 or so,
# leaves one coefficient with a N(0, (2.5 / sd(x))^2) prior under the likelihood
# prod_i plogis((2 y_i - 1) x_i beta)^w_i, whose mean and sd are integrals over
# a line. The weights run to 6: with omega weighted by its count once more, the
# reference's coefficient came out at 0.175, its sd 0.086, where the exact ones
# are 0.805 and 0.197.
if (at_home()) local({
  set.seed(239)
  n <- 60L
  data <- data.frame(x = rnorm(n), u = runif(n), w = rep_len(c(0, 1, 2, 3, 6), n))
  data$yb <- rbinom(n, 1L, plogis(0.8 * data$x))
  object <- stan4bart(yb ~ bart(u) + x, data, family = binomial, iter = 0L)
  object$weights <- data$w
  x <- data$x - mean(data$x)
  log_posterior <- Vectorize(function(beta)
    sum(data$w * plogis((2 * data$yb - 1) * x * beta, log.p = TRUE)) +
      dnorm(beta, 0, 2.5 / sd(data$x), log = TRUE))
  mode <- optimize(log_posterior, c(-10, 10), maximum = TRUE, tol = 1e-8)
  moment <- function(power) integrate(function(beta)
    beta^power * exp(log_posterior(beta) - mode$objective), mode$maximum - 4, mode$maximum + 4,
    rel.tol = 1e-10, subdivisions = 1000L)$value
  exact_mean <- moment(1) / moment(0)
  exact_sd <- sqrt(moment(2) / moment(0) - exact_mean^2)
  for (reference in c(FALSE, TRUE)) {
    draws <- with_reference(reference, stan4bart:::stan4bart_fit(
      object, object$family, numeric(n), 1, NULL, -1L, 5500L, 500L, 1L, 4L, 2L, 0L, 39L, TRUE, FALSE,
      NULL, NULL, NULL, list(n.trees = 5L, k = 1000), environment()))
    beta <- sapply(draws, function(chain) chain$sample$parametric["beta.1", ])
    # 100 batches of 50 draws a chain give the mean's standard error
    batches <- colMeans(array(beta, c(50L, 100L * ncol(beta))))
    error <- sd(batches) / sqrt(length(batches))
    info <- sprintf("reference %s: mean %.4f (se %.4f), exact %.4f; sd %.4f, exact %.4f", reference,
                    mean(beta), error, exact_mean, sd(beta), exact_sd)
    expect_true(abs(mean(beta) - exact_mean) < 5 * error, info = info)
    expect_true(abs(sd(beta) / exact_sd - 1) < 0.1, info = info)
  }
})

# ---- the target ------------------------------------------------------------
# A forest with no signal leaves the coefficients' posterior where glmer's
# logit estimates are.
if (at_home() && requireNamespace("lme4", quietly = TRUE)) local({
  set.seed(139)
  n <- 400L
  data <- data.frame(x = rnorm(n), z = rbinom(n, 1L, 0.5), u = runif(n), g = factor(sample(12L, n, TRUE)))
  data$y <- rbinom(n, 1L, plogis(-0.3 + 1.5 * data$x - 0.6 * data$z + rnorm(12L, 0, 0.7)[data$g]))
  fit <- stan4bart(y ~ bart(u) + x + z + (1 | g), data, family = binomial, verbose = -1L, chains = 2L,
                   cores = 2L, warmup = 500L, iter = 1500L, seed = 4L, bart_args = list(n.trees = 25L))
  oracle <- lme4::glmer(y ~ x + z + (1 | g), data, family = binomial)
  draws <- extract(fit, "fixef")
  for (name in c("x", "z")) {
    estimate <- lme4::fixef(oracle)[[name]]
    expect_true(abs(mean(draws[name, ]) - estimate) < 3 * sd(draws[name, ]),
                info = sprintf("%s: posterior mean %.3f, sd %.3f, glmer %.3f", name, mean(draws[name, ]),
                               sd(draws[name, ]), estimate))
  }
  # PRECONDITION: the probit scale is far off
  probit <- lme4::glmer(y ~ x + z + (1 | g), data, family = binomial("probit"))
  expect_true(abs(mean(draws["x", ]) - lme4::fixef(probit)[["x"]]) > 3 * sd(draws["x", ]))
})

# "auto", which dbarts takes, follows the response as NULL does
expect_identical(label(shape(family = "auto")), "binomial [probit]")
expect_identical(label(stan4bart(y ~ bart(u + v) + x + (1 | g), df, family = "auto", iter = 0L)),
                 "gaussian [identity]")
