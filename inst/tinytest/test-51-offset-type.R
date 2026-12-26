# 'offset_type': an offset that replaces a part of the model leaves the fit of
# the model without that part, the offset added in its place

options(mc.cores = 2L)

n <- 80L
set.seed(51L)
d <- data.frame(x = rnorm(n, 2), s = rnorm(n), u = runif(n), v = runif(n), g = gl(8L, n / 8L))
d$o <- 0.4 * d$x - 0.5 + rnorm(8L, 0, 0.5)[d$g]
d$zero <- 0
eta <- sin(5 * d$u) + 0.5 * (d$x - 2) + rnorm(8L, 0, 0.7)[d$g]
d$y <- eta + rnorm(n, 0, 0.5)
d$z <- rbinom(n, 1L, pnorm(eta))
d$w <- rep_len(c(1, 1, 0, 1), n)
links <- list(identity = gaussian(), probit = binomial("probit"), logit = binomial("logit"))

# a fit of the response the link is for, the offset a column named by a string
fit_type <- function(link, rhs, offset = "o", type = "default", data = d, ..., trees = 5L,
                     warmup = 15L, iter = 30L) {
  formula <- as.formula(paste(if (link == "identity") "y ~" else "z ~", rhs))
  call <- substitute(stan4bart(formula, data, weights = w, offset = OFFSET, offset_type = type,
                               family = links[[link]], bart_args = list(n.trees = trees, keepTrees = TRUE),
                               chains = 2L, cores = 1L, warmup = warmup, iter = iter, seed = 7L,
                               verbose = -1L, ...), list(OFFSET = as.name(offset)))
  eval(call)
}
same_draws <- function(a, b)
  identical(a$stan, b$stan) && identical(a$bart_train, b$bart_train) &&
    identical(extract(a, "ev"), extract(b, "ev"))

# In place of the fixed or the random effects, the fit is the one of the formula
# without them, draw for draw, whether or not the offset is zero on every row.
for (link in names(links)) for (offset in c("o", "zero")) {
  info <- paste(link, offset)
  whole <- "x + s + (1 | g) + bart(u + v)"
  expect_true(same_draws(fit_type(link, whole, offset, "fixef"),
                         fit_type(link, "(1 | g) + bart(u + v)", offset)), info = info)
  expect_true(same_draws(fit_type(link, whole, offset, "ranef"),
                         fit_type(link, "x + s + bart(u + v)", offset)), info = info)
  # In place of both it is the one fit whatever they were, as the model that is
  # left does not have them. A formula of BART terms alone is not accepted.
  forest <- fit_type(link, whole, offset, "parametric")
  expect_true(same_draws(forest, fit_type(link, "x + bart(u + v)", offset, "fixef")), info = info)
  expect_true(same_draws(forest, fit_type(link, "(1 | g) + bart(u + v)", offset, "ranef")), info = info)
}

# In place of the BART part, no draw of the others depends on the forest.
for (link in names(links)) for (offset in c("o", "zero")) {
  a <- fit_type(link, "x + (1 | g) + bart(u + v)", offset, "bart")
  b <- fit_type(link, "x + (1 | g) + bart(s)", offset, "bart", trees = 11L)
  expect_identical(a$stan, b$stan, info = paste(link, offset))
  # PRECONDITION: the forests differ
  expect_false(identical(a$bart_train, b$bart_train))
  # nor on the response of a row of weight zero
  flipped <- d
  flipped$z[d$w == 0] <- 1 - flipped$z[d$w == 0]
  flipped$y[d$w == 0] <- 100
  expect_identical(fit_type(link, "x + (1 | g) + bart(u + v)", offset, "bart", data = flipped)$stan,
                   a$stan, info = paste(link, offset))
}

# And their posterior is the one integration gives. With one coefficient, whose
# prior is normal(0, 1), and for a continuous response a residual standard
# deviation, whose prior is exponential(1), the integral is over a grid. The
# predictor's mean is far from zero: no part is left to take up the level, so
# the coefficient is the one of the predictor as given.
posterior_beta <- function(link, offset) {
  rows <- d$w > 0
  x <- d$x[rows]
  beta <- seq(-4, 4, length.out = 1601L)
  mean_at <- outer(x, beta) + d[[offset]][rows]
  log_density <- if (link == "identity") {
    sigma <- exp(seq(-3, 3, length.out = 241L))
    squares <- colSums((d$y[rows] - mean_at)^2)
    # sigma on an even grid of its logarithm, whose Jacobian is sigma
    joint <- outer(squares, sigma, function(s, sigma)
      -s / (2 * sigma^2) - length(x) * log(sigma) - sigma + log(sigma))
    top <- max(joint)
    log(rowSums(exp(joint - top)))
  } else {
    sign <- 2 * d$z[rows] - 1
    colSums(if (link == "probit") pnorm(sign * mean_at, log.p = TRUE) else
      plogis(sign * mean_at, log.p = TRUE))
  }
  log_density <- log_density + dnorm(beta, log = TRUE)
  p <- exp(log_density - max(log_density))
  p <- p / sum(p)
  # PRECONDITION: the grid holds the posterior
  stopifnot(max(p[c(1L, length(p))]) < 1e-12)
  m <- sum(p * beta)
  c(mean = m, sd = sqrt(sum(p * (beta - m)^2)))
}
for (link in names(links)) for (offset in c("o", "zero")) {
  priors <- list(prior = quote(normal(0, 1, autoscale = FALSE)))
  if (link == "identity") priors$prior_aux <- quote(exponential(1, autoscale = FALSE))
  fit <- do.call(fit_type, c(list(link, "x + bart(u)", offset, "bart", trees = 1L, warmup = 500L,
                                  iter = 3000L), priors))
  truth <- posterior_beta(link, offset)
  beta <- as.vector(extract(fit, "fixef"))
  info <- sprintf("%s %s: mean %.3f, sd %.3f, against %.3f, %.3f", link, offset, mean(beta), sd(beta),
                  truth[["mean"]], truth[["sd"]])
  expect_true(abs(mean(beta) - truth[["mean"]]) < 0.2 * truth[["sd"]], info = info)
  expect_true(abs(sd(beta) / truth[["sd"]] - 1) < 0.15, info = info)
  # and the expected value is of the predictor as given
  expect_equal(unname(extract(fit, "ev")),
               unname(links[[link]]$linkinv(outer(d$x, beta) + d[[offset]])), tolerance = 1e-8,
               info = info)
}

# QR = TRUE rotates the predictors as given as well: under a flat prior the
# coefficients' mean is least squares without an intercept.
fit <- fit_type("identity", "x + s + bart(u)", "o", "bart", trees = 1L, warmup = 500L, iter = 3000L,
                prior = NULL, QR = TRUE)
truth <- summary(lm(y ~ 0 + x + s, d, subset = w > 0, offset = o))$coefficients
beta <- rowMeans(extract(fit, "fixef"))
expect_true(all(abs(beta - truth[, "Estimate"]) < 0.2 * truth[, "Std. Error"]),
            info = paste(format(beta), "against", format(truth[, "Estimate"]), collapse = "; "))

# What is reported: the expected value is the offset and the parts it does not
# replace, from the fit as at newdata, where an 'offset' given adds to the fit's.
whole <- "x + (1 | g) + bart(u + v)"
kept <- list(default = c("indiv.fixef", "indiv.ranef", "indiv.bart"),
             fixef = c("indiv.ranef", "indiv.bart"), ranef = c("indiv.fixef", "indiv.bart"),
             bart = c("indiv.fixef", "indiv.ranef"), parametric = "indiv.bart")
for (type in names(kept)) {
  for (offset in c("o", "zero")) {
    fit <- fit_type("identity", whole, offset, type)
    ev <- extract(fit, "ev")
    expect_equal(unname(ev), unname(Reduce(`+`, lapply(kept[[type]], function(part)
      extract(fit, part))) + d[[offset]]), info = paste(type, offset))
    expect_equal(unname(predict(fit, d)), unname(ev), info = paste(type, offset))
    expect_equal(as.vector(fitted(fit)), rowMeans(ev), info = paste(type, offset))
  }
  fit <- fit_type("identity", whole, "o", type)
  expect_equal(unname(predict(fit, d[1:5, ], offset = 3)),
               unname(Reduce(`+`, lapply(kept[[type]], function(part)
                 predict(fit, d[1:5, ], type = part))) + d$o[1:5] + 3), info = type)
  # a part that is replaced has no draws
  for (part in setdiff(c("indiv.fixef", "indiv.ranef"), kept[[type]])) {
    words <- paste0("the fit has no ", if (part == "indiv.fixef") "fixed" else "random",
                    " effects, which its offset replaced (offset_type = \"", type, "\")")
    expect_error(extract(fit, part), words, fixed = TRUE, info = paste(type, part))
    expect_error(predict(fit, d, type = part), words, fixed = TRUE, info = paste(type, part))
  }
}

# The mixing check, the callbacks and the draws a fit with keep_fits = FALSE
# keeps have the effects that are left, on the predictors' own scale under QR,
# and no others; a part that is replaced is named as such there too.
parameters <- function(draw) draw$parameters
copy <- .Call(stan4bart:::C_stan4bart_testCallback, "copy")
for (link in c("identity", "probit")) for (type in names(kept)) {
  info <- paste(link, type)
  fit_two <- function(...) fit_type(link, "x + s + (1 | g) + bart(u + v)", "o", type, QR = TRUE, ...)
  fit <- fit_two(callback = parameters)
  bare <- fit_two(callback = parameters, keep_fits = FALSE)
  expect_equal(names(fit$mixing), c(if (link == "identity") "sigma", if ("indiv.ranef" %in% kept[[type]]) "g sd",
                                    "fit", if ("indiv.fixef" %in% kept[[type]]) c("x coef", "s coef")),
               info = info)
  expect_identical(bare$mixing, fit$mixing, info = info)
  expect_identical(as.vector(fit$callback), as.vector(fit$stan), info = info)
  expect_identical(bare$callback, fit$callback, info = info)
  rows <- grepl("^(aux|beta|theta_L)\\.", rownames(fit$stan))
  expect_identical(as.vector(bare$kept_pars), if (any(rows)) as.vector(fit$stan[rows, , ]), info = info)
  # the compiled test callback writes 12 other values first
  compiled <- fit_two(callback = copy, n.callback.values = 12L + nrow(fit$stan))
  expect_identical(as.vector(compiled$callback[-(1:12), , ]), as.vector(fit$stan), info = info)
  for (part in setdiff(c("fixef", "indiv.fixef", "ranef", "indiv.ranef", "Sigma"),
                       c(kept[[type]], sub("indiv.", "", kept[[type]], fixed = TRUE),
                         if ("indiv.ranef" %in% kept[[type]]) "Sigma")))
    expect_error(extract(bare, part), "which its offset replaced", info = paste(info, part))
}

# a prior given for effects the offset replaces is not used, and a warning says so
warned <- function(...) {
  words <- character()
  withCallingHandlers(fit_type("identity", whole, "o", ..., iter = 20L), warning = function(w) {
    words <<- c(words, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  words
}
expect_identical(warned("parametric", prior = normal(0, 1), prior_covariance = decov(2)),
                 c("'prior' is not used, as the offset replaces the fixed effects",
                   "'prior_covariance' is not used, as the offset replaces the random effects"))
expect_identical(warned("fixef", prior_covariance = decov(2)), character())
expect_identical(warned("ranef", prior = normal(0, 1)), character())
expect_identical(warned("parametric"), character())

# a binary fit with nothing beside its trees prints and gives its draws, which
# have no column but the trees' own
fit <- fit_type("probit", whole, "o", "parametric")
expect_identical(nrow(as.matrix(fit)), 30L)
for (words in list(capture.output(print(fit)), capture.output(print(summary(fit)))))
  expect_true("offset:  in place of the fixed and random effects (offset_type = \"parametric\")" %in%
                words)

# without an offset the type says nothing
bare <- function(type) stan4bart(y ~ x + (1 | g) + bart(u + v), d, offset_type = type, chains = 1L,
                                 cores = 1L, warmup = 5L, iter = 10L, seed = 7L, verbose = -1L,
                                 bart_args = list(n.trees = 5L))
for (type in c("fixef", "ranef", "bart", "parametric"))
  expect_true(same_draws(bare(type), bare("default")), info = type)
