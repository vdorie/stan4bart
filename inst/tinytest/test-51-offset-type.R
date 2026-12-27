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
  identical(a$parametric, b$parametric) && identical(a$bart_train, b$bart_train) &&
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
  # and so with a formula that has no fixed effects to take out
  expect_true(same_draws(forest, fit_type(link, "(1 | g) + bart(u + v)", offset, "parametric")), info = info)
  expect_true(same_draws(fit_type(link, "(1 | g) + bart(u + v)", offset, "fixef"),
                         fit_type(link, "(1 | g) + bart(u + v)", offset)), info = info)
}

# In place of the BART part, no draw of the others depends on the forest.
for (link in names(links)) for (offset in c("o", "zero")) {
  a <- fit_type(link, "x + (1 | g) + bart(u + v)", offset, "bart")
  b <- fit_type(link, "x + (1 | g) + bart(s)", offset, "bart", trees = 11L)
  expect_identical(a$parametric, b$parametric, info = paste(link, offset))
  # PRECONDITION: the forests differ
  expect_false(identical(a$bart_train, b$bart_train))
  # nor on the response of a row of weight zero
  flipped <- d
  flipped$z[d$w == 0] <- 1 - flipped$z[d$w == 0]
  flipped$y[d$w == 0] <- 100
  expect_identical(fit_type(link, "x + (1 | g) + bart(u + v)", offset, "bart", data = flipped)$parametric,
                   a$parametric, info = paste(link, offset))
}

# And their posterior is the one integration gives. With one coefficient, whose
# prior is normal(0, 1), and for a continuous response a residual standard
# deviation, whose prior is exponential(1), the integral is over a grid. The
# coefficient is that of the predictor less its mean, which is far from zero,
# over all rows, those of weight zero too, as in every other fit.
centered <- function(x) x - mean(x)
posterior_beta <- function(link, offset) {
  rows <- d$w > 0
  x <- centered(d$x)[rows]
  beta <- seq(-6, 6, length.out = 2401L)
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
  expect_equal(unname(extract(fit, "ev")),
               unname(links[[link]]$linkinv(outer(centered(d$x), beta) + d[[offset]])), tolerance = 1e-8,
               info = info)
}

# The same under QR = TRUE: under a flat prior the coefficients' mean is least
# squares of the predictors less their means, without an intercept.
fit <- fit_type("identity", "x + s + bart(u)", "o", "bart", trees = 1L, warmup = 500L, iter = 3000L,
                prior = NULL, QR = TRUE)
truth <- summary(lm(y ~ 0 + centered(x) + centered(s), d, subset = w > 0, offset = o))$coefficients
beta <- rowMeans(extract(fit, "fixef"))
expect_true(all(abs(beta - truth[, "Estimate"]) < 0.2 * truth[, "Std. Error"]),
            info = paste(format(beta), "against", format(truth[, "Estimate"]), collapse = "; "))

# The offset stands for what the BART part of another fit gives: with that of a
# default fit in its place the effects are the default fit's, though a predictor
# is far from zero, and whichever level of a factor comes first.
set.seed(52L)
m <- 300L
e <- data.frame(x = rnorm(m, 5), t = rbinom(m, 1L, 0.5), f = gl(3L, 1L, m), u = runif(m), g = gl(10L, 1L, m))
e$f_last <- factor(e$f, rev(levels(e$f)))
eta <- 0.8 * (e$x - 5) + 0.5 * e$t + c(0, 1, 2)[e$f] + sin(5 * e$u) + rnorm(10L, 0, 0.7)[e$g]
e$y <- eta + rnorm(m, 0, 0.5)
e$z <- rbinom(m, 1L, plogis(eta - 1))
for (link in c("identity", "logit"))
  for (rhs in c("x + t", "x + t + (1 | g)", "0 + f + x", "0 + f_last + x")) {
    # the formula is made in here for its environment, where the offset is found
    fit_effects <- function(part, type) {
      formula <- as.formula(paste(if (link == "identity") "y ~" else "z ~", rhs, "+ bart(u)"))
      suppressMessages(stan4bart(formula, e, family = links[[link]], offset = part, offset_type = type,
                                 bart_args = list(n.trees = 20L), chains = 2L, cores = 1L, warmup = 500L,
                                 iter = 1500L, seed = 7L, verbose = -1L))
    }
    whole <- fit_effects(NULL, "default")
    fed <- fit_effects(rowMeans(extract(whole, "indiv.bart")), "bart")
    a <- extract(whole, "fixef")
    b <- extract(fed, "fixef")
    expect_identical(rownames(b), rownames(a), info = paste(link, rhs))
    expect_true(all(abs(rowMeans(b) - rowMeans(a)) < 0.5 * apply(a, 1L, sd)),
                info = paste(link, rhs, paste(format(c(rowMeans(a), rowMeans(b)), digits = 3), collapse = " ")))
    if (grepl("g)", rhs, fixed = TRUE))
      expect_true(abs(mean(sqrt(extract(fed, "Sigma")$g)) / mean(sqrt(extract(whole, "Sigma")$g)) - 1) < 0.25,
                  info = paste(link, rhs))
  }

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
    words <- paste0("this fit has no ", if (part == "indiv.fixef") "fixed" else "random",
                    " effects: its offset takes their place (offset_type = \"", type, "\")")
    expect_error(extract(fit, part), words, fixed = TRUE, info = paste(type, part))
    expect_error(predict(fit, d, type = part), words, fixed = TRUE, info = paste(type, part))
  }
}

# So it is on test rows, with their own offset. The predictors of other rows
# come less their means over the fit's rows, not over their own.
rows <- d[1:6, ]
rows$x <- rows$x + 1
for (type in names(kept)) {
  fit <- fit_type("identity", whole, "o", type, test = rows, offset_test = 1:6)
  expect_equal(unname(extract(fit, "ev", "test")), unname(Reduce(`+`, lapply(kept[[type]], function(part)
    extract(fit, part, "test"))) + 1:6), info = type)
  if ("indiv.fixef" %in% kept[[type]]) {
    effects <- unname(outer(rows$x - mean(d$x), as.vector(extract(fit, "fixef"))))
    expect_equal(unname(extract(fit, "indiv.fixef", "test")), effects, info = type)
    expect_equal(unname(predict(fit, rows, type = "indiv.fixef")), effects, info = type)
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
  expect_identical(as.vector(fit$callback), as.vector(fit$parametric), info = info)
  expect_identical(bare$callback, fit$callback, info = info)
  rows <- grepl("^(aux|beta|theta_L)\\.", rownames(fit$parametric))
  expect_identical(as.vector(bare$kept_pars), if (any(rows)) as.vector(fit$parametric[rows, , ]), info = info)
  # the compiled test callback writes 12 other values first
  compiled <- fit_two(callback = copy, n.callback.values = 12L + nrow(fit$parametric))
  expect_identical(as.vector(compiled$callback[-(1:12), , ]), as.vector(fit$parametric), info = info)
  for (part in setdiff(c("fixef", "indiv.fixef", "ranef", "indiv.ranef", "Sigma"),
                       c(kept[[type]], sub("indiv.", "", kept[[type]], fixed = TRUE),
                         if ("indiv.ranef" %in% kept[[type]]) "Sigma")))
    expect_error(extract(bare, part), "its offset takes their place", info = paste(info, part))
}

# a prior given for effects the offset replaces is not used, and a warning says
# so; a fit can give others, as where lme4 is not installed
warned <- function(...) {
  words <- character()
  withCallingHandlers(fit_type("identity", whole, "o", ..., iter = 20L), warning = function(w) {
    words <<- c(words, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  grep("is not used", words, fixed = TRUE, value = TRUE)
}
expect_identical(warned("parametric", prior = normal(0, 1), prior_covariance = decov(2)),
                 c("'prior' is not used, as the offset replaces the fixed effects",
                   "'prior_covariance' is not used, as the offset replaces the random effects"))
expect_identical(warned("fixef", prior_covariance = decov(2)), character())
# and one with a value for each coefficient is not held against the none left
for (type in c("fixef", "parametric")) {
  fit <- suppressWarnings(fit_type("identity", "x + s + (1 | g) + bart(u + v)", "o", type,
                                   prior = normal(c(0, 1), 2)))
  expect_null(fit$prior, info = type)
}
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

# The latent values of a probit fit whose BART part is replaced are normals above
# a bound: from the normal itself below 0.45, from an exponential past there.
# Another distribution there gives a far smaller p-value than chance does under any
# library's normals and exponentials.
normal_above <- function(lower, n) .Call(stan4bart:::C_stan4bart_normal_above, lower, n, 7L)
for (lower in c(-3, 0.4, 0.5, 1, 3, 10, 200)) {
  x <- normal_above(lower, 1e5L)
  expect_true(min(x) > lower, info = lower)
  above <- exp(pnorm(x, lower.tail = FALSE, log.p = TRUE) - pnorm(lower, lower.tail = FALSE, log.p = TRUE))
  expect_true(suppressWarnings(ks.test(above, "punif"))$p.value > 1e-10, info = lower)
}
# and where the square of the bound overflows
expect_identical(normal_above(1e160, 3L), rep(1e160, 3L))

# In place of the BART part the offset has to hold the overall level: a
# continuous fit whose response less the offset is far from 0 says so.
level <- function(offset, rhs = "x + (1 | g) + bart(u + v)", link = "identity") {
  words <- character()
  withCallingHandlers(fit_type(link, rhs, "off", "bart", data = cbind(d, off = offset), iter = 20L),
                      warning = function(w) {
                        words <<- c(words, conditionMessage(w))
                        invokeRestart("muffleWarning")
                      })
  grep("^the response less 'offset'", words, value = TRUE)
}
# what it advises is what ends it
expect_true(endsWith(level(d$y - 10), "comes out too large; add the overall level to 'offset'"))
expect_identical(length(level(d$y - 10)), 1L)
expect_identical(length(level(d$y + 10)), 1L)
expect_identical(length(level(d$o)), 0L)
expect_identical(length(level(rep(-10, n), link = "probit")), 0L)
# rows of weight 0 have no say
expect_identical(length(level(ifelse(d$w == 0, -100, d$o))), 0L)

# the BART part an offset replaces has no draws, stored or recomputed
for (store in c("fits", "trees")) {
  fit <- fit_type("identity", whole, "o", "bart", store = store, test = d[1:4, ], offset_test = 1:4)
  words <- "this fit has no BART part: its offset takes its place (offset_type = \"bart\")"
  for (sample in c("train", "test")) {
    expect_error(extract(fit, "indiv.bart", sample), words, fixed = TRUE, info = store)
    expect_error(fitted(fit, "indiv.bart", sample), words, fixed = TRUE, info = store)
  }
  expect_error(predict(fit, d, type = "indiv.bart"), words, fixed = TRUE, info = store)
  expect_equal(as.vector(fitted(fit)), rowMeans(extract(fit, "ev")), info = store)
}
