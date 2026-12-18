# stan4bart honors a binary response's 0/1 weights: they name rows in and out
# of the likelihood rather than a precision, so they must reach the BART
# sampler's data, where dbarts reads them, instead of being dropped. Each case
# runs under both links.

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(60, TRUE, TRUE, TRUE)
df <- with(testData, data.frame(x, g.1, g.2, y, z))
rm(testData)

a <- as.double(seq_len(nrow(df)) %% 4L != 1L)

for (link in c("probit", "logit")) {
  family <- binomial(link = link)

  # the sampler stan4bart drives holds the membership its weights state: dbarts
  # keeps a binary fit's 0/1 weights on the sampler's data, where its engine
  # reads them as the rows in the likelihood
  fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                   family = family, weights = a,
                   cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6, seed = 11,
                   bart_args = list(n.trees = 5, keepTrees = TRUE))
  membership <- function(sampler) model.weights(model.frame(sampler$data))
  expect_identical(membership(stan4bart:::getBartSampler(fit)), a, info = link)

  # a masked row leaves the likelihood: substituting arbitrary labels at the
  # inactive rows leaves every active row's draw bitwise, matching dbarts's own
  # front-door test for the same rule
  fitWithResponse <- function(y) {
    df2 <- df
    df2$y <- y
    stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df2,
             family = family, weights = a,
             cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6, seed = 11,
             bart_args = list(n.trees = 5))
  }
  fit.orig <- fitWithResponse(df$y)
  y.flipped <- df$y
  y.flipped[a == 0] <- 1 - y.flipped[a == 0]
  fit.flipped <- fitWithResponse(y.flipped)

  ev.orig    <- extract(fit.orig, "ev")
  ev.flipped <- extract(fit.flipped, "ev")
  expect_identical(ev.orig[a == 1, , drop = FALSE], ev.flipped[a == 1, , drop = FALSE], info = link)

  # the mask is not a no-op: an unmasked (all-ones weight) fit draws differently
  fit.unmasked <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                            family = family, weights = rep(1, nrow(df)),
                            cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6, seed = 11,
                            bart_args = list(n.trees = 5))
  ev.unmasked <- extract(fit.unmasked, "ev")
  expect_false(identical(ev.orig[a == 1, , drop = FALSE], ev.unmasked[a == 1, , drop = FALSE]), info = link)

  # a weight vector that is not all 0/1 keeps no row or holds none out, and is
  # refused under either link, though dbarts' logistic model reads such weights
  # as counts
  expect_error(
    stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
             family = family, weights = runif(nrow(df), 0.5, 2),
             cores = 1, verbose = -1L, chains = 1, warmup = 3, iter = 6,
             bart_args = list(n.trees = 5)),
    "the weights of a binary fit must be 0 or 1, which keep a row or hold it out", fixed = TRUE,
    info = link
  )
}

rm(a, fit, membership, fitWithResponse, fit.orig, fit.flipped, ev.orig, ev.flipped,
   fit.unmasked, ev.unmasked, y.flipped, df, link, family)
