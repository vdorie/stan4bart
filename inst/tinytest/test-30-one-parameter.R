# A fit whose parametric part is a single sampled parameter (one coefficient
# and, for a binary response, no residual sd): the per-chain adaptation
# summaries keep their parameter-by-chain shape.

set.seed(1)
n <- 60
d <- data.frame(y = rnorm(n), z = rbinom(n, 1L, 0.5), x = rnorm(n), x2 = rnorm(n),
                g = gl(4L, 15L))

fit_one <- function(formula, chains) {
  withCallingHandlers(
    stan4bart(formula, data = d, chains = chains, cores = 1L, iter = 12L, warmup = 6L,
              seed = 3L, verbose = -1L, bart_args = list(n.trees = 5L)),
    warning = function(w)
      if (startsWith(conditionMessage(w), "lme4 is not installed")) invokeRestart("muffleWarning"))
}

for (chains in 1:2) {
  for (resp in c("y", "z")) {
    for (grouped in c(FALSE, TRUE)) {
      f <- as.formula(paste(resp, "~ x2 + bart(x)", if (grouped) "+ (1 | g)" else ""))
      fit <- fit_one(f, chains)
      lab <- sprintf("%s, %d chain(s), grouped = %s", resp, chains, grouped)
      n_par <- nrow(fit$adaptation$snapshot)
      expect_true(is.matrix(fit$adaptation$inv_mass), info = lab)
      expect_equal(ncol(fit$adaptation$inv_mass), chains, info = lab)
      expect_equal(dimnames(fit$adaptation$inv_mass)$chain, paste0("chain:", seq_len(chains)),
                   info = lab)
      expect_equal(dim(fit$adaptation$snapshot), c(n_par, chains), info = lab)
      expect_equal(dim(fit$parametric)[3L], chains, info = lab)
      expect_equal(dim(fit$adaptation$trace$parametric)[c(1L, 3L)], c(n_par, chains), info = lab)
      expect_true(all(is.finite(fitted(fit))), info = lab)
    }
  }
}

# the binary, ungrouped fit has one parameter: the case the vector shape hit
fit <- fit_one(z ~ x2 + bart(x), 1L)
expect_equal(nrow(fit$adaptation$inv_mass), 1L)
