# Several group terms on one grouping factor, as (x || g), which is
# (1 | g) + (0 + x | g): everything that pairs a term with its factor's groups,
# names or covariance, against the stored draws.
#   (1) ranef has one array a factor, with the predictors of all of its terms,
#       and Sigma one a term, whatever the other factors and the terms' order;
#   (2) training, test and new rows take each effect under its own group;
#   (3) a new group's effects are drawn from each term's own covariance;
#   (4) a new group is not taken for a group of another factor;
#   (5) one column twice for one factor is refused.

set.seed(50)
n <- 120L
df <- data.frame(u = rnorm(n), x = rnorm(n), z = rnorm(n),
                 g = factor(sample(rep_len(paste0("g", 1:4), n))),
                 h = factor(sample(rep_len(paste0("h", 1:4), n))),
                 k = factor(sample(rep_len(paste0("k", 1:7), n))))
b <- matrix(rnorm(21L), 7L)
df$y <- with(df, sin(u) + b[g, 1L] + b[g, 2L] * x + b[g, 3L] * z + 2 * b[h, 1L] + rnorm(n, 0, 0.5))

fit_it <- function(terms, data = df, ...)
  stan4bart(as.formula(paste("y ~ bart(u) +", terms)), data, cores = 1L, chains = 2L, warmup = 5L,
            iter = 12L, seed = 1L, verbose = -1L, ...)

# rows of the fit's groups, of new ones, and of both
some <- c(2L, 5L, 9L)
rows_of <- function(new) {
  rows <- df[1:12, ]
  for (name in c("g", "h", "k")) {
    groups <- as.character(rows[[name]])
    groups[new] <- paste0(name, "_new", seq_along(new) %% 2L)
    rows[[name]] <- factor(groups)
  }
  rows
}
tests <- list(old = rows_of(integer()), mixed = rows_of(some), new = rows_of(1:12))

# each model's stored effects, term by term in the order they are stored
models <- list(
  "(x || g)" = list(c("g", "(Intercept)"), c("g", "x")),
  "(x || g) + (1 | h)" = list(c("g", "(Intercept)"), c("g", "x"), c("h", "(Intercept)")),
  "(1 | g) + (1 | h) + (0 + x | g)" = list(c("g", "(Intercept)"), c("h", "(Intercept)"), c("g", "x")),
  # terms are stored by their factors' counts of groups, which reverses these
  "(x || g) + (1 | k)" = list(c("k", "(Intercept)"), c("g", "x"), c("g", "(Intercept)")),
  "(1 + x | g) + (0 + z | g)" = list(c("g", "(Intercept)", "x"), c("g", "z")),
  "(1 | g / h)" = list(c("h:g", "(Intercept)"), c("g", "(Intercept)")))

group_of <- function(data, factors)
  do.call(paste, c(lapply(strsplit(factors, ":")[[1L]], function(name) as.character(data[[name]])), sep = ":"))

for (terms in names(models)) {
  fit <- fit_it(terms, test = tests$mixed, bart_args = list(n.trees = 3L, keepTrees = TRUE),
                callback = function(draw) draw$parameters)
  model <- models[[terms]]
  factors <- vapply(model, `[[`, "", 1L)
  predictors <- lapply(model, `[`, -1L)

  stored <- fit$parametric[startsWith(dimnames(fit$parametric)[[1L]], "b."), , ]
  effect_names <- unlist(Map(function(name, columns) {
    # the groups of h:g as lme4 lists them, by h and then by g
    groups <- if (name == "h:g") {
      pairs <- expand.grid(g = levels(df$g), h = levels(df$h))
      intersect(paste(pairs$h, pairs$g, sep = ":"), group_of(df, name))
    } else levels(df[[name]])
    paste0("b[", columns, " ", name, ":", rep(groups, each = length(columns)), "]")
  }, factors, predictors), use.names = FALSE)
  expect_equal(length(effect_names), dim(stored)[1L], info = terms)
  dimnames(stored) <- list(effect_names, NULL, NULL)
  expect_equal(grep("^b\\[", colnames(as.matrix(fit)), value = TRUE), effect_names, info = terms)

  ranef <- extract(fit, "ranef", combine_chains = FALSE)
  expect_identical(names(ranef), unique(factors), info = terms)
  for (name in names(ranef)) {
    columns <- unlist(predictors[factors == name])
    expect_identical(dimnames(ranef[[name]])$predictor, columns, info = terms)
    expect_identical(names(dimnames(ranef[[name]])), c("predictor", "group", "iterations", "chains"),
                     info = terms)
    for (column in columns)
      expect_equal(ranef[[name]][column, , , ],
                   stored[paste0("b[", column, " ", name, ":", dimnames(ranef[[name]])$group, "]"), , ],
                   check.attributes = FALSE, info = paste(terms, name, column))
  }
  expect_equal(fitted(fit, "ranef"), lapply(ranef, function(x) apply(x, 1:2, mean)),
               check.attributes = FALSE, info = terms)

  # one covariance a term, from its own part of the stored factor
  Sigma <- extract(fit, "Sigma")
  expect_identical(names(Sigma), if (anyDuplicated(factors)) make.names(factors, unique = TRUE) else factors,
                   info = terms)
  theta <- matrix(fit$parametric[startsWith(dimnames(fit$parametric)[[1L]], "theta_L."), , ], ncol = 14L)
  size <- lengths(predictors)
  ends <- cumsum(size * (size + 1L) / 2L)
  for (j in seq_along(size)) {
    by_hand <- apply(theta[seq.int(c(0L, ends)[j] + 1L, ends[j]), , drop = FALSE], 2L, function(values) {
      L <- matrix(0, size[j], size[j])
      L[lower.tri(L, diag = TRUE)] <- values
      tcrossprod(L)
    })
    expect_equal(c(Sigma[[j]]), c(by_hand), info = terms)
    expect_identical(dimnames(Sigma[[j]])[[1L]], predictors[[j]], info = terms)
  }

  # a factor of several predictors names them, over all of its terms
  several <- vapply(factors, function(name) length(unlist(predictors[factors == name])) > 1L, NA)
  expect_identical(names(fit$mixing),
                   c("sigma", unlist(Map(function(name, columns, several)
                     paste0(name, " sd", if (several) paste0(" ", columns)), factors, predictors, several),
                     use.names = FALSE), "fit"), info = terms)
  expect_identical(unname(lapply(fit$prior_covariance$predictor_scale, names)), predictors, info = terms)

  # an R callback's parameters are the stored ones, under their stored names
  expect_equal(extract(fit, "callback"), extract(fit, "parametric"), check.attributes = FALSE, info = terms)
  expect_identical(dimnames(fit$callback)[[1L]], dimnames(fit$parametric)[[1L]], info = terms)

  # Zb from the names alone; a group with no stored effect adds nothing
  zb <- function(data) {
    result <- 0
    for (j in seq_along(factors)) for (column in predictors[[j]]) {
      at <- match(paste0("b[", column, " ", factors[j], ":", group_of(data, factors[j]), "]"), effect_names)
      effects <- matrix(stored, length(effect_names))[at, ]
      effects[is.na(at), ] <- 0
      result <- result + effects * if (column == "(Intercept)") 1 else data[[column]]
    }
    result
  }
  expect_equal(extract(fit, "indiv.ranef"), zb(df), check.attributes = FALSE, info = terms)
  expect_equal(extract(fit, "indiv.ranef", sample = "test", sample_new_levels = FALSE), zb(tests$mixed),
               check.attributes = FALSE, info = terms)
  for (rows in names(tests))
    expect_equal(predict(fit, tests[[rows]], "indiv.ranef", sample_new_levels = FALSE), zb(tests[[rows]]),
                 check.attributes = FALSE, info = paste(terms, rows))
  set.seed(2)
  sampled <- predict(fit, tests$mixed, "indiv.ranef")
  known <- if (terms == "(1 | g / h)") Reduce(`&`, lapply(factors, function(name)
    group_of(tests$mixed, name) %in% group_of(df, name))) else !(1:12 %in% some)
  expect_equal(sampled[known, ], zb(tests$mixed)[known, ], check.attributes = FALSE, info = terms)
  expect_true(all(sampled[!known, ] != zb(tests$mixed)[!known, ]), info = terms)
}

# The effects of new groups under (x || g) are independent normals of each
# term's own standard deviation: sd times the deviates, a group at a time
fit <- fit_it("(x || g)", bart_args = list(n.trees = 3L, keepTrees = TRUE))
sds <- sqrt(rbind(c(extract(fit, "Sigma")$g), c(extract(fit, "Sigma")$g.1)))
groups <- data.frame(u = 0, x = rep(0:1, each = 2L), g = factor(rep(c("n1", "n2"), 2L)))
set.seed(4)
drawn <- predict(fit, groups, "indiv.ranef")
set.seed(4)
effects <- array(rnorm(2L * ncol(sds) * 2L), c(2L, ncol(sds), 2L)) * c(sds)
expect_equal(unname(drawn[1:2, ]), t(effects[1L, , ]))
expect_equal(unname(drawn[3:4, ] - drawn[1:2, ]), t(effects[2L, , ]))

# beside a term of two predictors, which have that term's covariance
fit <- fit_it("(1 + x | g) + (0 + z | g)", bart_args = list(n.trees = 3L, keepTrees = TRUE))
Sigma <- extract(fit, "Sigma")
groups <- data.frame(u = 0, x = c(0, 1, 0), z = c(0, 0, 1), g = factor("n1"))
set.seed(4)
drawn <- predict(fit, groups, "indiv.ranef")
effects <- rbind(drawn[1L, ], drawn[2L, ] - drawn[1L, ], drawn[3L, ] - drawn[1L, ])
set.seed(4)
deviates <- matrix(rnorm(3L * ncol(drawn)), 3L)
by_hand <- vapply(seq_len(ncol(drawn)), function(i)
  c(t(chol(Sigma$g[, , i])) %*% deviates[1:2, i], sqrt(Sigma$g.1[, , i]) * deviates[3L, i]), double(3L))
expect_equal(effects, by_hand)

# under na.exclude, and where the forest's fits are recomputed in blocks
with_na <- df
with_na$x[3L] <- NA
fit_na <- fit_it("(x || g)", with_na, na.action = na.exclude, bart_args = list(n.trees = 3L))
effects <- extract(fit_na, "ranef")$g
expect_equal(extract(fit_na, "indiv.ranef")[-3L, ],
             effects["(Intercept)", as.character(df$g[-3L]), ] + effects["x", as.character(df$g[-3L]), ] * df$x[-3L],
             check.attributes = FALSE)
expect_true(all(is.na(extract(fit_na, "indiv.ranef")[3L, ])))
fit_trees <- fit_it("(x || g)", test = tests$mixed, store = "trees", bart_args = list(n.trees = 3L))
expect_equal(fitted(fit_trees, sample = "test", sample_new_levels = FALSE),
             rowMeans(extract(fit_trees, sample = "test", sample_new_levels = FALSE)))

# New rows whose groups, listed factor by factor, are named as the fit's are:
# 1 2 3 of g and 4 5 of h in the fit, 1 2 3 4 of g and 5 of h here
two <- transform(df, g = factor(rep_len(1:3, n)), h = factor(rep_len(rep(4:5, each = 3L), n)))
fit_two <- fit_it("(1 | g) + (1 | h)", two, bart_args = list(n.trees = 3L, keepTrees = TRUE))
ranef <- extract(fit_two, "ranef")
expect_equal(predict(fit_two, data.frame(u = 0, g = factor(1:4), h = factor(5)), "indiv.ranef",
                     sample_new_levels = FALSE),
             rbind(ranef$g[1L, , ], 0) + rep(ranef$h[1L, "5", ], each = 4L), check.attributes = FALSE)

# a new group's effect at each warmup draw has that draw's covariance
many <- data.frame(u = 0, g = factor(paste0("n", 1:1000)))
fit_warm <- fit_it("(1 | g)", test = many, save_warmup = TRUE, bart_args = list(n.trees = 3L))
set.seed(5)
drawn <- extract(fit_warm, "indiv.ranef", sample = "test", include_warmup = TRUE)
# the sd of 1000 normals is within 0.12 of 1 at over five standard errors
expect_true(all(abs(apply(drawn, 2L, sd) / sqrt(extract(fit_warm, "Sigma", include_warmup = TRUE)$g) - 1) < 0.12))

expect_error(fit_it("(1 | g) + (0 + x | g) + (0 + x | g)"), "x is included multiple times")
expect_error(fit_it("(x | g) + (x | g)"), "(Intercept), x are included multiple times", fixed = TRUE)
