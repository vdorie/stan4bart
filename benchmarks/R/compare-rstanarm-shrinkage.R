#!/usr/bin/env Rscript
# The shrinkage coefficient priors, hs, hs_plus, laplace, lasso and
# product_normal, against rstanarm's.
#
# offset_type = "bart" replaces the forest with the user's offset f, so
#   stan4bart(y ~ x1 + ... + x5 + (1 | g) + bart(z), offset = f,
#             offset_type = "bart", prior = hs())
#   rstanarm::stan_glmer(y ~ 0 + x1 + ... + x5 + (1 | g), offset = f,
#                        prior = hs())
# have one posterior, continuous or binary under the logit link. The columns
# are centered in the data: stan4bart takes its own less their means, with the
# forest replaced as without, and stan_glmer does so only with an intercept.
# Three references are not a plain rstanarm fit:
#   hs_plus   rstanarm's posterior is improper (benchmarks/stan/hs_plus.stan
#             says why), so the reference is that program.
#   weights   rstanarm's weighted Gaussian likelihood takes sigma to the power
#             -sum(w) / 2, not one power of 1 / sigma for each row in, so it
#             draws another sigma. The reference is the unweighted fit of the
#             rows of positive weight with y, the columns, f and the group's
#             intercept each multiplied by sqrt(w), which is the weighted
#             model itself.
#   scaled    rstanarm scales none of the five by the data. stan4bart fits the
#             prior with autoscale = TRUE; the reference is the fit to the
#             columns each divided by its sd, or under QR to the orthogonal
#             ones of sd 1, with the prior's scale multiplied by hand by the
#             sd of a continuous response, and its coefficients taken back to
#             the columns in the data.
#
# Cells: normal as the control; the five families, continuous (n 200); the
# five under logit (n 400); hs with QR = TRUE; lasso with weights, some 0; and,
# scaled, each family continuous, hs with QR = TRUE, and hs and laplace under
# logit, with columns of sd 0.1 to 10 and a continuous response in units 50
# times those of the other cells. Two more scale the prior on sigma too, an
# exponential and a normal. The priors (PRIORS, SCALED_PRIORS and AUX, below)
# are narrow enough to move the posterior. At wide ones the data drown
# laplace's, lasso's and product_normal's: a lasso without its factor sqrt(2)
# passed at a scale of 2.5.
# Quantities: the five coefficients, the residual sd (continuous) and the
# group sd.
#
# The references are recorded once, with the data and the priors they were
# fit to, in benchmarks/baselines/shrinkage-reference.rds. One is recorded only
# if, for every quantity, R-hat is at most 1.01 and the bulk and tail effective
# sizes are at least 1000, and at most 0.1% of its transitions diverged. A run
# first checks that stan4bart's priors and the simulated data are the recorded
# ones, and stops if they are not.
#
# Rule, per cell and seed, fixed before any run:
#   validity: stan4bart's R-hat at most 1.01, and its bulk and tail effective
#     sizes at least 1000, for every quantity. A miss is a finding on mixing,
#     neither a pass nor evidence of a wrong density.
#   comparison: each quantity's mean, sd and 5% and 95% points within 4
#     sqrt(mcse_stan4bart^2 + mcse_reference^2) of the reference's (posterior's
#     mcse_mean, mcse_sd and mcse_quantile). A difference that is missing, as
#     where a wrong density leaves a coefficient constant, counts as outside.
# Over all cells and two seeds that is about 1300 differences, one of which
# falls outside by chance in about 1 run of 13. So where exactly one is outside
# and every fit is valid, the run fits that cell once more, at a new seed, and
# passes if that fit is valid with every difference inside. Anything else
# outside or not valid is a failure. The control runs first and must pass, or
# the harness is wrong. At effective sizes of 1000 and 4000 the rule sees a
# shift of about 0.14 posterior sd in a mean.
#
# Usage:
#   Rscript benchmarks/R/compare-rstanarm-shrinkage.R run <outdir> [iter [seeds [cells]]]
#   Rscript benchmarks/R/compare-rstanarm-shrinkage.R summarize <outdir>
#   Rscript benchmarks/R/compare-rstanarm-shrinkage.R mixing <out.csv> [seeds]
#   Rscript benchmarks/R/compare-rstanarm-shrinkage.R record <reference.rds> <rstanarm tarball> [cells [iter]]
# run fits stan4bart at each seed (4 chains, 1000 warmup, iter kept draws a
# chain, default 10000; seeds an R expression, default 1:2; cells separated by
# commas, default all), writes <outdir>/<cell>-<seed>.rds, makes the repeat the
# rule asks for and prints the verdict. outdir may not hold runs already, so
# that a verdict is on one build. summarize prints a finished run again. mixing
# fits each family, at its constructor's defaults and so scaled by the data, to
# 1000 rows at adapt_delta
# 0.8 and 0.95 and writes the steps per draw, effective sizes and times. record
# fits the named cells' references (iter kept draws a chain, default 5000,
# after a fifth as many of warmup) and adds them to the file; the tarball is
# the CRAN source of the installed rstanarm, whose checksum is kept. Only
# record needs rstanarm and rstan. At most STAN4BART_BENCH_CORES (default 2)
# chains run at once.

suppressMessages(library(posterior))

BAND <- 4
MAX_RHAT <- 1.01
MIN_ESS <- 1000
MAX_DIVERGENT <- 0.001
CHAINS <- 4L
WARMUP <- 1000L
ADAPT_DELTA <- 0.95
REFERENCE_SEED <- 20261226L

FAMILIES <- c("normal", "hs", "hs_plus", "laplace", "lasso", "product_normal")
COLUMNS <- paste0("x", 1:5)

# the arguments of each family's constructor
PRIORS <- list(
  normal = list(location = 0, scale = 0.5),
  hs = list(df = 1, global_df = 1, global_scale = 0.05, slab_df = 4, slab_scale = 0.5),
  hs_plus = list(df1 = 1, df2 = 4, global_df = 1, global_scale = 0.05, slab_df = 4, slab_scale = 0.5),
  laplace = list(location = 0, scale = 0.2),
  lasso = list(df = 4, location = 0, scale = 0.05),
  product_normal = list(df = 2, location = 0, scale = 0.4)
)

# The same for the scaled cells, whose scales are multiples of the response's sd
# over the column's: about as narrow as the ones above, where the response's sd
# is near 2.5.
SCALED_PRIORS <- modifyList(PRIORS, list(
  normal = list(scale = 0.2),
  hs = list(slab_scale = 0.2),
  hs_plus = list(slab_scale = 0.2),
  laplace = list(scale = 0.08),
  lasso = list(scale = 0.02),
  product_normal = list(df = 3, scale = 0.4)))
# those on sigma, where a cell names one: multiples of the response's sd as well
AUX <- list(exponential = list(rate = 40), normal = list(location = 0, scale = 0.1))
COLUMN_UNITS <- c(0.1, 1, 10, 1, 1)
RESPONSE_UNIT <- 50

make_cell <- function(family, logit = FALSE, QR = FALSE, weighted = FALSE, scaled = FALSE, aux = NULL)
  list(family = family, logit = logit, QR = QR, weighted = weighted, scaled = scaled, aux = aux)

CELLS <- c(
  sapply(FAMILIES, make_cell, simplify = FALSE),
  sapply(paste0(FAMILIES[-1L], "-logit"), function(name) make_cell(sub("-logit$", "", name), logit = TRUE),
         simplify = FALSE),
  list("hs-QR" = make_cell("hs", QR = TRUE), "lasso-weighted" = make_cell("lasso", weighted = TRUE)),
  sapply(paste0(FAMILIES, "-scaled"), function(name) make_cell(sub("-scaled$", "", name), scaled = TRUE),
         simplify = FALSE),
  list("hs-QR-scaled" = make_cell("hs", QR = TRUE, scaled = TRUE),
       "hs-logit-scaled" = make_cell("hs", logit = TRUE, scaled = TRUE),
       "laplace-logit-scaled" = make_cell("laplace", logit = TRUE, scaled = TRUE),
       "sigma-exponential-scaled" = make_cell("normal", scaled = TRUE, aux = "exponential"),
       "sigma-normal-scaled" = make_cell("normal", scaled = TRUE, aux = "normal"))
)

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
BENCHMARKS <- if (length(script) == 1L) dirname(dirname(normalizePath(script))) else "benchmarks"
REFERENCE_FILE <- file.path(BENCHMARKS, "baselines", "shrinkage-reference.rds")

n_cores <- function() {
  cores <- suppressWarnings(as.integer(Sys.getenv("STAN4BART_BENCH_CORES", "2")))
  if (is.na(cores) || cores < 1L) 2L else cores
}

# Five centered columns, a group intercept of sd 0.5 and a sine of z that the
# forest would fit, here the known offset f. A row of weight 0 lies far out, so
# that counting it would show.
simulate_data <- function(n, beta, n_groups, sigma, seed, logit = FALSE, weighted = FALSE) {
  set.seed(seed)
  X <- scale(matrix(rnorm(n * 5L), n, dimnames = list(NULL, COLUMNS)), scale = FALSE)
  z <- runif(n)
  g <- factor(rep_len(seq_len(n_groups), n))
  f <- (if (logit) 1 else 2) * sin(2 * pi * z)
  eta <- drop(X %*% beta) + f + rnorm(n_groups, 0, 0.5)[g]
  w <- if (weighted) runif(n, 0.5, 2) * (runif(n) > 0.2) else rep(1, n)
  y <- if (logit) rbinom(n, 1L, plogis(eta)) else rnorm(n, eta, ifelse(w > 0, sigma / sqrt(w), 10 * sigma))
  data.frame(y = y, X, z = z, g = g, f = f, w = w)
}

cell_data <- function(cell) {
  data <- simulate_data(if (cell$logit) 400L else 200L, c(1, 0.5, 0, 0, 0), 10L, sigma = 2, seed = 101L,
                        logit = cell$logit, weighted = cell$weighted)
  if (cell$scaled) {
    data[COLUMNS] <- Map(`*`, data[COLUMNS], COLUMN_UNITS)
    if (!cell$logit) data[c("y", "f")] <- data[c("y", "f")] * RESPONSE_UNIT
  }
  data
}

# The priors as the package named builds them, the coefficients' and sigma's
# from the arguments given.
make_priors <- function(family, package, arguments, aux = "exponential", aux_arguments = list(rate = 1)) {
  constructor <- function(name) getFromNamespace(name, package)
  list(coefficient = do.call(constructor(family), arguments), aux = do.call(constructor(aux), aux_arguments),
       covariance = constructor("decov")(1, 1, 1, 1))
}

# sigma's prior where a cell names none, in the response's units
plain_aux <- function(cell) list(rate = if (cell$scaled && !cell$logit) 1 / RESPONSE_UNIT else 1)

# The cell's priors as a call to stan4bart writes them.
written_priors <- function(cell) {
  arguments <- if (cell$scaled) c(SCALED_PRIORS[[cell$family]], autoscale = TRUE) else PRIORS[[cell$family]]
  if (is.null(cell$aux)) make_priors(cell$family, "stan4bart", arguments, aux_arguments = plain_aux(cell))
  else make_priors(cell$family, "stan4bart", arguments, cell$aux, c(AUX[[cell$aux]], autoscale = TRUE))
}

# The priors its reference is fit under, with every number written: in a scaled
# cell those on the coefficients of basis()'s columns.
reference_priors <- function(cell, package, data) {
  arguments <- (if (cell$scaled) SCALED_PRIORS else PRIORS)[[cell$family]]
  if (cell$scaled && !cell$logit) {
    field <- if (is.null(arguments$slab_scale)) "scale" else "slab_scale"
    # a product of df normals has its scale's power of df as its sd
    power <- if (cell$family == "product_normal") 1 / arguments$df else 1
    arguments[[field]] <- arguments[[field]] * sd(data$y)^power
  }
  if (is.null(cell$aux)) return(make_priors(cell$family, package, arguments, aux_arguments = plain_aux(cell)))
  aux <- AUX[[cell$aux]]
  if (cell$aux == "exponential") aux$rate <- aux$rate / sd(data$y) else aux$scale <- aux$scale * sd(data$y)
  make_priors(cell$family, package, arguments, cell$aux, aux)
}

# The matrix that takes the coefficients of a scaled cell's reference back to
# the columns X in the data: the reference is fit to X times it.
basis <- function(cell, X) {
  if (!cell$QR) return(diag(1 / apply(X, 2L, sd)))
  backsolve(qr.R(qr(X)), diag(ncol(X))) * sqrt(nrow(X) - 1)
}

fit_stan4bart <- function(data, cell, priors, iter, seed, adapt_delta = ADAPT_DELTA, cores = n_cores())
  stan4bart::stan4bart(y ~ x1 + x2 + x3 + x4 + x5 + (1 | g) + bart(z), data,
                       family = if (cell$logit) binomial() else gaussian(),
                       weights = w, offset = f, offset_type = "bart",
                       prior = priors$coefficient, prior_aux = priors$aux, prior_covariance = priors$covariance,
                       QR = cell$QR, adapt_delta = adapt_delta, chains = CHAINS, cores = cores,
                       warmup = WARMUP, iter = WARMUP + iter, seed = seed, verbose = -1L,
                       bart_args = list(n.trees = 1L))

# Each quantity's draws, an iterations x chains matrix.
draws_stan4bart <- function(fit) {
  fixef <- dbarts::extract(fit, "fixef", combine_chains = FALSE)
  draws <- sapply(COLUMNS, function(name) fixef[name, , ], simplify = FALSE)
  if (identical(fit$family$family, "gaussian"))
    draws$sigma <- dbarts::extract(fit, "sigma", combine_chains = FALSE)
  draws$sd_g <- sqrt(dbarts::extract(fit, "Sigma", combine_chains = FALSE)$g[1L, 1L, , ])
  draws
}

fit_reference <- function(data, cell, iter) {
  if (cell$scaled) {
    to_data <- basis(cell, as.matrix(data[COLUMNS]))
    data[COLUMNS] <- as.matrix(data[COLUMNS]) %*% to_data
  }
  fit <- if (cell$family == "hs_plus") fit_hs_plus(data, cell, iter) else fit_rstanarm(data, cell, iter)
  if (cell$scaled)
    fit$draws[COLUMNS] <- lapply(seq_along(COLUMNS), function(j)
      Reduce(`+`, Map(`*`, fit$draws[COLUMNS], to_data[j, ])))
  fit
}

REFERENCE_CONTROL <- list(adapt_delta = 0.99, max_treedepth = 12)
reference_warmup <- function(iter) iter %/% 5L

fit_rstanarm <- function(data, cell, iter) {
  priors <- reference_priors(cell, "rstanarm", data)
  # the weighted model, as an unweighted one of scaled rows
  data <- data[data$w > 0, ]
  data$root_w <- sqrt(data$w)
  scaled <- c("y", COLUMNS, "f")
  data[scaled] <- data[scaled] * data$root_w
  formula <- if (cell$weighted) y ~ 0 + x1 + x2 + x3 + x4 + x5 + (0 + root_w | g)
             else y ~ 0 + x1 + x2 + x3 + x4 + x5 + (1 | g)
  fit <- rstanarm::stan_glmer(formula, data, family = if (cell$logit) binomial() else gaussian(),
                              offset = f, prior = priors$coefficient, prior_aux = priors$aux,
                              prior_covariance = priors$covariance, QR = cell$QR && !cell$scaled, chains = CHAINS,
                              cores = n_cores(), warmup = reference_warmup(iter),
                              iter = reference_warmup(iter) + iter, seed = REFERENCE_SEED, refresh = 0,
                              control = REFERENCE_CONTROL)
  draws <- as.array(fit)
  variance <- grep("^Sigma\\[g:", dimnames(draws)[[3L]], value = TRUE)
  list(stanfit = fit$stanfit,
       draws = c(sapply(c(COLUMNS, if (!cell$logit) "sigma"), function(name) draws[, , name], simplify = FALSE),
                 list(sd_g = sqrt(draws[, , variance]))))
}

hs_plus_program <- NULL

fit_hs_plus <- function(data, cell, iter) {
  if (is.null(hs_plus_program))
    hs_plus_program <<- rstan::stan_model(file.path(BENCHMARKS, "stan", "hs_plus.stan"))
  priors <- reference_priors(cell, "rstanarm", data)
  prior <- priors$coefficient
  K <- length(COLUMNS)
  n <- nrow(data)
  # hs_plus() keeps df2 in 'scale'; 'exponential' keeps 1 / rate there
  program_data <- list(n = n, K = K, J = nlevels(data$g), X = as.matrix(data[COLUMNS]), o = data$f,
                       g = as.integer(data$g), is_binary = as.integer(cell$logit),
                       y = if (cell$logit) double(n) else data$y,
                       y_binary = if (cell$logit) data$y else integer(n),
                       df1 = rep_len(prior$df, K), df2 = rep_len(prior$scale, K),
                       global_df = prior$global_df, global_scale = prior$global_scale,
                       slab_df = prior$slab_df, slab_scale = prior$slab_scale, aux_rate = 1 / priors$aux$scale)
  fit <- rstan::sampling(hs_plus_program, program_data, chains = CHAINS, cores = n_cores(),
                         warmup = reference_warmup(iter), iter = reference_warmup(iter) + iter,
                         seed = REFERENCE_SEED, refresh = 0, control = REFERENCE_CONTROL)
  draws <- as.array(fit)
  names <- c(sprintf("beta[%d]", seq_len(K)), if (!cell$logit) "sigma[1]", "sd_g")
  list(stanfit = fit,
       draws = setNames(lapply(names, function(name) draws[, , name]),
                        c(COLUMNS, if (!cell$logit) "sigma", "sd_g")))
}

STATISTICS <- c("mean", "sd", "q5", "q95")

summarize_draws <- function(draws)
  do.call(rbind, lapply(names(draws), function(name) {
    x <- as.matrix(draws[[name]])
    points <- unname(quantile(x, c(0.05, 0.95)))
    data.frame(quantity = name, mean = mean(x), sd = sd(c(x)), q5 = points[1L], q95 = points[2L],
               mcse_mean = mcse_mean(x), mcse_sd = mcse_sd(x),
               mcse_q5 = unname(mcse_quantile(x, 0.05)), mcse_q95 = unname(mcse_quantile(x, 0.95)),
               ess_bulk = ess_bulk(x), ess_tail = ess_tail(x), rhat = rhat(x))
  }))

# FALSE where a diagnostic is missing, as it is for constant draws
well_mixed <- function(summary)
  isTRUE(all(summary$rhat <= MAX_RHAT) && all(pmin(summary$ess_bulk, summary$ess_tail) >= MIN_ESS))

describe_mixing <- function(summary)
  sprintf("R-hat at most %.4f, effective sizes at least %.0f (bulk) and %.0f (tail)", max(summary$rhat),
          min(summary$ess_bulk), min(summary$ess_tail))

# Each statistic's difference from the reference in combined Monte Carlo
# standard errors, quantity x statistic.
differences <- function(summary, reference) {
  stopifnot(identical(summary$quantity, reference$quantity))
  z <- sapply(STATISTICS, function(statistic) {
    mcse <- paste0("mcse_", statistic)
    (summary[[statistic]] - reference[[statistic]]) / sqrt(summary[[mcse]]^2 + reference[[mcse]]^2)
  })
  rownames(z) <- summary$quantity
  z
}

# ---- record ----------------------------------------------------------------

record <- function(file, tarball, cells, iter) {
  installed <- as.character(packageVersion("rstanarm"))
  if (basename(tarball) != sprintf("rstanarm_%s.tar.gz", installed))
    stop("rstanarm ", installed, " is installed, and the source given is ", basename(tarball))
  provenance <- list(rstanarm = installed, rstanarm_md5 = unname(tools::md5sum(tarball)),
                     rstan = as.character(packageVersion("rstan")), R = R.version.string,
                     platform = R.version$platform, date = format(Sys.Date()))
  reference <- if (file.exists(file)) readRDS(file) else list()
  for (name in cells) {
    cell <- CELLS[[name]]
    data <- cell_data(cell)
    fit <- fit_reference(data, cell, iter)
    summary <- summarize_draws(fit$draws)
    divergent <- rstan::get_num_divergent(fit$stanfit)
    cat(sprintf("%-20s %d kept, %.0f s of processor time, %s, %d divergent\n", name, CHAINS * iter,
                sum(rstan::get_elapsed_time(fit$stanfit)), describe_mixing(summary), divergent))
    if (!well_mixed(summary) || divergent > MAX_DIVERGENT * CHAINS * iter) {
      cat("  not recorded: run it longer\n")
      next
    }
    reference[[name]] <- list(summary = summary, data = data, priors = reference_priors(cell, "rstanarm", data),
                              program = if (cell$family == "hs_plus") "benchmarks/stan/hs_plus.stan" else "rstanarm",
                              control = c(REFERENCE_CONTROL, chains = CHAINS, warmup = reference_warmup(iter),
                                          iter = iter, seed = REFERENCE_SEED),
                              divergent = divergent, provenance = provenance)
    saveRDS(reference[intersect(names(CELLS), names(reference))], file)
  }
}

# ---- run and summarize -----------------------------------------------------

# rstanarm's lists of hs, hs_plus and product_normal have no 'autoscale'
without_autoscale <- function(prior) prior[setdiff(names(prior), c("autoscale", "autoscale_given"))]

check_reference <- function(name, reference) {
  if (is.null(reference)) stop("no reference is recorded for ", name)
  cell <- CELLS[[name]]
  priors <- reference_priors(cell, "stan4bart", reference$data)
  if (isTRUE(priors$coefficient$autoscale) || isTRUE(priors$aux$autoscale) ||
      !isTRUE(all.equal(lapply(priors, without_autoscale), lapply(reference$priors, without_autoscale))))
    stop("stan4bart's priors for ", name, " are not those its reference was fit under")
  if (!isTRUE(all.equal(cell_data(cell), reference$data)))
    stop("the simulated data of ", name, " are not those its reference was fit to")
}

run_files <- function(outdir) list.files(outdir, "-[0-9]+\\.rds$", full.names = TRUE)

# A fit's differences from its reference, how many are outside the band, a
# missing one among them, and whether the fit is valid.
check_fit <- function(fit, reference) {
  z <- differences(fit$summary, reference[[fit$cell]]$summary)
  list(z = z, outside = sum(is.na(z) | abs(z) > BAND), valid = well_mixed(fit$summary))
}

print_fit <- function(fit, reference) {
  check <- check_fit(fit, reference)
  expected <- reference[[fit$cell]]$summary
  cat(sprintf("\n%s, seed %d%s: %d kept, %.0f s, %.0f steps a draw; %s%s\n", fit$cell, fit$seed,
              if (fit$is_repeat) " (the repeat)" else "", CHAINS * fit$iter, fit$seconds, fit$steps,
              describe_mixing(fit$summary), if (check$valid) "" else ": NOT VALID"))
  print(round(cbind(stan4bart = fit$summary$mean, reference = expected$mean, sd = expected$sd, check$z), 3L))
}

# The rule: whether the fits pass, and the cell whose repeat would decide it,
# or NULL. The result is FALSE while a repeat is due.
judge <- function(fits, reference) {
  checks <- lapply(fits, check_fit, reference)
  is_repeat <- vapply(fits, `[[`, NA, "is_repeat")
  outside <- vapply(checks, `[[`, 0L, "outside")
  valid <- vapply(checks, `[[`, NA, "valid")
  one_outside <- all(valid) && sum(outside[!is_repeat]) == 1L
  list(passed = all(valid) && (sum(outside) == 0L || (one_outside && any(is_repeat) && sum(outside[is_repeat]) == 0L)),
       repeat_cell = if (one_outside && !any(is_repeat)) fits[[which(outside == 1L)]]$cell,
       counts = sprintf("%d fits, %d not valid; %d of %d differences outside %g%s", length(fits), sum(!valid),
                        sum(outside), sum(lengths(lapply(checks, `[[`, "z"))), BAND,
                        if (any(is_repeat)) sprintf(", %d of them in the repeat", sum(outside[is_repeat])) else ""))
}

# Prints the verdict on the fits; TRUE for a pass.
print_verdict <- function(fits, reference) {
  verdict <- judge(fits, reference)
  cat(sprintf("\nVERDICT compare-rstanarm-shrinkage: %s (%s)\n", if (verdict$passed) "PASS" else "FAIL",
              verdict$counts))
  if (!is.null(verdict$repeat_cell)) cat("the run stopped before its repeat of ", verdict$repeat_cell, "\n", sep = "")
  verdict$passed
}

run <- function(outdir, iter, seeds, cells) {
  if (length(run_files(outdir)) > 0L) stop(outdir, " already holds runs: name a new directory")
  reference <- readRDS(REFERENCE_FILE)
  for (name in cells) check_reference(name, reference[[name]])
  cat(sprintf("priors and data agree with the references: %s\n", paste(cells, collapse = ", ")))
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  fit_cell <- function(name, seed, is_repeat = FALSE) {
    cell <- CELLS[[name]]
    seconds <- system.time(fit <- fit_stan4bart(reference[[name]]$data, cell, written_priors(cell),
                                                iter, seed))[["elapsed"]]
    result <- list(cell = name, seed = seed, is_repeat = is_repeat, iter = iter, seconds = seconds,
                   summary = summarize_draws(draws_stan4bart(fit)), steps = mean(fit$adaptation$mean_leapfrog))
    saveRDS(result, file.path(outdir, sprintf("%s-%d.rds", name, seed)))
    print_fit(result, reference)
    result
  }
  # the fits and those of the named cells, with the repeat if one is due
  extend <- function(fits, cells) {
    for (name in cells) for (seed in seeds) fits <- c(fits, list(fit_cell(name, seed)))
    name <- judge(fits, reference)$repeat_cell
    if (is.null(name)) return(fits)
    cat("\none difference is outside: ", name, " is fit once more\n", sep = "")
    c(fits, list(fit_cell(name, max(seeds) + 1L, is_repeat = TRUE)))
  }

  control <- intersect("normal", cells)
  fits <- extend(list(), control)
  if (!judge(fits, reference)$passed) {
    print_verdict(fits, reference)
    stop("the control failed, so the harness is wrong")
  }
  print_verdict(extend(fits, setdiff(cells, control)), reference)
}

# Prints each fit of a finished run against its reference and the verdict
# again; TRUE for a pass.
summarize <- function(outdir) {
  reference <- readRDS(REFERENCE_FILE)
  fits <- lapply(run_files(outdir), readRDS)
  if (length(fits) == 0L) stop("no runs in ", outdir)
  fits <- fits[order(match(vapply(fits, `[[`, "", "cell"), names(CELLS)), vapply(fits, `[[`, 0L, "seed"))]
  for (fit in fits) print_fit(fit, reference)
  print_verdict(fits, reference)
}

# ---- mixing ----------------------------------------------------------------

mixing <- function(file, seeds) {
  data <- simulate_data(1000L, c(1, 1, 0.5, 0, 0), 20L, sigma = 1, seed = 102L)
  rows <- list()
  for (family in FAMILIES) for (adapt_delta in c(0.8, 0.95)) for (seed in seeds) {
    defaults <- make_priors(family, "stan4bart", list())
    seconds <- system.time(fit <- fit_stan4bart(data, make_cell(family), defaults, 1000L, seed, adapt_delta,
                                                cores = 1L))[["elapsed"]]
    summary <- summarize_draws(draws_stan4bart(fit)[COLUMNS])
    rows[[length(rows) + 1L]] <-
      data.frame(family = family, adapt_delta = adapt_delta, seed = seed,
                 steps = mean(fit$adaptation$mean_leapfrog), min_ess = min(summary$ess_bulk),
                 max_rhat = max(summary$rhat), seconds = seconds, ess_per_second = min(summary$ess_bulk) / seconds)
  }
  rows <- do.call(rbind, rows)
  write.csv(rows, file, row.names = FALSE)
  print(aggregate(cbind(steps, min_ess, max_rhat, seconds, ess_per_second) ~ adapt_delta + family, rows, median),
        digits = 4L)
}

# ---- command line ----------------------------------------------------------

args <- commandArgs(TRUE)
mode <- if (length(args) > 0L) args[1L] else ""
arg <- function(i, default) if (length(args) >= i) args[i] else default
arg_cells <- function(i) {
  cells <- strsplit(arg(i, paste(names(CELLS), collapse = ",")), ",", fixed = TRUE)[[1L]]
  unknown <- setdiff(cells, names(CELLS))
  if (length(unknown) > 0L) stop("no cell is named ", paste(unknown, collapse = ", "))
  cells
}
arg_seeds <- function(i, default) as.integer(eval(parse(text = arg(i, default))))

usage <- paste("compare-rstanarm-shrinkage.R run <outdir> [iter [seeds [cells]]] | summarize <outdir> |",
               "mixing <out.csv> [seeds] | record <reference.rds> <rstanarm tarball> [cells [iter]]")
if (length(args) < (if (mode == "record") 3L else 2L)) stop("usage: ", usage)
passed <- switch(mode,
  run = run(args[2L], as.integer(arg(3L, "10000")), arg_seeds(4L, "1:2"), arg_cells(5L)),
  summarize = summarize(args[2L]),
  mixing = { mixing(args[2L], arg_seeds(3L, "1:4")); TRUE },
  record = { record(args[2L], args[3L], arg_cells(4L), as.integer(arg(5L, "5000"))); TRUE },
  stop("usage: ", usage))
if (!passed) quit(status = 1L)
