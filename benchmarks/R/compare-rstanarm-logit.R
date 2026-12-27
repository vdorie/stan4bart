#!/usr/bin/env Rscript
# The logit fit's parametric part against rstanarm (docs/plans/logistic-family.md,
# "Against a reference (S2, benchmarks)").
#
# offset_type = "bart" replaces the forest with the user's offset, which leaves
# a logistic mixed model with a known offset, so
#   stan4bart(y ~ bart(X1 + ... + X5) + Xfix + Xr1 + (1 + Xr1 | g) + (1 | g2),
#             offset = o, offset_type = "bart", family = binomial)
#   stan_glmer(y ~ 0 + Xfix_c + Xr1_c + (1 + Xr1_z | g) + (1 | g2) + offset(o),
#              family = binomial)
# are the same posterior under the same priors, both stated: normal(0, 2.5)
# autoscaled coefficients and decov(1, 1, 1, 1). The data are the
# binary_multilevel tier's design (n 400, g of 20 levels with an intercept and
# a slope, g2 of 10) under the logit link, o the tier's Friedman term scaled to
# sd 1.
#
# What makes the priors the same: each package is given its columns so that both
# read them alike.
#   coefficients  stan4bart takes its columns less their means, with the forest
#                 replaced as without; stan_glmer does so only with an
#                 intercept, so it is given Xfix_c and Xr1_c, less their means.
#   group terms   stan4bart's decov() reads the slope's predictor from its mean
#                 and over its sd; rstanarm's reads columns as they are, so it
#                 is given Xr1_z = (Xr1 - mean) / sd. The prior's group
#                 intercepts are then in both the groups' levels at the mean of
#                 Xr1, not at 0, and its slopes those for one sd of Xr1.
# rstanarm's draws of g's effects and covariance are taken back to the units of
# Xr1, in which stan4bart reports: with m the mean and s the sd, slope b1 / s
# and intercept b0 - b1 m / s. Xr1 runs from 0 to 2, so a reading that is not
# centered, or not scaled, is another prior and fails.
#
# Before any long fit the script checks that the two priors agree: the center
# and scale a short stan4bart fit says its decov() used against those of Xr1_z,
# rstanarm's autoscaled coefficient scales against stan4bart's, and rstanarm's
# bernoulli.stan building its covariance factor at dispersion 1, as
# stan4bart's ParametricModel::buildFactors does for a binary response. A
# mismatch stops the run.
#
# Pass rule, per stan4bart seed against the one rstanarm run, every summary:
#   |mean_s4b - mean_rstanarm| <= 4 sqrt(mcse_mean_s4b^2 + mcse_mean_rstanarm^2)
#   |sd_s4b - sd_rstanarm|     <= 4 sqrt(mcse_sd_s4b^2 + mcse_sd_rstanarm^2)
# (posterior's mcse_mean and mcse_sd). Summaries: each coefficient, each group
# standard deviation, g's correlation and each factor's intercepts' mean; lp__
# is left out, its constants differing.
#
# Usage:
#   Rscript benchmarks/R/compare-rstanarm-logit.R run <outdir> [iter [seeds]]
#   Rscript benchmarks/R/compare-rstanarm-logit.R summarize <outdir>
#   Rscript benchmarks/R/compare-rstanarm-logit.R smoke
# run fits rstanarm once (4 chains) and stan4bart at each seed (4 chains),
# warmup 1000 and iter kept draws per chain (default 10000), seeds an R
# expression (default 1:4), writing <outdir>/rstanarm.rds and
# <outdir>/stan4bart-<seed>.rds, then prints the verdict. Cores: at most
# STAN4BART_BENCH_CORES (default 2) chains run at once in either package.

suppressMessages({
  library(stan4bart)
  library(posterior)
})

K_BAND <- 4
WARMUP <- 1000L

friedman_f <- function(X)
  10 * sin(pi * X[, 1] * X[, 2]) + 20 * (X[, 3] - 0.5)^2 + 10 * X[, 4] + 5 * X[, 5]

# The tier's design (record-posterior-baselines.R, binary_multilevel): its data
# seed, its five forest columns, Xfix and Xr1 on [-1, 1], g of 20 levels and g2
# of 10. The coefficients and effects are on the logit scale. Xr1 is moved by 1
# after y is drawn, so that 0 is not its mean.
simulate_data <- function(seed = 20260719L, n = 400L) {
  set.seed(seed)
  X <- matrix(runif(n * 5), n, 5, dimnames = list(NULL, paste0("X", 1:5)))
  Xfix <- runif(n, -1, 1)
  Xr1 <- runif(n, -1, 1)
  g <- factor(sample.int(20L, n, replace = TRUE))
  g2 <- factor(sample.int(10L, n, replace = TRUE))
  Xfix <- Xfix - mean(Xfix)
  Xr1 <- Xr1 - mean(Xr1)
  o <- friedman_f(X)
  o <- (o - mean(o)) / sd(o)
  sds <- c(0.8, 0.5)
  Sigma <- diag(sds) %*% matrix(c(1, 0.4, 0.4, 1), 2L) %*% diag(sds)
  b <- matrix(rnorm(20L * 2L), 20L) %*% chol(Sigma)
  b2 <- rnorm(10L, 0, 0.6)
  eta <- o + 0.75 * Xfix - 0.5 * Xr1 + b[g, 1L] + Xr1 * b[g, 2L] + b2[g2]
  data.frame(X, Xfix = Xfix, Xr1 = Xr1 + 1, g = g, g2 = g2, o = o, y = rbinom(n, 1L, plogis(eta)))
}

# How stan4bart's decov() reads Xr1 in (1 + Xr1 | g).
slope_units <- function(data) c(center = mean(data$Xr1), scale = sd(data$Xr1))

# rstanarm's columns: see the head.
rstanarm_data <- function(data) {
  units <- slope_units(data)
  data$Xfix_c <- data$Xfix - mean(data$Xfix)
  data$Xr1_c <- data$Xr1 - mean(data$Xr1)
  data$Xr1_z <- (data$Xr1 - units[["center"]]) / units[["scale"]]
  data
}

n_cores <- function() {
  cores <- suppressWarnings(as.integer(Sys.getenv("STAN4BART_BENCH_CORES", "2")))
  if (is.na(cores) || cores < 1L) 2L else cores
}

# Stops unless stan4bart's decov() reads Xr1 as rstanarm_data() gives it, rstanarm's
# bernoulli model builds its covariance factor at dispersion 1 and its autoscaled
# coefficient scales are stan4bart's.
check_priors <- function(data, rstanarm_fit = NULL) {
  stan_file <- system.file("stan", "bernoulli.stan", package = "rstanarm")
  if (!nzchar(stan_file)) stop("rstanarm's bernoulli.stan was not found")
  code <- paste(readLines(stan_file, warn = FALSE), collapse = "\n")
  needed <- c("theta_L = scale .* tau;", "make_theta_L(len_theta_L, p, 1.0, tau, scale, zeta, rho, z_T)")
  found <- vapply(needed, grepl, NA, x = code, fixed = TRUE)
  if (!all(found))
    stop("rstanarm's bernoulli.stan does not build theta_L at dispersion 1 as stan4bart does: missing ",
         paste(sQuote(needed[!found]), collapse = ", "))
  used <- suppressWarnings(fit_stan4bart(data, iter = 1L, seed = 1L, warmup = 1L))$prior_covariance
  used <- c(center = used$predictor_center[[1L]][["Xr1"]], scale = used$predictor_scale[[1L]][["Xr1"]])
  if (!isTRUE(all.equal(used, slope_units(data))))
    stop("stan4bart's decov() reads Xr1 from ", format(used[["center"]]), " and over ", format(used[["scale"]]),
         ", not from its mean and over its sd, as rstanarm is given it")
  cat(sprintf("prior check: stan4bart's decov() reads Xr1 from %.6g and over %.6g, as rstanarm is given it\n",
              used[["center"]], used[["scale"]]))
  x <- as.matrix(data[c("Xfix", "Xr1")])
  ours <- c(stan4bart:::coef_prior_scale(rep(2.5, 2L), TRUE, NULL, x, FALSE))
  cat(sprintf("prior check: bernoulli.stan builds theta_L at dispersion 1; stan4bart's coefficient scales %s\n",
              paste(sprintf("%.6g", ours), collapse = ", ")))
  if (!is.null(rstanarm_fit)) {
    theirs <- rstanarm::prior_summary(rstanarm_fit)$prior$adjusted_scale
    if (is.null(theirs) || length(theirs) != 2L || any(abs(theirs / ours - 1) > 1e-10))
      stop("rstanarm's adjusted coefficient scales (", paste(format(theirs), collapse = ", "),
           ") are not stan4bart's (", paste(format(ours), collapse = ", "), ")")
    cat(sprintf("prior check: rstanarm's adjusted scales %s agree\n",
                paste(sprintf("%.6g", theirs), collapse = ", ")))
  }
  invisible(ours)
}

fit_rstanarm <- function(data, iter, seed) {
  rstanarm::stan_glmer(y ~ 0 + Xfix_c + Xr1_c + (1 + Xr1_z | g) + (1 | g2) + offset(o), data = rstanarm_data(data),
                       family = binomial(), prior = rstanarm::normal(0, 2.5, autoscale = TRUE),
                       prior_covariance = rstanarm::decov(1, 1, 1, 1), QR = FALSE,
                       chains = 4L, cores = n_cores(), iter = WARMUP + iter, warmup = WARMUP, seed = seed,
                       refresh = 0)
}

fit_stan4bart <- function(data, iter, seed, warmup = WARMUP) {
  stan4bart(y ~ bart(X1 + X2 + X3 + X4 + X5) + Xfix + Xr1 + (1 + Xr1 | g) + (1 | g2), data,
            family = binomial, offset = o, offset_type = "bart",
            prior = normal(0, 2.5, autoscale = TRUE), prior_covariance = decov(1, 1, 1, 1),
            chains = 4L, cores = n_cores(), warmup = warmup, iter = warmup + iter, seed = seed,
            verbose = -1L, bart_args = list(n.trees = 10L))
}

# Each summary's draws as an iterations x chains matrix. rstanarm's effects of g,
# b0 and b1 for Xr1_z, are taken back to Xr1: b1 / s and b0 - b1 m / s.
draws_rstanarm <- function(fit, units) {
  a <- as.array(fit)
  par <- dimnames(a)[[3L]]
  get <- function(name) a[, , name]
  s <- units[["scale"]]
  m_s <- units[["center"]] / s
  v00 <- get("Sigma[g:(Intercept),(Intercept)]")
  v01 <- get("Sigma[g:Xr1_z,(Intercept)]")
  v11 <- get("Sigma[g:Xr1_z,Xr1_z]")
  sd_g1 <- sqrt(v00 - 2 * m_s * v01 + m_s^2 * v11)
  sd_g2 <- sqrt(v11) / s
  effects_mean <- function(column, factor) {
    cols <- grep(sprintf("b[%s %s:", column, factor), par, value = TRUE, fixed = TRUE)
    apply(a[, , cols, drop = FALSE], c(1L, 2L), mean)
  }
  list(fixef_Xfix = get("Xfix_c"), fixef_Xr1 = get("Xr1_c"),
       sd_g_intercept = sd_g1, sd_g_Xr1 = sd_g2,
       sd_g2_intercept = sqrt(get("Sigma[g2:(Intercept),(Intercept)]")),
       corr_g = (v01 - m_s * v11) / s / (sd_g1 * sd_g2),
       mean_g_intercept = effects_mean("(Intercept)", "g") - m_s * effects_mean("Xr1_z", "g"),
       mean_g2_intercept = effects_mean("(Intercept)", "g2"))
}

draws_stan4bart <- function(fit) {
  fixef <- extract(fit, "fixef", combine_chains = FALSE)
  Sigma <- extract(fit, "Sigma", combine_chains = FALSE)
  ranef <- extract(fit, "ranef", combine_chains = FALSE)
  sd_g1 <- sqrt(Sigma$g[1L, 1L, , ])
  sd_g2 <- sqrt(Sigma$g[2L, 2L, , ])
  list(fixef_Xfix = fixef["Xfix", , ], fixef_Xr1 = fixef["Xr1", , ],
       sd_g_intercept = sd_g1, sd_g_Xr1 = sd_g2,
       sd_g2_intercept = sqrt(Sigma$g2[1L, 1L, , ]),
       corr_g = Sigma$g[1L, 2L, , ] / (sd_g1 * sd_g2),
       mean_g_intercept = apply(ranef$g[1L, , , , drop = FALSE], c(3L, 4L), mean),
       mean_g2_intercept = apply(ranef$g2[1L, , , , drop = FALSE], c(3L, 4L), mean))
}

summarize_draws <- function(draws)
  do.call(rbind, lapply(names(draws), function(name) {
    x <- as.matrix(draws[[name]])
    data.frame(summary = name, mean = mean(x), sd = sd(c(x)), mcse_mean = mcse_mean(x), mcse_sd = mcse_sd(x),
               ess_bulk = ess_bulk(x), rhat = rhat(x), stringsAsFactors = FALSE)
  }))

compare <- function(reference, run) {
  m <- merge(reference, run, by = "summary", suffixes = c("_ref", "_s4b"))
  m$z_mean <- (m$mean_s4b - m$mean_ref) / sqrt(m$mcse_mean_s4b^2 + m$mcse_mean_ref^2)
  m$z_sd <- (m$sd_s4b - m$sd_ref) / sqrt(m$mcse_sd_s4b^2 + m$mcse_sd_ref^2)
  m$pass <- abs(m$z_mean) <= K_BAND & abs(m$z_sd) <= K_BAND
  m
}

summarize_dir <- function(outdir) {
  ref <- readRDS(file.path(outdir, "rstanarm.rds"))
  files <- list.files(outdir, "^stan4bart-[0-9]+\\.rds$", full.names = TRUE)
  if (!length(files)) stop("no stan4bart runs in ", outdir)
  cat(sprintf("rstanarm %s, %d chains of %d kept; seconds %.1f\n", ref$version, ref$chains, ref$iter, ref$seconds))
  print(ref$summary[c("summary", "mean", "sd", "mcse_mean", "mcse_sd", "ess_bulk", "rhat")], row.names = FALSE)
  ok <- TRUE
  for (f in files) {
    run <- readRDS(f)
    m <- compare(ref$summary, run$summary)
    cat(sprintf("\nstan4bart seed %d (%s), %d chains of %d kept; seconds %.1f\n", run$seed, run$library,
                run$chains, run$iter, run$seconds))
    print(data.frame(summary = m$summary, mean_ref = m$mean_ref, mean_s4b = m$mean_s4b, z_mean = round(m$z_mean, 2),
                     sd_ref = m$sd_ref, sd_s4b = m$sd_s4b, z_sd = round(m$z_sd, 2), ess_s4b = round(m$ess_bulk_s4b),
                     pass = m$pass), row.names = FALSE)
    cat(sprintf("  seed %d: %d/%d summaries within %g; worst |z| mean %.2f, sd %.2f\n", run$seed, sum(m$pass),
                nrow(m), K_BAND, max(abs(m$z_mean)), max(abs(m$z_sd))))
    ok <- ok && all(m$pass)
  }
  cat(sprintf("VERDICT compare-rstanarm-logit: %s (%d stan4bart seeds against rstanarm, |z| <= %g on every mean and sd)\n",
              if (ok) "PASS" else "FAIL", length(files), K_BAND))
  invisible(ok)
}

run_all <- function(outdir, iter = 10000L, seeds = 1:4) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  data <- simulate_data()
  check_priors(data)
  started <- proc.time()[["elapsed"]]
  ref_fit <- fit_rstanarm(data, iter, seed = 20261217L)
  seconds <- proc.time()[["elapsed"]] - started
  check_priors(data, ref_fit)
  saveRDS(list(summary = summarize_draws(draws_rstanarm(ref_fit, slope_units(data))), chains = 4L, iter = iter,
               seconds = seconds, version = as.character(utils::packageVersion("rstanarm"))),
          file.path(outdir, "rstanarm.rds"))
  rm(ref_fit)
  for (seed in seeds) {
    started <- proc.time()[["elapsed"]]
    fit <- fit_stan4bart(data, iter, seed)
    seconds <- proc.time()[["elapsed"]] - started
    if (!identical(fit$family$link, "logit")) stop("the stan4bart fit is not a logit fit")
    saveRDS(list(summary = summarize_draws(draws_stan4bart(fit)), seed = seed, chains = 4L, iter = iter,
                 seconds = seconds, library = basename(dirname(find.package("stan4bart")))),
            file.path(outdir, sprintf("stan4bart-%d.rds", seed)))
    cat(sprintf("stan4bart seed %d: %.1f s\n", seed, seconds))
  }
  summarize_dir(outdir)
}

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1L] else ""
  if (mode == "run") {
    if (length(args) < 2L) stop("run needs <outdir>")
    iter <- if (length(args) >= 3L) as.integer(args[3L]) else 10000L
    seeds <- if (length(args) >= 4L) as.integer(eval(parse(text = args[4L]))) else 1:4
    ok <- run_all(args[2L], iter, seeds)
    if (!ok) quit(status = 1L)
  } else if (mode == "summarize") {
    if (!summarize_dir(args[2L])) quit(status = 1L)
  } else if (mode == "smoke") {
    # a few hundred draws to show the harness runs; its verdict means nothing
    WARMUP <- 150L
    run_all(file.path(tempdir(), "rstanarm-smoke"), iter = 200L, seeds = 1L)
  } else {
    stop("usage: compare-rstanarm-logit.R run <outdir> [iter [seeds]] | summarize <outdir> | smoke")
  }
}
