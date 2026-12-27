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
# The rstanarm side is recorded once, in benchmarks/baselines/logit-reference.rds:
# its summaries, the data and priors it was fit to, its sampler's settings and
# the versions. It is recorded only if rstanarm's bernoulli.stan builds its
# covariance factor at dispersion 1, as stan4bart's ParametricModel::buildFactors
# does for a binary response, every R-hat is at most 1.01, every bulk effective
# size at least 1000, and at most 0.1% of its transitions diverged.
#
# Before any long fit the script checks that the script's priors and simulated
# data are the recorded ones, that the center and scale a short stan4bart fit
# says its decov() used are those of the recorded Xr1_z, and that stan4bart's
# autoscaled coefficient scales are those rstanarm used. A mismatch stops the
# run. The check alone is the mode 'priors': it takes seconds.
#
# Pass rule, per stan4bart seed against the recorded summaries, every summary:
#   |mean_s4b - mean_rstanarm| <= 4 sqrt(mcse_mean_s4b^2 + mcse_mean_rstanarm^2)
#   |sd_s4b - sd_rstanarm|     <= 4 sqrt(mcse_sd_s4b^2 + mcse_sd_rstanarm^2)
#   its R-hat at most 1.01 and its bulk effective size at least 1000
# (posterior's mcse_mean, mcse_sd, rhat and ess_bulk). Summaries: each
# coefficient, each group standard deviation, g's correlation and each factor's
# intercepts' mean; lp__ is left out, its constants differing.
# That is 64 differences over four seeds. For a correct build, one or more is
# outside the band by chance for under 1% of sets of draws. The seeds are
# fixed, so the draws, and with them the verdict, change only when the code, the
# compiler or the platform does.
#
# Usage:
#   Rscript benchmarks/R/compare-rstanarm-logit.R run <outdir> [iter [seeds]]
#   Rscript benchmarks/R/compare-rstanarm-logit.R summarize <outdir>
#   Rscript benchmarks/R/compare-rstanarm-logit.R priors
#   Rscript benchmarks/R/compare-rstanarm-logit.R smoke
#   Rscript benchmarks/R/compare-rstanarm-logit.R record <reference.rds> <rstanarm tarball> [iter]
# run fits stan4bart at each seed (4 chains, warmup 1000, iter kept draws a
# chain, default 10000; seeds an R expression, default 1:4), writes
# <outdir>/stan4bart-<seed>.rds and prints the verdict. outdir may not hold runs
# already, so that a verdict is on one build. summarize prints a finished run
# again. record makes the reference again (iter kept draws a chain, default
# 160000); the tarball is the CRAN source of the installed rstanarm, whose
# checksum is kept. Only record needs rstanarm and rstan, and only priors does
# without posterior. At most STAN4BART_BENCH_CORES (default 2) chains run at once.

suppressMessages(library(stan4bart))

K_BAND <- 4
MAX_RHAT <- 1.01
MIN_ESS <- 1000
MAX_DIVERGENT <- 0.001
CHAINS <- 4L
WARMUP <- 1000L
REFERENCE_SEED <- 20261217L

# Both packages' priors: the arguments of normal() and decov().
PRIORS <- list(coefficient = list(location = 0, scale = 2.5, autoscale = TRUE),
               covariance = list(regularization = 1, concentration = 1, shape = 1, scale = 1))

SCRIPT <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
REFERENCE_FILE <- file.path(dirname(dirname(SCRIPT)), "baselines", "logit-reference.rds")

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

# Stops unless rstanarm's bernoulli model builds its covariance factor at
# dispersion 1.
check_rstanarm_program <- function() {
  stan_file <- system.file("stan", "bernoulli.stan", package = "rstanarm")
  if (!nzchar(stan_file)) stop("rstanarm's bernoulli.stan was not found")
  code <- paste(readLines(stan_file, warn = FALSE), collapse = "\n")
  needed <- c("theta_L = scale .* tau;", "make_theta_L(len_theta_L, p, 1.0, tau, scale, zeta, rho, z_T)")
  found <- vapply(needed, grepl, NA, x = code, fixed = TRUE)
  if (!all(found))
    stop("rstanarm's bernoulli.stan does not build theta_L at dispersion 1 as stan4bart does: missing ",
         paste(sQuote(needed[!found]), collapse = ", "))
}

# Stops unless the script's priors and data are those of the reference, and
# stan4bart reads the columns as rstanarm was given them.
check_priors <- function(reference) {
  if (!identical(PRIORS, reference$priors)) stop("the script's priors are not those its reference was fit under")
  if (!isTRUE(all.equal(simulate_data(), reference$data)))
    stop("the simulated data are not those the reference was fit to")
  used <- suppressWarnings(fit_stan4bart(reference$data, iter = 1L, seed = 1L, warmup = 1L))$prior_covariance
  used <- c(center = used$predictor_center[[1L]][["Xr1"]], scale = used$predictor_scale[[1L]][["Xr1"]])
  if (!isTRUE(all.equal(used, reference$units)))
    stop("stan4bart's decov() reads Xr1 from ", format(used[["center"]]), " and over ", format(used[["scale"]]),
         ", and rstanarm was given it from ", format(reference$units[["center"]]), " and over ",
         format(reference$units[["scale"]]))
  cat(sprintf("prior check: stan4bart's decov() reads Xr1 from %.6g and over %.6g, as rstanarm was given it\n",
              used[["center"]], used[["scale"]]))
  x <- as.matrix(reference$data[c("Xfix", "Xr1")])
  ours <- c(stan4bart:::coef_prior_scale(rep(PRIORS$coefficient$scale, 2L), TRUE, NULL, x, FALSE))
  if (!isTRUE(all.equal(ours, reference$coefficient_scales)))
    stop("stan4bart's coefficient scales (", paste(format(ours), collapse = ", "), ") are not rstanarm's (",
         paste(format(reference$coefficient_scales), collapse = ", "), ")")
  cat(sprintf("prior check: the coefficient scales %s are rstanarm's\n",
              paste(sprintf("%.6g", ours), collapse = ", ")))
}

fit_rstanarm <- function(data, iter, seed) {
  rstanarm::stan_glmer(y ~ 0 + Xfix_c + Xr1_c + (1 + Xr1_z | g) + (1 | g2) + offset(o), data = rstanarm_data(data),
                       family = binomial(), prior = do.call(rstanarm::normal, PRIORS$coefficient),
                       prior_covariance = do.call(rstanarm::decov, PRIORS$covariance), QR = FALSE,
                       chains = CHAINS, cores = n_cores(), iter = WARMUP + iter, warmup = WARMUP, seed = seed,
                       refresh = 0)
}

fit_stan4bart <- function(data, iter, seed, warmup = WARMUP) {
  stan4bart(y ~ bart(X1 + X2 + X3 + X4 + X5) + Xfix + Xr1 + (1 + Xr1 | g) + (1 | g2), data,
            family = binomial, offset = o, offset_type = "bart",
            prior = do.call(stan4bart:::normal, PRIORS$coefficient),
            prior_covariance = do.call(stan4bart:::decov, PRIORS$covariance),
            chains = CHAINS, cores = n_cores(), warmup = warmup, iter = warmup + iter, seed = seed,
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
    data.frame(summary = name, mean = mean(x), sd = sd(c(x)), mcse_mean = posterior::mcse_mean(x),
               mcse_sd = posterior::mcse_sd(x),
               ess_bulk = posterior::ess_bulk(x), rhat = posterior::rhat(x), stringsAsFactors = FALSE)
  }))

# FALSE where a diagnostic is missing, as it is for constant draws
well_mixed <- function(summary) !is.na(summary$rhat) & summary$rhat <= MAX_RHAT &
  !is.na(summary$ess_bulk) & summary$ess_bulk >= MIN_ESS

compare <- function(reference, run) {
  stopifnot(identical(reference$summary, run$summary))
  z <- function(stat) {
    mcse <- paste0("mcse_", stat)
    (run[[stat]] - reference[[stat]]) / sqrt(run[[mcse]]^2 + reference[[mcse]]^2)
  }
  m <- data.frame(summary = reference$summary, mean_ref = reference$mean, mean_s4b = run$mean, z_mean = z("mean"),
                  sd_ref = reference$sd, sd_s4b = run$sd, z_sd = z("sd"), ess_s4b = run$ess_bulk,
                  rhat_s4b = run$rhat)
  largest <- pmax(abs(m$z_mean), abs(m$z_sd))
  m$pass <- !is.na(largest) & largest <= K_BAND & well_mixed(run)
  m
}

run_files <- function(outdir) list.files(outdir, "^stan4bart-[0-9]+\\.rds$", full.names = TRUE)

# Prints a run's fits against the reference and the verdict; TRUE for a pass.
summarize_dir <- function(outdir) {
  reference <- readRDS(REFERENCE_FILE)
  files <- run_files(outdir)
  if (length(files) == 0L) stop("no stan4bart runs in ", outdir)
  cat(sprintf("\nreference: rstanarm %s, %d chains of %d kept, seed %d, recorded %s\n", reference$provenance$rstanarm,
              reference$control$chains, reference$control$iter, reference$control$seed, reference$provenance$date))
  print(reference$summary, row.names = FALSE)
  ok <- TRUE
  for (f in files) {
    run <- readRDS(f)
    m <- compare(reference$summary, run$summary)
    cat(sprintf("\nstan4bart seed %d, %d chains of %d kept; seconds %.1f\n", run$seed, CHAINS, run$iter, run$seconds))
    print(transform(m, z_mean = round(z_mean, 2), z_sd = round(z_sd, 2), ess_s4b = round(ess_s4b),
                    rhat_s4b = round(rhat_s4b, 4)), row.names = FALSE)
    cat(sprintf("  seed %d: %d/%d summaries within %g; worst |z| mean %.2f, sd %.2f\n", run$seed, sum(m$pass),
                nrow(m), K_BAND, max(abs(m$z_mean)), max(abs(m$z_sd))))
    ok <- ok && all(m$pass)
  }
  cat(sprintf(paste0("VERDICT compare-rstanarm-logit: %s (%d stan4bart seeds against rstanarm, |z| <= %g on ",
                     "every mean and sd)\n"),
              if (ok) "PASS" else "FAIL", length(files), K_BAND))
  ok
}

run_all <- function(outdir, iter = 10000L, seeds = 1:4) {
  if (length(run_files(outdir)) > 0L) stop(outdir, " already holds runs: name a new directory")
  reference <- readRDS(REFERENCE_FILE)
  check_priors(reference)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  for (seed in seeds) {
    seconds <- system.time(fit <- fit_stan4bart(reference$data, iter, seed))[["elapsed"]]
    if (!identical(fit$family$link, "logit")) stop("the stan4bart fit is not a logit fit")
    saveRDS(list(summary = summarize_draws(draws_stan4bart(fit)), seed = seed, iter = iter, seconds = seconds),
            file.path(outdir, sprintf("stan4bart-%d.rds", seed)))
  }
  summarize_dir(outdir)
}

record <- function(file, tarball, iter = 160000L) {
  installed <- as.character(packageVersion("rstanarm"))
  if (basename(tarball) != sprintf("rstanarm_%s.tar.gz", installed))
    stop("rstanarm ", installed, " is installed, and the source given is ", basename(tarball))
  check_rstanarm_program()
  data <- simulate_data()
  units <- slope_units(data)
  fit <- fit_rstanarm(data, iter, REFERENCE_SEED)
  summary <- summarize_draws(draws_rstanarm(fit, units))
  divergent <- rstan::get_num_divergent(fit$stanfit)
  print(summary, row.names = FALSE)
  cat(sprintf("%d kept, %d divergent, %.0f s of processor time\n", CHAINS * iter, divergent,
              sum(rstan::get_elapsed_time(fit$stanfit))))
  if (!all(well_mixed(summary)) || divergent > MAX_DIVERGENT * CHAINS * iter) stop("not recorded: run it longer")
  saveRDS(list(summary = summary, data = data, priors = PRIORS, units = units,
               coefficient_scales = as.double(rstanarm::prior_summary(fit)$prior$adjusted_scale),
               control = list(chains = CHAINS, warmup = WARMUP, iter = iter, seed = REFERENCE_SEED),
               divergent = divergent,
               provenance = list(rstanarm = installed, rstanarm_md5 = unname(tools::md5sum(tarball)),
                                 rstan = as.character(packageVersion("rstan")),
                                 posterior = as.character(packageVersion("posterior")), R = R.version.string,
                                 platform = R.version$platform, date = format(Sys.Date()))), file)
}

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1L] else ""
  if (mode == "run") {
    if (length(args) < 2L) stop("run needs <outdir>")
    iter <- if (length(args) >= 3L) as.integer(args[3L]) else 10000L
    seeds <- if (length(args) >= 4L) as.integer(eval(parse(text = args[4L]))) else 1:4
    if (!run_all(args[2L], iter, seeds)) quit(status = 1L)
  } else if (mode == "summarize") {
    if (length(args) < 2L) stop("summarize needs <outdir>")
    if (!summarize_dir(args[2L])) quit(status = 1L)
  } else if (mode == "priors") {
    check_priors(readRDS(REFERENCE_FILE))
  } else if (mode == "record") {
    if (length(args) < 3L) stop("record needs <reference.rds> <rstanarm tarball>")
    do.call(record, c(list(args[2L], args[3L]), if (length(args) >= 4L) list(as.integer(args[4L]))))
  } else if (mode == "smoke") {
    # a few hundred draws to show the harness runs; its verdict means nothing
    WARMUP <- 150L
    invisible(run_all(file.path(tempdir(), "logit-smoke"), iter = 200L, seeds = 1L))
  } else {
    stop("usage: compare-rstanarm-logit.R run <outdir> [iter [seeds]] | summarize <outdir> | priors | smoke | ",
         "record <reference.rds> <rstanarm tarball> [iter]")
  }
}
