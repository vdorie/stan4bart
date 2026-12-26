#!/usr/bin/env Rscript
# The logit fit against its omega-conditioned reference
# (docs/plans/logistic-family.md, call C10, alternative (b)).
#
# The production logit fit (route a) draws the parametric part from the
# Bernoulli-logit likelihood with the forest's Polya-Gamma precisions omega
# integrated out. The reference (route b, option stan4bart.logit_reference,
# for tests only) draws it conditioned on omega, as the Gaussian likelihood at
# sd 1 with weights omega on the response (y - 1/2) / omega (these fits have
# no weights of their own): plain Gibbs on the joint of the forest, the parametric part and omega (Polson, Scott and
# Windle 2013, Theorem 1), but for the collapsed rescaling move, which
# integrates omega out and is completed by the augmentation draw that follows
# it. Both have the same posterior; long runs of each on the same data are
# compared.
#
# Data and model: the binary_multilevel_logit tier of
# record-posterior-baselines.R (n 400, (1 + Xr1 | g) with 20 levels, (1 | g2)
# with 10, 50 trees, the default priors), each seed a fit of CHAINS chains,
# WARMUP warmup and KEPT kept draws.
#
# Quantities (64): the fixed effect, each group sd (3) and the g
# correlation, each random effect (50), the intercepts' mean in g and in g2,
# log k, the mean expected value over the rows and the expected value at rows
# 1 to 5. lp__ is left out: the two routes' targets differ in their terms.
#
# Rule, fixed before any run: for each quantity, the two arms' posterior
# means differ by at most 4 sqrt(mcse_mean_a^2 + mcse_mean_b^2) and their
# posterior sds by at most 4 sqrt(mcse_sd_a^2 + mcse_sd_b^2) (the posterior
# package's mcse_mean and mcse_sd over all of an arm's chains). PASS when every
# one of the 128 holds, FAIL otherwise; with accurate MCSEs and no difference
# a false fail has probability about 128 x 6.3e-5 = 0.8 percent. Route a on
# the shipped build against route b is the gate; route a built with SBC mutant
# (i) (dbarts' augmentation draw skipped on every other sweep) against the
# same route b answers whether the comparison catches it. Route b is run on
# the shipped build only: with the augmentation draw skipped, the collapsed
# rescaling move that precedes it is left uncompleted, so the mutant breaks
# route b too.
#
# Size: KEPT 20000 at four seeds per arm. Mutant (i) shifts the expected value
# at two nearly independent rows by about 0.02 posterior sd each, an expected
# |z| of 4.5 to 5.2 at 20000 kept draws, so one run catches it 90 to 98 times
# in 100; at 10000 kept draws 4 to 6 times in 10.
#
# Usage:
#   Rscript benchmarks/R/logit-reference.R run <a|b> <seeds> <out.rds>
#   Rscript benchmarks/R/logit-reference.R compare <arm1.rds> <arm2.rds> [label]
#   Rscript benchmarks/R/logit-reference.R smoke
# <seeds> is an R expression (1:8). run appends each seed's chains to
# <out.rds>. CHAINS (8), WARMUP (1000) and KEPT (20000) come from the
# environment; STAN4BART_BENCH_CORES caps the fit's threads (default 2).

suppressMessages(library(stan4bart))

.here <- sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1L])
.rpb <- if (is.na(.here)) "" else file.path(dirname(.here), "record-posterior-baselines.R")
if (!file.exists(.rpb)) .rpb <- "benchmarks/R/record-posterior-baselines.R"
source(.rpb, local = FALSE)   # TIERS, build_tier_data, fit_tier

K_RULE <- 4
EV_ROWS <- 1:5

env_int <- function(name, default) {
  value <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(value) || value < 1L) stop(name, " must be a positive whole number")
  value
}

# iterations x chains x quantities
fit_quantities <- function(fit) {
  fixef <- extract(fit, "fixef", combine_chains = FALSE)
  n_iter <- dim(fixef)[2L]; n_chains <- dim(fixef)[3L]
  out <- list()
  for (p in dimnames(fixef)$predictor) out[[paste0("fixef ", p)]] <- fixef[p, , ]
  Sigma <- extract(fit, "Sigma", combine_chains = FALSE)
  for (g in names(Sigma)) {
    arr <- Sigma[[g]]; nms <- dimnames(arr)[[1L]]
    for (i in seq_along(nms)) out[[sprintf("sd %s:%s", g, nms[i])]] <- sqrt(arr[i, i, , ])
    if (length(nms) == 2L)
      out[[sprintf("corr %s", g)]] <- arr[1L, 2L, , ] / sqrt(arr[1L, 1L, , ] * arr[2L, 2L, , ])
  }
  ranef <- extract(fit, "ranef", combine_chains = FALSE)
  for (g in names(ranef)) {
    arr <- ranef[[g]]
    for (p in dimnames(arr)$predictor) for (l in dimnames(arr)$group)
      out[[sprintf("b %s:%s:%s", g, p, l)]] <- arr[p, l, , ]
    out[[sprintf("intercepts' mean %s", g)]] <- apply(arr["(Intercept)", , , , drop = FALSE], c(3L, 4L), mean)
  }
  out[["log k"]] <- log(extract(fit, "k", combine_chains = FALSE))
  ev <- extract(fit, "ev", combine_chains = FALSE)
  out[["mean ev"]] <- apply(ev, c(2L, 3L), mean)
  for (r in EV_ROWS) out[[sprintf("ev row %d", r)]] <- ev[r, , ]
  arr <- array(NA_real_, c(n_iter, n_chains, length(out)), list(NULL, NULL, names(out)))
  for (q in names(out)) arr[, , q] <- matrix(out[[q]], n_iter, n_chains)
  arr
}

run_arm <- function(arm, seeds, outfile) {
  arm <- match.arg(arm, c("a", "b"))
  tier_data <- build_tier_data(TIERS$binary_multilevel_logit)
  control <- CONTROL
  control$chains <- env_int("CHAINS", 8L)
  control$warmup <- env_int("WARMUP", 1000L)
  control$iter <- control$warmup + env_int("KEPT", 20000L)
  if (!nzchar(Sys.getenv("STAN4BART_BENCH_CORES"))) Sys.setenv(STAN4BART_BENCH_CORES = "2")
  options(stan4bart.logit_reference = identical(arm, "b"))
  record <- if (file.exists(outfile)) readRDS(outfile) else
    list(arm = arm, library = basename(dirname(find.package("stan4bart"))),
         dbarts_library = basename(dirname(find.package("dbarts"))), seeds = integer(), draws = NULL,
         wall = numeric())
  if (!identical(record$arm, arm)) stop(outfile, " holds arm ", record$arm, ", not ", arm)
  for (seed in seeds) {
    started <- proc.time()[["elapsed"]]
    fit <- fit_tier(tier_data, control, seed)
    wall <- proc.time()[["elapsed"]] - started
    if (!identical(fit$family$link, "logit")) stop("the fit's link is ", fit$family$link)
    q <- fit_quantities(fit)
    rm(fit); invisible(gc())
    record$draws <- if (is.null(record$draws)) q else {
      combined <- array(NA_real_, c(dim(q)[1L], dim(record$draws)[2L] + dim(q)[2L], dim(q)[3L]),
                        list(NULL, NULL, dimnames(q)[[3L]]))
      combined[, seq_len(dim(record$draws)[2L]), ] <- record$draws
      combined[, dim(record$draws)[2L] + seq_len(dim(q)[2L]), ] <- q
      combined
    }
    record$seeds <- c(record$seeds, seed)
    record$wall <- c(record$wall, wall)
    saveRDS(record, outfile)
    rhat <- apply(q, 3L, posterior::rhat)
    cat(sprintf("arm %s (%s, dbarts %s) seed %d: %d chains x %d kept, largest R-hat %.4f (%s), %.0f s\n", arm,
                record$library, record$dbarts_library, seed, dim(q)[2L], dim(q)[1L], max(rhat),
                names(rhat)[which.max(rhat)], wall))
  }
}

arm_summary <- function(draws) {
  t(vapply(dimnames(draws)[[3L]], function(q) {
    x <- draws[, , q]
    c(mean = mean(x), sd = sd(c(x)), mcse_mean = posterior::mcse_mean(x), mcse_sd = posterior::mcse_sd(x),
      ess = posterior::ess_bulk(x), rhat = posterior::rhat(x))
  }, numeric(6L)))
}

compare_arms <- function(file1, file2, label = NULL) {
  r1 <- readRDS(file1); r2 <- readRDS(file2)
  s1 <- arm_summary(r1$draws); s2 <- arm_summary(r2$draws)
  if (!identical(rownames(s1), rownames(s2))) stop("the two files hold different quantities")
  z_mean <- (s1[, "mean"] - s2[, "mean"]) / sqrt(s1[, "mcse_mean"]^2 + s2[, "mcse_mean"]^2)
  z_sd <- (s1[, "sd"] - s2[, "sd"]) / sqrt(s1[, "mcse_sd"]^2 + s2[, "mcse_sd"]^2)
  if (is.null(label)) label <- sprintf("%s %s vs %s %s", r1$arm, r1$dbarts_library, r2$arm, r2$dbarts_library)
  cat(sprintf("=== %s: arm %s, %d chains x %d (seeds %s); arm %s, %d chains x %d (seeds %s)\n", label,
              r1$arm, dim(r1$draws)[2L], dim(r1$draws)[1L], paste(range(r1$seeds), collapse = " to "),
              r2$arm, dim(r2$draws)[2L], dim(r2$draws)[1L], paste(range(r2$seeds), collapse = " to ")))
  cat(sprintf("  ESS (bulk) per quantity: arm 1 median %.0f (least %.0f), arm 2 median %.0f (least %.0f); largest R-hat %.4f, %.4f\n",
              median(s1[, "ess"]), min(s1[, "ess"]), median(s2[, "ess"]), min(s2[, "ess"]),
              max(s1[, "rhat"]), max(s2[, "rhat"])))
  out <- data.frame(quantity = rownames(s1), mean_1 = signif(s1[, "mean"], 5), mean_2 = signif(s2[, "mean"], 5),
                    z_mean = round(z_mean, 2), sd_1 = signif(s1[, "sd"], 4), sd_2 = signif(s2[, "sd"], 4),
                    z_sd = round(z_sd, 2),
                    shift_in_sd = round((s1[, "mean"] - s2[, "mean"]) / s2[, "sd"], 4), row.names = NULL)
  worst <- out[order(-pmax(abs(out$z_mean), abs(out$z_sd))), ][seq_len(min(8L, nrow(out))), ]
  print(worst, row.names = FALSE)
  failed <- sum(abs(z_mean) > K_RULE) + sum(abs(z_sd) > K_RULE)
  cat(sprintf("VERDICT logit-reference [%s]: %s (%d of %d |z| over %g; largest |z| %.2f on the mean, %.2f on the sd; largest mean shift %.4f posterior sd)\n",
              label, if (failed == 0L) "PASS" else "FAIL", failed, 2L * nrow(out), K_RULE,
              max(abs(z_mean)), max(abs(z_sd)), max(abs(out$shift_in_sd))))
  invisible(out)
}

smoke <- function() {
  Sys.setenv(CHAINS = "2", WARMUP = "100", KEPT = "200")
  a <- tempfile(fileext = ".rds"); b <- tempfile(fileext = ".rds")
  run_arm("a", 1L, a); run_arm("b", 1L, b)
  compare_arms(a, b, "smoke")
}

if (!interactive() && !is.na(.here) && basename(.here) == "logit-reference.R") {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1L] else ""
  if (mode == "run") {
    if (length(args) < 4L) stop("run needs <a|b> <seeds> <out.rds>")
    run_arm(args[2L], eval(parse(text = args[3L])), args[4L])
  } else if (mode == "compare") {
    if (length(args) < 3L) stop("compare needs two files")
    compare_arms(args[2L], args[3L], if (length(args) >= 4L) args[4L] else NULL)
  } else if (mode == "smoke") {
    smoke()
  } else {
    stop("usage: logit-reference.R run <a|b> <seeds> <out.rds> | compare <a.rds> <b.rds> [label] | smoke")
  }
}
