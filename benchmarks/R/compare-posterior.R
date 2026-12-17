#!/usr/bin/env Rscript
# C2 DISTRIBUTIONAL-EQUIVALENCE gate (docs/plans/walnuts.md C2). Refits each
# reference tier on the build under test using the SAME stored data, chains
# and iterations as the baseline, at the tier's R = 4 test seeds (its CI seed
# and three more; test_seeds()), recomputes the same fixef/ranef/sigma/Sigma
# summaries with the same estimators, and gates every summary against the
# reference over S seeds:
#   means:  |median over the R runs' posterior means - center|
#             <= k * spread * sqrt(a_R + (pi / 2) / S), k = 4
#   sds:    median over the R runs' posterior sds / sd_ref in [0.8, 1.25]
# center is the median over the reference seeds of each seed's posterior
# mean, spread 1.4826 times its MAD over seeds (the measured run-to-run sd),
# sd_ref the median over seeds of each seed's posterior sd; a_R is the
# variance of the median of R standard normals (0.2982 at R = 4) and
# (pi / 2) / S the reference median's, in units of spread^2
# (predictive_scale()). Under no change each test run is one more draw from
# the distribution the reference measured, so the band is that
# distribution's, with no run MCSE in it: one run's MCSE is noisy in its
# tails, and a build that mixes worse must not get a wider band. Each run's
# posterior mean and MCSE are reported (the failures table prints the means,
# so one wandering run reads apart from four shifted ones). Medians throughout because now and then one chain
# carries the shared intercept level far away, and one such run, among the
# test runs or the reference seeds, must not move the statistic.
#
# The baseline is the one baselines/MANIFEST marks current. A one-run
# baseline (75d7970, 83e0c1a) has no run-to-run spread and is refused;
# record-posterior-baselines.R's rerun-check still reads one.
#
# Usage (one tier per invocation to stay inside the foreground time budget):
#   Rscript benchmarks/R/compare-posterior.R compare <tier> [baseline.rds [seed ...]]
#   Rscript benchmarks/R/compare-posterior.R compare-all [baseline.rds]
# tiers: continuous_nc1 continuous_nc2 continuous_nc3 weighted_continuous
#        binary_multilevel, and binary_multilevel_logit in a baseline that
#        holds it (compare-all gates the tiers GATED_TIERS names)
# The baseline defaults to the MANIFEST's current row and the seeds to the
# tier's test seeds. Set STAN4BART_BENCH_CORES to fit on fewer cores than the
# stored control's (the draws do not depend on it).

suppressMessages(library(stan4bart))

.here <- sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1L])
.rpb <- if (is.na(.here)) "" else file.path(dirname(.here), "record-posterior-baselines.R")
if (!file.exists(.rpb)) .rpb <- "benchmarks/R/record-posterior-baselines.R"
source(.rpb, local = FALSE)   # fit_tier, summarize_fit, chain_health, reference_summary, test_seeds

GATED_TIERS <- c("continuous_nc1", "continuous_nc2", "continuous_nc3",
                 "weighted_continuous", "binary_multilevel")

K_MEAN <- 4          # pre-registered mean-tolerance multiplier
SD_LO  <- 0.80       # pre-registered sd-ratio band
SD_HI  <- 1.25

# Refit one tier's stored data on the build under test and summarize, reusing
# the baseline's control so the comparison is like-for-like.
run_fit_summary <- function(base_tier, mcmc_seed = base_tier$mcmc_seed) {
  is_binary <- base_tier$shape %in% c("binary", "binary_logit")
  tier_data <- list(df = base_tier$data, shape = base_tier$shape,
                    weights_col = base_tier$weights_col, is_binary = is_binary)
  fit <- fit_tier(tier_data, base_tier$control, mcmc_seed)
  healthy <- chain_health(fit)
  cat(sprintf("[%s] mcmc_seed %d, healthy chains: %d/%d\n",
              base_tier$tier, mcmc_seed, sum(healthy), length(healthy)))
  summarize_fit(fit, is_binary = is_binary, keep_chains = healthy)
}

# The gate's arithmetic on a multi-seed reference (reference_summary()) and
# the summaries of R runs (a list of summarize_fit() frames); every
# reference summary must be matched by every run.
gate_runs <- function(ref, runs) {
  if (all(is.na(ref$spread)))
    stop("the gate needs a reference over many seeds; this is a one-run baseline")
  R <- length(runs)
  key <- function(d) paste(d$quantity, d$name, sep = "\r")
  rk <- key(ref)
  for (run in runs)
    if (nrow(run) != nrow(ref) || !setequal(key(run), rk))
      stop(sprintf("a run's %d summaries do not match the reference's %d", nrow(run), nrow(ref)))
  pick <- function(col) vapply(runs, function(run) run[[col]][match(rk, key(run))], numeric(nrow(ref)))
  means <- matrix(pick("mean"), nrow(ref)); sds <- matrix(pick("sd"), nrow(ref))
  mcses <- matrix(pick("mcse"), nrow(ref))
  m <- data.frame(quantity = ref$quantity, name = ref$name,
                  center = ref$center, median_run = apply(means, 1L, median),
                  spread = ref$spread, n_seeds = ref$n_seeds, n_runs = R,
                  sd_ref = ref$sd, sd_run = apply(sds, 1L, median),
                  stringsAsFactors = FALSE)
  # reported, not gated: each run's posterior mean and own MCSE
  for (r in seq_len(R)) m[[sprintf("mean_run%d", r)]] <- means[, r]
  for (r in seq_len(R)) m[[sprintf("mcse_run%d", r)]] <- mcses[, r]
  m$scale <- predictive_scale(m$spread, m$n_seeds, R)
  m$dmean <- abs(m$center - m$median_run)
  m$band <- K_MEAN * m$scale
  m$mean_ratio <- m$dmean / m$scale                   # pass if <= K_MEAN
  m$sd_ratio <- m$sd_run / m$sd_ref                   # pass if in [SD_LO, SD_HI]
  m$mean_pass <- m$mean_ratio <= K_MEAN
  m$sd_pass <- m$sd_ratio >= SD_LO & m$sd_ratio <= SD_HI
  m
}

gate_tier <- function(tier_name, baseline_file, seeds = NULL) {
  baseline <- readRDS(baseline_file)
  base_tier <- baseline$tiers[[tier_name]]
  if (is.null(base_tier)) stop("tier not found in baseline: ", tier_name)
  if (is.null(base_tier$ref_seeds))
    stop(baseline_file, " is a one-run baseline: compare-posterior.R gates against a reference over many seeds (record-posterior-baselines.R record)")
  if (is.null(seeds)) seeds <- test_seeds(base_tier$cfg)

  runs <- lapply(seeds, function(seed) run_fit_summary(base_tier, seed))
  m <- gate_runs(reference_summary(base_tier), runs)

  worst_mean <- m[which.max(m$mean_ratio), ]
  sd_dev <- pmax(m$sd_ratio, 1 / m$sd_ratio)          # distance from 1 either way
  worst_sd <- m[which.max(sd_dev), ]

  cat(sprintf("\n=== TIER %s: %d gated summaries, %d runs (seeds %s) against a reference over %s ===\n",
              tier_name, nrow(m), length(seeds), paste(seeds, collapse = ", "),
              reference_format(base_tier)))
  cat(sprintf("  MEAN gate (k=%g): %d/%d pass; worst mean_ratio=%.2f (%s: |dmean|=%.4g, band=%.4g)\n",
              K_MEAN, sum(m$mean_pass), nrow(m), max(m$mean_ratio),
              paste(worst_mean$quantity, worst_mean$name), worst_mean$dmean, worst_mean$band))
  cat(sprintf("  SD gate [%.2f,%.2f]: %d/%d pass; worst sd_ratio=%.3f (%s)\n",
              SD_LO, SD_HI, sum(m$sd_pass), nrow(m), worst_sd$sd_ratio,
              paste(worst_sd$quantity, worst_sd$name)))
  fails <- m[!m$mean_pass | !m$sd_pass,
             c("quantity", "name", "center", "median_run",
               sprintf("mean_run%d", seq_along(runs)), "scale",
               "mean_ratio", "sd_ratio")]
  if (nrow(fails) > 0) {
    cat("  FAILURES:\n"); print(fails[order(-fails$mean_ratio), ], row.names = FALSE)
  }
  verdict <- all(m$mean_pass) && all(m$sd_pass)
  cat(sprintf("  VERDICT [%s]: %s\n", tier_name, if (verdict) "PASS" else "FAIL"))
  invisible(list(tier = tier_name, pass = verdict, merged = m, runs = runs))
}

# Guarded like record-posterior-baselines.R's CLI, so a script can source
# this file for gate_runs().
.is_main_cp <- !is.na(.here) && basename(.here) == "compare-posterior.R"
.args <- commandArgs(trailingOnly = TRUE)
if (.is_main_cp && length(.args) >= 1L) {
  mode <- .args[[1L]]
  if (mode == "compare") {
    tier_name <- .args[[2L]]
    baseline_file <- if (length(.args) >= 3L) .args[[3L]] else current_baseline()
    seeds <- if (length(.args) >= 4L) as.integer(.args[-(1:3)]) else NULL
    res <- gate_tier(tier_name, baseline_file, seeds)
    if (!res$pass) quit(status = 1L)
  } else if (mode == "compare-all") {
    baseline_file <- if (length(.args) >= 2L) .args[[2L]] else current_baseline()
    ok <- TRUE
    for (tn in GATED_TIERS) ok <- gate_tier(tn, baseline_file)$pass && ok
    cat(sprintf("\n==== OVERALL: %s ====\n", if (ok) "ALL TIERS PASS" else "SOME TIERS FAIL"))
    if (!ok) quit(status = 1L)
  } else {
    stop("unknown mode: ", mode, " (expected 'compare' or 'compare-all')")
  }
}
