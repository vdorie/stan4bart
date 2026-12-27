#!/usr/bin/env Rscript
# Stuck-chain census and far start for binary fits under each link
# (docs/plans/logistic-family.md, "Mixing, start and time (S2)").
#
# census: the binary_multilevel tier (record-posterior-baselines.R) fit by
# logit (binary_multilevel_logit: the same design and groups, y drawn under
# that link) and, as the control on the same build, by probit, 32 chains at
# each seed, the tier's control otherwise (warmup 1000, 3000 kept, 50 trees;
# the control the walnuts-warmup census that found 5 of 32 chains stuck ran
# at) and default sampler arguments. A chain is stuck when its sampling-phase
# step size is under a tenth of the median chain's in its fit, or its lp__
# bulk ESS is under 10 (the plan's two tests, the project's own thresholds),
# or its smallest bulk ESS over the fixed effects and the log group sds is
# under 10 (a third test: lp__ moves with the forest under logit and with the
# latents under probit, so a chain frozen in its parametric block can keep an
# ordinary lp__ ESS). Pass: no logit chain stuck (0 of 128 bounds the rate at
# 2.3 percent, one-sided 95 percent).
#
# far-start: test-31-warmup-far-start.R's binary design (n 200, two
# coefficients and a forest on one column, 20 trees, init_r 30), a fit per
# seed under each link, defaults otherwise. A fit ends off when any chain's
# mean of either coefficient is more than 4 standard errors from glm's
# estimate under that link. Pass: logit's count is at most probit's plus 2
# (the project's own margin; a weak gate).
#
# Usage:
#   Rscript benchmarks/R/stuck-chains.R census <logit|probit> <seeds> <out.csv>
#   Rscript benchmarks/R/stuck-chains.R far-start <logit|probit> <seeds> <out.csv>
#   Rscript benchmarks/R/stuck-chains.R summarize <out.csv> [...]
#   Rscript benchmarks/R/stuck-chains.R smoke
# <seeds> is an R expression (census: 1:4; far-start: 1:20). Rows are appended;
# a file holds census rows or far-start rows, not both.
# STAN4BART_BENCH_CORES caps the census fits' threads (default 2); a seeded
# fit draws one seed per chain, so the draws do not depend on it.

suppressMessages(library(stan4bart))

.here <- sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1L])
.rpb <- if (is.na(.here)) "" else file.path(dirname(.here), "record-posterior-baselines.R")
if (!file.exists(.rpb)) .rpb <- "benchmarks/R/record-posterior-baselines.R"
source(.rpb, local = FALSE)   # TIERS, build_tier_data, fit_tier, CONTROL

CENSUS_CHAINS <- 32L
STEP_FRACTION <- 0.1
ESS_FLOOR <- 10
Z_OFF <- 4
MARGIN <- 2L

append_rows <- function(rows, outfile)
  write.table(rows, outfile, sep = ",", row.names = FALSE, col.names = !file.exists(outfile),
              append = file.exists(outfile), qmethod = "double")

library_name <- function() basename(dirname(find.package("stan4bart")))

# Per chain, the smallest bulk ESS over the fixed effects and the log group
# sds, the parameters a chain frozen in its parametric block would hold still
# (lp__ keeps moving with the forest or the latents); "at" names the smallest.
parameter_ess <- function(fit) {
  fixef <- extract(fit, "fixef", combine_chains = FALSE)
  draws <- lapply(dimnames(fixef)$predictor, function(p) fixef[p, , , drop = TRUE])
  names(draws) <- dimnames(fixef)$predictor
  Sigma <- extract(fit, "Sigma", combine_chains = FALSE)
  for (g in names(Sigma)) for (i in seq_len(dim(Sigma[[g]])[1L]))
    draws[[sprintf("log_sd %s:%s", g, dimnames(Sigma[[g]])[[1L]][i])]] <- 0.5 * log(Sigma[[g]][i, i, , ])
  ess <- vapply(draws, function(d) apply(d, 2L, posterior::ess_bulk), numeric(ncol(draws[[1L]])))
  ess <- matrix(ess, ncol = length(draws))
  out <- apply(ess, 1L, min)
  attr(out, "at") <- names(draws)[apply(ess, 1L, which.min)]
  out
}

census <- function(link, seeds, outfile, control = CONTROL, chains = CENSUS_CHAINS) {
  tier <- if (identical(link, "logit")) "binary_multilevel_logit" else "binary_multilevel"
  tier_data <- build_tier_data(TIERS[[tier]])
  cores <- suppressWarnings(as.integer(Sys.getenv("STAN4BART_BENCH_CORES", "2")))
  control$chains <- chains
  control$cores <- if (is.na(cores) || cores < 1L) 2L else cores
  for (seed in seeds) {
    Sys.setenv(STAN4BART_BENCH_CORES = control$cores)
    started <- proc.time()[["elapsed"]]
    fit <- fit_tier(tier_data, control, seed)
    wall <- proc.time()[["elapsed"]] - started
    if (!identical(fit$family$link, link)) stop("the fit's link is ", fit$family$link, ", not ", link)
    step <- fit$adaptation$step_size
    lp <- fit$parametric["lp__", , , drop = FALSE]
    ess <- vapply(seq_len(dim(lp)[3L]), function(cc) posterior::ess_bulk(lp[1L, , cc]), 0)
    par_ess <- parameter_ess(fit)
    stuck_plan <- step < STEP_FRACTION * median(step) | ess < ESS_FLOOR
    stuck <- stuck_plan | par_ess < ESS_FLOOR
    rows <- data.frame(kind = "census", link = link, seed = seed, chain = seq_along(step), step_size = step,
                       step_ratio = step / median(step), lp_ess_bulk = ess, par_ess_bulk = par_ess,
                       par_ess_at = attr(par_ess, "at"), stuck_plan = stuck_plan, stuck = stuck, wall = wall,
                       library = library_name(), stringsAsFactors = FALSE)
    append_rows(rows, outfile)
    cat(sprintf("census %s seed %d: %d of %d chains stuck, %d by the plan's two tests (step / median %.3g to %.3g, lp__ ESS %.0f to %.0f, parameter ESS %.0f to %.0f), %.0f s\n",
                link, seed, sum(stuck), length(stuck), sum(stuck_plan), min(rows$step_ratio), max(rows$step_ratio),
                min(ess), max(ess), min(par_ess), max(par_ess), wall))
  }
}

far_start_data <- function() {
  set.seed(31)
  n <- 200L
  df <- data.frame(x1 = rnorm(n), x2 = rnorm(n), xb = runif(n))
  df$y <- as.integer(1 + 2 * df$x1 - 1.5 * df$x2 + rnorm(n, 0, 0.5) > 1)
  df
}

far_start <- function(link, seeds, outfile, iter = 2000L) {
  df <- far_start_data()
  ref <- suppressWarnings(glm(y ~ x1 + x2, binomial(link), df))
  b <- coef(ref)[c("x1", "x2")]
  se <- sqrt(diag(vcov(ref)))[c("x1", "x2")]
  for (seed in seeds) {
    started <- proc.time()[["elapsed"]]
    fit <- if (identical(link, "logit")) {
      stan4bart(y ~ x1 + x2 + bart(xb), df, family = binomial, init_r = 30, seed = seed, iter = iter, cores = 1L,
                verbose = -1L, bart_args = list(n.trees = 20L))
    } else {
      stan4bart(y ~ x1 + x2 + bart(xb), df, init_r = 30, seed = seed, iter = iter, cores = 1L, verbose = -1L,
                bart_args = list(n.trees = 20L))
    }
    wall <- proc.time()[["elapsed"]] - started
    if (!identical(fit$family$link, link)) stop("the fit's link is ", fit$family$link, ", not ", link)
    fixef <- extract(fit, "fixef", combine_chains = FALSE)[names(b), , , drop = FALSE]
    z <- abs(apply(fixef, c(1L, 3L), mean) - b) / se
    row <- data.frame(kind = "far-start", link = link, seed = seed, max_z = max(z), off = max(z) > Z_OFF,
                      max_z_x1 = max(z["x1", ]), max_z_x2 = max(z["x2", ]), wall = wall, library = library_name(),
                      stringsAsFactors = FALSE)
    append_rows(row, outfile)
    cat(sprintf("far-start %s seed %d: max |chain mean - glm| / se %.3g%s, %.1f s\n", link, seed, max(z),
                if (max(z) > Z_OFF) " OFF" else "", wall))
  }
}

summarize_files <- function(files) {
  rows <- lapply(files, utils::read.csv, stringsAsFactors = FALSE)
  # a file holds one kind of row
  of_kind <- function(kind, columns)
    do.call(rbind, lapply(Filter(function(x) all(x$kind == kind), rows), function(x) x[columns]))
  census_rows <- of_kind("census", c("link", "seed", "chain", "stuck", "stuck_plan", "step_ratio", "lp_ess_bulk",
                                     "par_ess_bulk"))
  far_rows <- of_kind("far-start", c("link", "seed", "off", "max_z"))
  if (!is.null(census_rows) && nrow(census_rows)) {
    for (link in unique(census_rows$link)) {
      x <- census_rows[census_rows$link == link, ]
      upper <- 1 - 0.05^(1 / nrow(x))
      cat(sprintf("census %s: %d of %d chains stuck over %d seeds, %d by the plan's two tests (step / median min %.3g, lp__ ESS min %.0f, parameter ESS min %.0f)%s\n",
                  link, sum(x$stuck), nrow(x), length(unique(x$seed)), sum(x$stuck_plan), min(x$step_ratio),
                  min(x$lp_ess_bulk), min(x$par_ess_bulk),
                  if (!any(x$stuck)) sprintf("; one-sided 95%% upper bound on the rate %.1f%%", 100 * upper) else ""))
    }
    logit <- census_rows[census_rows$link == "logit", ]
    if (nrow(logit))
      cat(sprintf("VERDICT stuck-chains census: %s (logit %d of %d stuck; pass is 0)\n",
                  if (any(logit$stuck)) "FAIL" else "PASS", sum(logit$stuck), nrow(logit)))
  }
  if (!is.null(far_rows) && nrow(far_rows)) {
    counts <- tapply(far_rows$off, far_rows$link, sum)
    fits <- tapply(far_rows$off, far_rows$link, length)
    for (link in names(counts))
      cat(sprintf("far-start %s: %d of %d fits end more than %g standard errors off (max %.3g)\n", link,
                  counts[[link]], fits[[link]], Z_OFF, max(far_rows$max_z[far_rows$link == link])))
    if (all(c("logit", "probit") %in% names(counts)))
      cat(sprintf("VERDICT stuck-chains far-start: %s (logit %d, probit %d, margin %d)\n",
                  if (counts[["logit"]] <= counts[["probit"]] + MARGIN) "PASS" else "FAIL", counts[["logit"]],
                  counts[["probit"]], MARGIN))
  }
}

smoke <- function() {
  out <- c(tempfile(fileext = ".csv"), tempfile(fileext = ".csv"))
  short <- CONTROL
  short$warmup <- 50L
  short$iter <- 100L
  for (link in c("logit", "probit")) {
    census(link, 1L, out[1L], control = short, chains = 4L)
    far_start(link, 1L, out[2L], iter = 100L)
  }
  summarize_files(out)
}

if (!interactive() && !is.na(.here) && basename(.here) == "stuck-chains.R") {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1L] else ""
  if (mode %in% c("census", "far-start")) {
    if (length(args) < 4L) stop(mode, " needs <logit|probit> <seeds> <out.csv>")
    link <- match.arg(args[2L], c("logit", "probit"))
    seeds <- as.integer(eval(parse(text = args[3L])))
    if (mode == "census") census(link, seeds, args[4L]) else far_start(link, seeds, args[4L])
  } else if (mode == "summarize") {
    summarize_files(args[-1L])
  } else if (mode == "smoke") {
    smoke()
  } else {
    stop("usage: stuck-chains.R census | far-start <logit|probit> <seeds> <out.csv> | summarize <out.csv> ... | smoke")
  }
}
