#!/usr/bin/env Rscript
# Whether the logit fit mixes about as well as the probit one, at equal wall
# time: the flip condition of dec-B925, reported and not gated
# (docs/plans/logistic-family.md, call C9).
#
# Two sources, each fit to data drawn under its own link:
#  - the level bar's binary cells (bench-level.R, "binary" and "binary-logit",
#    move on): ESS per second of the mean expected value and of the expected
#    value at five rows, those at the 5, 25, 50, 75 and 95 percent points of the
#    true probability. bench-level.R writes the ESS columns and the wall.
#  - the average treatment effect on IHDP covariates (ihdp/data.R's
#    loadIHDPData; the sites as groups), fit as bartCause's bartc fits it on
#    its stan4bart route with group.by and use.ranef = TRUE:
#    y ~ bart(covariates + z) + (1 | site), the counterfactual rows from
#    stan4bart's own `treatment`, the effect averaged over every row per draw.
#    bartc itself is not called: on bartCause main the route refuses a logit
#    family until bartCause's slice of this plan lands, and the probit route
#    reads the same fit. The truth is fixed (a nonlinear f of the covariates,
#    a treatment effect varying with birth weight, site effects of sd 0.5),
#    its linear predictor on the probit scale; the logit arm's is that times
#    qlogis(0.15) / qnorm(0.15), the scaling the logit baseline tier uses, so
#    the two links draw about equally strong data. y is redrawn per replicate.
#    The level bar's binary-logit cell instead draws from the probit cell's
#    linear predictor (plogis in place of pnorm), weaker data on the
#    probability scale, which may flatter logit's ESS there.
#    Reported: ESS per second of the effect and of the expected value at the
#    five rows, and the coverage and width of their 95 percent intervals
#    against the truth.
# The expected value is what a user estimates; the forest's own fit is not:
# the level the forest shares with the site intercepts is identified only by
# the priors, so its truth is not one value.
#
# Trigger, to the maintainer with the numbers: a logit ESS per second under
# 0.75 of probit's for any quantity (median over fits), or a coverage outside
# the binomial 95 percent range around 95 percent at the replicate count. 0.75
# is the project's own trigger, not a published standard.
#
# Usage:
#   Rscript benchmarks/R/logit-mixing-report.R ihdp <logit|probit|both> <reps> <out.csv> [ihdp_dir]
#   Rscript benchmarks/R/logit-mixing-report.R report <file.csv> [...]
#   Rscript benchmarks/R/logit-mixing-report.R smoke [ihdp_dir]
# <reps> is an R expression (1:50). ihdp_dir defaults to the repository's
# ihdp/ beside this script's benchmarks/. Fits run IHDP_WORKERS at once
# (default 2, one core each); rows are appended. report reads bench-level CSVs
# and ihdp CSVs alike.

suppressMessages({
  library(stan4bart)
  library(parallel)
})

RATIO_TRIGGER <- 0.75
LEVEL <- 0.95
QUANTILE_ROWS <- c(0.05, 0.25, 0.5, 0.75, 0.95)
TAGS <- sprintf("q%02d", c(5L, 25L, 50L, 75L, 95L))

.here <- sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1L])
default_ihdp_dir <- function()
  if (is.na(.here)) "ihdp" else normalizePath(file.path(dirname(.here), "..", "..", "ihdp"), mustWork = FALSE)

# The covariates, the treatment, the sites and the fixed truth.
ihdp_truth <- function(ihdp_dir) {
  env <- new.env()
  sys.source(file.path(ihdp_dir, "util.R"), env)
  sys.source(file.path(ihdp_dir, "data.R"), env)
  ihdp <- env$loadIHDPData(ihdp_dir)
  sites <- c("ark", "ein", "har", "mia", "pen", "tex", "was")
  x <- ihdp$x.z[, !colnames(ihdp$x.z) %in% sites, drop = FALSE]
  colnames(x) <- make.names(colnames(x))
  set.seed(20261217L)
  beta <- sample(c(0, 0.5, 1), ncol(x), replace = TRUE, prob = c(0.5, 0.3, 0.2)) * sample(c(-1, 1), ncol(x), TRUE)
  h <- c(x %*% beta)
  h <- (h - mean(h)) / sd(h)
  site <- ihdp$g2
  site_effect <- rnorm(nlevels(site), 0, 0.5)[site]
  f <- function(z) -0.2 + 0.8 * h + 0.4 * (h^2 - 1) + z * (0.5 + 0.4 * x[, "bw"])
  list(x = x, z = ihdp$z, site = site, eta0 = f(0) + site_effect, eta1 = f(1) + site_effect)
}

# stan4bart's defaults (4 chains, iter 2000, half warmup); ITER is shortened
# only by the smoke run
ITER <- 2000L

fit_ihdp <- function(data, formula, link) {
  if (identical(link, "logit"))
    return(stan4bart(formula, data, family = binomial, treatment = z, iter = ITER, cores = 1L, verbose = -1L))
  stan4bart(formula, data, family = binomial(link = "probit"), treatment = z, iter = ITER, cores = 1L, verbose = -1L)
}

interval_row <- function(draws, truth, prefix) {
  q <- quantile(c(draws), c((1 - LEVEL) / 2, (1 + LEVEL) / 2), names = FALSE)
  out <- list(mean(draws), q[2L] - q[1L], truth >= q[1L] && truth <= q[2L], posterior::ess_bulk(draws), truth)
  names(out) <- paste0(prefix, c("", "_width", "_covered", "_ess", "_truth"))
  out
}

ihdp_one <- function(truth, link, r) {
  logit <- identical(link, "logit")
  linkinv <- if (logit) plogis else pnorm
  scale <- if (logit) qlogis(0.15) / qnorm(0.15) else 1
  p0 <- linkinv(scale * truth$eta0)
  p1 <- linkinv(scale * truth$eta1)
  set.seed(1000L + r)
  p_obs <- ifelse(truth$z == 1, p1, p0)
  data <- data.frame(truth$x, z = truth$z, site = truth$site, y = rbinom(length(p_obs), 1L, p_obs))
  formula <- as.formula(paste("y ~ bart(", paste(c(colnames(truth$x), "z"), collapse = " + "), ") + (1 | site)"))
  started <- proc.time()[["elapsed"]]
  fit <- fit_ihdp(data, formula, link)
  wall <- proc.time()[["elapsed"]] - started
  obs <- extract(fit, "ev", sample = "train", combine_chains = FALSE)
  cf <- extract(fit, "ev", sample = "test", combine_chains = FALSE)
  treated <- truth$z == 1
  mu1 <- obs
  mu1[!treated, , ] <- cf[!treated, , ]
  mu0 <- cf
  mu0[!treated, , ] <- obs[!treated, , ]
  ate <- apply(mu1 - mu0, c(2L, 3L), mean)
  row <- c(list(source = "ihdp", link = link, rep = r, wall = wall, n = nrow(data), mean_y = mean(data$y),
                library = basename(dirname(find.package("stan4bart")))),
           interval_row(ate, mean(p1 - p0), "ate"))
  rows <- vapply(QUANTILE_ROWS, function(q) which.min(abs(p_obs - quantile(p_obs, q, type = 1L))), 1L)
  for (i in seq_along(rows)) row <- c(row, interval_row(obs[rows[i], , ], p_obs[rows[i]], paste0("ev_", TAGS[i])))
  row <- c(row, interval_row(apply(obs, c(2L, 3L), mean), mean(p_obs), "ev_mean"))
  as.data.frame(row, stringsAsFactors = FALSE)
}

# link "both" runs each replicate under both links side by side, so the two
# arms' walls are measured under the same load
ihdp_run <- function(link, reps, outfile, ihdp_dir = default_ihdp_dir()) {
  link <- match.arg(link, c("logit", "probit", "both"))
  links <- if (link == "both") c("logit", "probit") else link
  truth <- ihdp_truth(ihdp_dir)
  workers <- suppressWarnings(as.integer(Sys.getenv("IHDP_WORKERS", "2")))
  if (is.na(workers) || workers < 1L) workers <- 2L
  jobs <- expand.grid(link = links, rep = reps, stringsAsFactors = FALSE)
  for (batch in split(seq_len(nrow(jobs)), ceiling(seq_len(nrow(jobs)) / workers))) {
    rows <- mclapply(batch, function(j) ihdp_one(truth, jobs$link[j], jobs$rep[j]), mc.cores = workers,
                     mc.preschedule = FALSE)
    failed <- !vapply(rows, is.data.frame, NA)
    if (any(failed)) stop("replicates ", paste(jobs$rep[batch[failed]], collapse = " "), ": ",
                          paste(unlist(rows[failed]), collapse = "; "))
    rows <- do.call(rbind, rows)
    write.table(rows, outfile, sep = ",", row.names = FALSE, col.names = !file.exists(outfile),
                append = file.exists(outfile), qmethod = "double")
    cat(sprintf("ihdp %s replicates %s: ATE ESS %s, wall %s\n", paste(rows$link, collapse = ","),
                paste(rows$rep, collapse = ","), paste(round(rows$ate_ess), collapse = ","),
                paste(round(rows$wall, 1), collapse = ",")))
  }
}

# Median ESS per second per link and quantity, and logit's over probit's.
ess_rates <- function(rows, quantities) {
  out <- lapply(quantities, function(q) {
    rate <- rows[[q]] / rows$wall
    by_link <- tapply(rate, rows$link, median)
    data.frame(quantity = q, probit = by_link[["probit"]], logit = by_link[["logit"]],
               ratio = by_link[["logit"]] / by_link[["probit"]], stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

report <- function(files) {
  rows <- lapply(files, utils::read.csv, stringsAsFactors = FALSE)
  is_ihdp <- vapply(rows, function(x) "source" %in% names(x) && all(x$source == "ihdp"), NA)
  triggers <- character()
  bench <- do.call(rbind, lapply(rows[!is_ihdp], function(x) {
    x <- x[x$cell %in% c("binary", "binary-logit") & x$arm == "on", , drop = FALSE]
    if (!nrow(x)) return(NULL)
    data.frame(link = ifelse(x$cell == "binary-logit", "logit", "probit"), wall = x$wall,
               x[c("ess_ev_mean", paste0("ess_ev_", TAGS))], stringsAsFactors = FALSE)
  }))
  if (!is.null(bench) && all(c("logit", "probit") %in% bench$link)) {
    rates <- ess_rates(bench, c("ess_ev_mean", paste0("ess_ev_", TAGS)))
    cat(sprintf("level-bar binary cells, move on (%d probit fits, %d logit fits; wall median %.1f and %.1f s):\n",
                sum(bench$link == "probit"), sum(bench$link == "logit"), median(bench$wall[bench$link == "probit"]),
                median(bench$wall[bench$link == "logit"])))
    print(rates, row.names = FALSE, digits = 4)
    low <- rates$quantity[rates$ratio < RATIO_TRIGGER]
    if (length(low)) triggers <- c(triggers, sprintf("level-bar cells: logit ESS per second under %.2f of probit's for %s",
                                                     RATIO_TRIGGER, paste(low, collapse = ", ")))
  }
  ihdp <- do.call(rbind, rows[is_ihdp])
  if (!is.null(ihdp) && nrow(ihdp)) {
    quantities <- c("ate", paste0("ev_", TAGS), "ev_mean")
    cat("\nIHDP, bartc's stan4bart route fit as bartc fits it:\n")
    for (link in unique(ihdp$link)) {
      x <- ihdp[ihdp$link == link, , drop = FALSE]
      range <- qbinom(c(0.025, 0.975), nrow(x), LEVEL)
      cat(sprintf("  %s: %d replicates, wall median %.1f s; covered counts within %d to %d pass\n", link, nrow(x),
                  median(x$wall), range[1L], range[2L]))
      for (q in quantities) {
        covered <- sum(x[[paste0(q, "_covered")]])
        cat(sprintf("    %-8s coverage %2d/%d  width median %.4f  ESS median %6.0f  ESS/s median %7.2f%s\n", q, covered,
                    nrow(x), median(x[[paste0(q, "_width")]]), median(x[[paste0(q, "_ess")]]),
                    median(x[[paste0(q, "_ess")]] / x$wall),
                    if (covered < range[1L] || covered > range[2L]) "  OUTSIDE" else ""))
        if (covered < range[1L] || covered > range[2L])
          triggers <- c(triggers, sprintf("IHDP %s: %s covered %d of %d, outside %d to %d", link, q, covered, nrow(x),
                                          range[1L], range[2L]))
      }
    }
    if (all(c("logit", "probit") %in% ihdp$link)) {
      rates <- ess_rates(ihdp, paste0(quantities, "_ess"))
      cat("\n  ESS per second, medians, logit over probit:\n")
      print(rates, row.names = FALSE, digits = 4)
      low <- rates$quantity[rates$ratio < RATIO_TRIGGER]
      if (length(low)) triggers <- c(triggers, sprintf("IHDP: logit ESS per second under %.2f of probit's for %s",
                                                       RATIO_TRIGGER, paste(low, collapse = ", ")))
    }
  }
  if (length(triggers)) {
    cat("\nTRIGGERED (to the maintainer):\n", paste0("  ", triggers, "\n"), sep = "")
  } else {
    cat("\nNo trigger fired.\n")
  }
  cat(sprintf("VERDICT logit-mixing-report: %s\n", if (length(triggers)) "TRIGGERED" else "no trigger"))
  invisible(triggers)
}

smoke <- function(ihdp_dir = default_ihdp_dir()) {
  # short fits through the same code path; their numbers mean nothing
  ITER <<- 60L
  truth <- ihdp_truth(ihdp_dir)
  out <- tempfile(fileext = ".csv")
  rows <- do.call(rbind, lapply(c("logit", "probit"), function(link) ihdp_one(truth, link, 1L)))
  write.csv(rows, out, row.names = FALSE)
  report(out)
}

if (!interactive() && !is.na(.here) && basename(.here) == "logit-mixing-report.R") {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1L] else ""
  if (mode == "ihdp") {
    if (length(args) < 4L) stop("ihdp needs <logit|probit|both> <reps> <out.csv> [ihdp_dir]")
    ihdp_run(args[2L], as.integer(eval(parse(text = args[3L]))), args[4L],
             if (length(args) >= 5L) args[5L] else default_ihdp_dir())
  } else if (mode == "report") {
    report(args[-1L])
  } else if (mode == "smoke") {
    smoke(if (length(args) >= 2L) args[2L] else default_ihdp_dir())
  } else {
    stop("usage: logit-mixing-report.R ihdp <logit|probit|both> <reps> <out.csv> [ihdp_dir] | report <file.csv> ... | smoke")
  }
}
