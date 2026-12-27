#!/usr/bin/env Rscript
# Shared-level mixing bar (docs/plans/level-shift-capi.md in dbarts, "The mixing
# bar (S4)").
#
# The quantity under test is the level the forest shares with the group
# intercepts: adding a constant to the BART fit and taking it off a grouping
# factor's intercepts leaves the likelihood unchanged, so only the priors tell
# the two apart. The move draws that level once per sampling iteration; this
# harness counts, per cell and arm, the fits whose intercepts' mean has a
# rank-normalized split R-hat (stan4bart's split_rhat) above 1.01. The bar: at
# most 5 of 100 fits per cell, move on.
#
# Design: n 500, 20 groups of sd 0.7, two fixed-effect covariates and a forest
# on one smooth term, 50 trees, 4 chains, 1000 warmup, 4000 kept, one core per
# fit and two fits at a time; the data fixed (seed 7), the sampler seed as
# given. Cells:
#   primary-<noise>   (1 | g)                        noise 0.02, 0.1, 0.5
#   binary            probit on the same linear predictor
#   binary-logit      the binary cell's design, plogis in place of pnorm, fit
#                     with family = binomial (logit)
#   slopes-<noise>    (1 + x1 | g), slope sd 0.5      (slopes' mean reported)
#   factors-<noise>   (1 | g) + (1 | h), h of 10 levels crossed, sd 0.5; each
#                     factor's intercepts' mean barred separately
#   starts-<noise>    the primary design; it means distinct (uncentered,
#                     uniform) starts only when R_LIBS puts the prototype
#                     build of that start first, and the "library" column
#                     records which build ran
# Before any count, each invocation fits its cell's first seed both ways at
# iter = warmup + 1 and stops unless the step sizes agree and the first
# sampling draw differs: the move ran. An on-arm invocation stops a cell as
# failed at its sixth fit over 1.01, except primary-0.5, whose 100 fits per arm
# also feed the on/off posterior comparison.
#
# Output: one CSV row per fit (append), with the R-hats, per-fit posterior
# means (fixed effects, log group sd, sigma, intercepts' mean, the mean forest
# fit and the mean expected value) and wall seconds. A binary cell adds, for
# the flip report of docs/plans/logistic-family.md (call C9), the bulk ESS of
# the mean expected value and of the expected value at five rows, those at the
# 5, 25, 50, 75 and 95 percent points of the true probability (ess_ev_mean,
# ess_ev_q05, ...), and the five rows' true probabilities.
#
# Usage:
#   Rscript benchmarks/R/bench-level.R run <cell> <on|off> <seeds> [outfile.csv]
#   Rscript benchmarks/R/bench-level.R summarize <file.csv> [...]
#   Rscript benchmarks/R/bench-level.R smoke [outfile.csv]
# <seeds> is an R expression, e.g. 1:100. `summarize` prints the counts per
# cell and arm, a one-sided Fisher test per scope cell and barred quantity (on
# worse than off), and the on/off Welch z of the noise-0.5 primary cell's
# per-fit means (|z| > 4 fails, the equivalence harnesses' threshold). `smoke`
# runs every cell family at a few dozen sweeps, both arms, to show the harness
# runs; its numbers mean nothing.

suppressMessages({
  library(stan4bart)
  library(parallel)
})

RHAT_BAR <- 1.01
MAX_OVER <- 5L
Z_BAR <- 4
J <- 20L
# fits run at once; the plan's two, or what the machine takes (cores less one)
FITS_AT_ONCE <- suppressWarnings(as.integer(Sys.getenv("BENCH_LEVEL_FITS", "2")))
if (is.na(FITS_AT_ONCE) || FITS_AT_ONCE < 1L)
  stop("BENCH_LEVEL_FITS must be a positive whole number", call. = FALSE)
H <- 10L

split_rhat <- stan4bart:::split_rhat

# The diagnosis's data (seed 7); the slope and the second factor are drawn
# after it from seed 8, so the primary cells' data are the diagnosis's exactly.
make_data <- function(noise, binary = FALSE, slopes = FALSE, factors = FALSE, link = "probit") {
  n <- 500L
  set.seed(7)
  X <- matrix(rnorm(n * 2L), n, 2L)
  colnames(X) <- c("x1", "x2")
  data <- data.frame(X, xb = runif(n))
  eta <- c(X %*% c(1, -1)) + sin(2 * pi * data$xb)
  data$g <- factor(sample.int(J, n, TRUE), levels = seq_len(J))
  eta <- eta + rnorm(J, 0, 0.7)[data$g]
  error <- rnorm(n, 0, noise)
  set.seed(8)
  if (slopes) eta <- eta + rnorm(J, 0, 0.5)[data$g] * data$x1
  if (factors) {
    data$h <- factor(sample.int(H, n, TRUE), levels = seq_len(H))
    eta <- eta + rnorm(H, 0, 0.5)[data$h]
  }
  linkinv <- if (identical(link, "logit")) plogis else pnorm
  data$y <- if (binary) rbinom(n, 1L, linkinv(eta)) else eta + error
  # the true expected value, read by the binary cells' ESS columns; an
  # attribute, so the fit's data are those of the cell before it was added
  if (binary) attr(data, "truth") <- linkinv(eta)
  data
}

parse_cell <- function(cell) {
  parts <- strsplit(cell, "-", fixed = TRUE)[[1L]]
  kind <- parts[1L]
  if (!kind %in% c("primary", "binary", "slopes", "factors", "starts"))
    stop("unknown cell '", cell, "'")
  link <- if (cell == "binary-logit") "logit" else "probit"
  if (kind == "binary" && !cell %in% c("binary", "binary-logit"))
    stop("unknown cell '", cell, "'")
  noise <- if (kind == "binary") NA_real_ else as.numeric(parts[2L])
  if (kind != "binary" && !noise %in% c(0.02, 0.1, 0.5))
    stop("cell '", cell, "' needs a noise of 0.02, 0.1 or 0.5")
  formula <- switch(kind,
    slopes = y ~ x1 + x2 + (1 + x1 | g) + bart(xb),
    factors = y ~ x1 + x2 + (1 | g) + (1 | h) + bart(xb),
    y ~ x1 + x2 + (1 | g) + bart(xb))
  list(cell = cell, kind = kind, noise = noise, formula = formula, link = link,
       data = make_data(if (is.na(noise)) 1 else noise, binary = kind == "binary",
                        slopes = kind == "slopes", factors = kind == "factors", link = link))
}

fit_cell <- function(spec, arm, seed, warmup, iter) {
  options(stan4bart.level_move = identical(arm, "on"))
  if (identical(spec$link, "logit"))
    return(stan4bart(spec$formula, spec$data, family = binomial, chains = 4L, warmup = warmup, iter = iter,
                     seed = seed, cores = 1L, verbose = -1L, bart_args = list(n.trees = 50L)))
  stan4bart(spec$formula, spec$data, chains = 4L, warmup = warmup, iter = iter, seed = seed, cores = 1L,
            verbose = -1L, bart_args = list(n.trees = 50L))
}

# The five rows at the 5, 25, 50, 75 and 95 percent points of the true
# probability, the first row reaching each.
truth_rows <- function(truth)
  vapply(c(0.05, 0.25, 0.5, 0.75, 0.95), function(q) which.min(abs(truth - quantile(truth, q, type = 1L))), 1L)

# Bulk ESS of the mean expected value and of it at the five truth rows, for
# the flip report; draws as iterations x chains.
ev_ess <- function(fit, truth) {
  ev <- extract(fit, "ev", combine_chains = FALSE)
  rows <- truth_rows(truth)
  out <- list(ess_ev_mean = posterior::ess_bulk(apply(ev, c(2L, 3L), mean)))
  for (i in seq_along(rows)) {
    tag <- sprintf("q%02d", c(5L, 25L, 50L, 75L, 95L)[i])
    out[[paste0("ess_ev_", tag)]] <- posterior::ess_bulk(ev[rows[i], , ])
    out[[paste0("truth_", tag)]] <- truth[rows[i]]
  }
  out
}

# Fails unless warmup's adaptation agrees between the arms and the first
# sampling draw differs: the move ran in the on arm.
check_move_ran <- function(spec, seed, warmup) {
  on <- fit_cell(spec, "on", seed, warmup, warmup + 1L)
  off <- fit_cell(spec, "off", seed, warmup, warmup + 1L)
  same_adaptation <- identical(on$adaptation$step_size, off$adaptation$step_size)
  first <- function(fit) fit$parametric[, 1L, , drop = TRUE]
  moved <- !identical(first(on), first(off))
  if (!same_adaptation || !moved)
    stop(sprintf("cell %s seed %d: the move did not run as asked (adaptation equal %s, first draw moved %s)",
                 spec$cell, seed, same_adaptation, moved))
  invisible(TRUE)
}

summarize_fit <- function(spec, arm, seed, fit, wall) {
  ranef <- extract(fit, "ranef", combine_chains = FALSE)
  Sigma <- extract(fit, "Sigma", combine_chains = FALSE)
  level <- function(f, k = 1L) colMeans(ranef[[f]][k, , , , drop = TRUE])
  row <- list(cell = spec$cell, arm = arm, seed = seed, noise = spec$noise)
  for (f in names(ranef)) {
    lv <- level(f)
    row[[paste0("rhat_level_", f)]] <- split_rhat(lv)
    row[[paste0("level_", f)]] <- mean(lv)
    row[[paste0("log_sd_", f)]] <- mean(log(sqrt(Sigma[[f]][1L, 1L, , ])))
    if (dim(ranef[[f]])[1L] > 1L) {
      slope <- level(f, 2L)
      row[[paste0("rhat_slope_", f)]] <- split_rhat(slope)
      row[[paste0("slope_", f)]] <- mean(slope)
    }
  }
  fixef <- extract(fit, "fixef", combine_chains = TRUE)
  for (k in rownames(fixef)) row[[paste0("fixef_", make.names(k))]] <- mean(fixef[k, ])
  row$sigma <- if (spec$kind == "binary") NA_real_ else mean(extract(fit, "sigma"))
  row$bart_mean <- mean(extract(fit, "indiv.bart"))
  row$ev_mean <- mean(extract(fit, "ev"))
  if (spec$kind == "binary") row <- c(row, ev_ess(fit, attr(spec$data, "truth")))
  row$wall <- wall
  row$library <- dirname(find.package("stan4bart"))
  row$version <- as.character(packageVersion("stan4bart"))
  as.data.frame(row, stringsAsFactors = FALSE)
}

one_fit <- function(spec, arm, seed, warmup, iter) {
  start <- proc.time()[["elapsed"]]
  fit <- fit_cell(spec, arm, seed, warmup, iter)
  summarize_fit(spec, arm, seed, fit, proc.time()[["elapsed"]] - start)
}

append_rows <- function(rows, outfile) {
  exists <- file.exists(outfile)
  if (exists) {
    old <- utils::read.csv(outfile, stringsAsFactors = FALSE)
    for (column in setdiff(names(rows), names(old))) old[[column]] <- NA
    for (column in setdiff(names(old), names(rows))) rows[[column]] <- NA
    rows <- rbind(old, rows[names(old)])
  }
  utils::write.csv(rows, outfile, row.names = FALSE)
}

over_bar <- function(rows) {
  rhat <- rows[startsWith(names(rows), "rhat_level_")]
  rowSums(is.na(rhat) | rhat > RHAT_BAR) > 0L
}

run_cell <- function(cell, arm, seeds, outfile, warmup = 1000L, iter = 5000L, stop_rule = TRUE) {
  stopifnot(arm %in% c("on", "off"))
  spec <- parse_cell(cell)
  check_move_ran(spec, seeds[1L], warmup)
  stop_rule <- stop_rule && arm == "on" && cell != "primary-0.5"
  over <- 0L
  for (pair in split(seeds, ceiling(seq_along(seeds) / FITS_AT_ONCE))) {
    rows <- mclapply(pair, function(s) one_fit(spec, arm, s, warmup, iter), mc.cores = FITS_AT_ONCE,
                     mc.preschedule = FALSE)
    failed <- !vapply(rows, is.data.frame, NA)
    if (any(failed)) stop("cell ", cell, " seeds ", paste(pair[failed], collapse = " "), ": ",
                          paste(unlist(rows[failed]), collapse = "; "))
    rows <- do.call(rbind, rows)
    append_rows(rows, outfile)
    over <- over + sum(over_bar(rows))
    cat(sprintf("%s %s seeds %s: R-hat %s; over %.2f so far %d\n", cell, arm, paste(pair, collapse = ","),
                paste(sprintf("%.4f", unlist(rows[startsWith(names(rows), "rhat_level_")])), collapse = " "),
                RHAT_BAR, over))
    if (stop_rule && over > MAX_OVER) {
      cat(sprintf("%s %s: FAILED at its fit %d over %.2f\n", cell, arm, over, RHAT_BAR))
      break
    }
  }
}

summarize_runs <- function(files) {
  # files may carry different columns (a mutant's beside the off arm's)
  xs <- lapply(files, utils::read.csv, stringsAsFactors = FALSE)
  columns <- unique(unlist(lapply(xs, names)))
  rows <- do.call(rbind, lapply(xs, function(x) {
    for (column in setdiff(columns, names(x))) x[[column]] <- NA
    x[columns]
  }))
  levels <- grep("^rhat_level_", names(rows), value = TRUE)
  cat(sprintf("%-14s %-4s %-14s %5s %6s %8s\n", "cell", "arm", "quantity", "fits", "over", "max"))
  counts <- list()
  for (cell in unique(rows$cell)) for (arm in c("on", "off")) {
    x <- rows[rows$cell == cell & rows$arm == arm, , drop = FALSE]
    if (!nrow(x)) next
    for (q in levels) {
      r <- x[[q]]
      if (all(is.na(r))) next
      over <- sum(is.na(r) | r > RHAT_BAR)
      counts[[paste(cell, arm, q)]] <- c(over = over, fits = length(r))
      cat(sprintf("%-14s %-4s %-14s %5d %6d %8.4f%s\n", cell, arm, sub("^rhat_level_", "", q), length(r), over,
                  max(r, na.rm = TRUE),
                  if (arm == "on" && over > MAX_OVER * length(r) / 100) "  over the bar" else ""))
    }
  }
  cat("\nscope cells, on worse than off (one-sided Fisher):\n")
  for (cell in setdiff(unique(rows$cell), grep("^primary", unique(rows$cell), value = TRUE))) for (q in levels) {
    on <- counts[[paste(cell, "on", q)]]
    off <- counts[[paste(cell, "off", q)]]
    if (is.null(on) || is.null(off)) next
    table <- matrix(c(on[["over"]], on[["fits"]] - on[["over"]], off[["over"]], off[["fits"]] - off[["over"]]), 2L)
    p <- stats::fisher.test(table, alternative = "greater")$p.value
    cat(sprintf("  %-14s %-12s on %d/%d off %d/%d p = %.3g%s\n", cell, sub("^rhat_level_", "", q), on[["over"]],
                on[["fits"]], off[["over"]], off[["fits"]], p, if (p < 0.05) "  WORSE ON" else ""))
  }
  primary <- rows[rows$cell == "primary-0.5", , drop = FALSE]
  if (all(c("on", "off") %in% primary$arm)) {
    cat("\nprimary-0.5, on against off, per-fit posterior means (Welch z):\n")
    summaries <- grep("^(fixef_|log_sd_|level_|sigma$|bart_mean$|ev_mean$)", names(primary), value = TRUE)
    # columns another cell added are missing here
    summaries <- summaries[vapply(summaries, function(s) all(is.finite(primary[[s]])), NA)]
    worst <- 0
    for (s in summaries) {
      on <- primary[[s]][primary$arm == "on"]
      off <- primary[[s]][primary$arm == "off"]
      z <- (mean(on) - mean(off)) / sqrt(stats::var(on) / length(on) + stats::var(off) / length(off))
      worst <- max(worst, abs(z))
      cat(sprintf("  %-18s on %10.5f off %10.5f  z = %6.2f%s\n", s, mean(on), mean(off), z,
                  if (abs(z) > Z_BAR) "  FAIL" else ""))
    }
    cat(sprintf("  max |z| = %.2f: %s\n", worst, if (worst > Z_BAR) "FAIL" else "pass"))
  }
}

smoke <- function(outfile) {
  for (cell in c("primary-0.5", "binary", "binary-logit", "slopes-0.1", "factors-0.1"))
    for (arm in c("on", "off")) run_cell(cell, arm, 1:2, outfile, warmup = 30L, iter = 60L, stop_rule = FALSE)
  summarize_runs(outfile)
}

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1L] else ""
  if (mode == "run") {
    if (length(args) < 4L) stop("run needs <cell> <on|off> <seeds> [outfile.csv]")
    outfile <- if (length(args) >= 5L) args[5L] else sprintf("bench-level-%s-%s.csv", args[2L], args[3L])
    run_cell(args[2L], args[3L], as.integer(eval(parse(text = args[4L]))), outfile)
  } else if (mode == "summarize") {
    summarize_runs(args[-1L])
  } else if (mode == "smoke") {
    smoke(if (length(args) >= 2L) args[2L] else tempfile(fileext = ".csv"))
  } else {
    stop("usage: bench-level.R run <cell> <on|off> <seeds> [outfile.csv] | summarize <file.csv> ... | smoke [outfile.csv]")
  }
}
