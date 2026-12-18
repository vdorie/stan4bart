#!/usr/bin/env Rscript
# Simulation-based calibration of stan4bart's binary fits, logit and probit
# (docs/plans/logistic-family.md, "Against a reference (S2, benchmarks)"; Talts
# et al. 2018, Theorem 1 and Algorithm 1, the ranks thinned to the effective
# sample size; Modrak et al. 2023 for the data log-likelihood as a test
# quantity).
#
# Design, fixed across replicates: n 100 (generate's n enlarges it; the plan's
# enlarged arm is n 400), 10 groups of n / 10 rows, one fixed
# covariate x (normal, centered, so the forest takes no level from it) and a
# forest on three uniform columns, 20 trees. The model:
#   y ~ bart(w1 + w2 + w3) + x + (1 | g), family binomial (logit or probit),
# with stan4bart's priors: beta ~ N(0, (2.5 / sd(x))^2), the group sd ~
# Gamma(1, 1) (decov(1, 1, 1, 1) on one intercept at dispersion 1), the
# intercepts N(0, sd^2), and the forest's prior from the spec stan4bart builds
# (its fit's sampler: the leaf prior with k drawn from chi(1.5, 2)), drawn by
# dbarts' prior-predictive machinery with k returned. With k drawn, dbarts'
# collapsed rescaling move runs. The level move runs, as in a default fit.
#
# Test quantities (11): beta, the log group sd, log k, the intercepts of
# groups 1 and 2, the intercepts' mean, the forest's fit f at rows 1 and 2, the
# mean of f, the Bernoulli log-likelihood of y, and the log-odds (or probit
# index) at row 1, f + x beta + b. The plan lists ten and counts 11; the
# eleventh is the linear predictor a user predicts from.
#
# Fit: one chain, warmup 500, KEPT0 kept draws (SBC_KEPT0, default 1000); the
# run is refit longer at the same seed until the minimum bulk ESS over the 11
# quantities exceeds 99 (at most SBC_KEPT_MAX kept draws, default 64000; a
# replicate that ends short is flagged and kept), then thinned to L = 99 draws
# at a spacing of ceiling(N / min ESS), the last 99 at that spacing.
#
# Pass rule, per arm and quantity: a chi-square test of the ranks (0 to 99) in
# 20 bins of 5, every p above 0.001 / 22 (Bonferroni over 11 quantities and 2
# arms). The bins are reported against Talts' 99 percent binomial band.
#
# Mutants (mutant-build), each built into a library of its own and run on the
# arm's data with SBC_LABEL naming it; each must fail:
#   i    dbarts' augmentation draw skipped on every other sweep (the trees read
#        Polya-Gamma latents drawn before the parametric step moved eta)
#   ii   the hook hands the parametric part the previous draw's forest fit
#   iii  the forest run as probit under a logit parametric step
#
# Usage:
#   Rscript benchmarks/R/sbc-binary.R generate <logit|probit> <N> <data.rds> [seed [n]]   (seed 1 logit, 2 probit; n 100)
#   Rscript benchmarks/R/sbc-binary.R fit <data.rds> <first> <last> <ranks.csv>
#   Rscript benchmarks/R/sbc-binary.R summarize <ranks.csv> [...] [--pdf file.pdf]
#   Rscript benchmarks/R/sbc-binary.R mutant-build <i|ii|iii> <dbarts-src> <stan4bart-src> <lib>
#   Rscript benchmarks/R/sbc-binary.R smoke
# fit runs SBC_WORKERS replicates at once (default 2, one core each) and
# appends one row per replicate; with SBC_STOP_ON_FAIL=1 it stops once the
# arm's rows in the file fail, checked at every 100 rows: at the pass rule's
# threshold for a mutant, whose failure is the expected result, and at a tenth
# of it for an arm labeled correct*, whose pass is decided only at full N.
# SBC_LABEL tags the rows (default "correct"). With SBC_SKIP_ERRORS=1 a
# mutant's replicate whose fit ends in an error is written to <ranks.csv>.errors
# and the run goes on; a correct arm always stops on one.

suppressMessages({
  library(stan4bart)
  library(parallel)
})

N_ROWS <- 100L
N_GROUPS <- 10L
N_TREES <- 20L
WARMUP <- 500L
L_THIN <- 99L
N_BINS <- 20L
ALPHA <- 0.001 / 22
QUANTITIES <- c("beta", "log_sd", "log_k", "b1", "b2", "b_mean", "f1", "f2", "f_mean", "loglik", "eta1")

env_int <- function(name, default) {
  value <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(value) || value < 1L) stop(name, " must be a positive whole number", call. = FALSE)
  value
}

link_function <- function(link) if (identical(link, "logit")) plogis else pnorm

# log p(y | eta), summed over rows
bernoulli_loglik <- function(y, eta, link) {
  cdf <- if (identical(link, "logit")) plogis else pnorm
  sum(ifelse(y == 1, cdf(eta, log.p = TRUE), cdf(-eta, log.p = TRUE)))
}

make_design <- function(n_rows = N_ROWS, seed = 20261217L) {
  set.seed(seed)
  w <- matrix(runif(n_rows * 3L), n_rows, 3L, dimnames = list(NULL, c("w1", "w2", "w3")))
  x <- rnorm(n_rows)
  data.frame(w, x = x - mean(x), g = factor(rep_len(seq_len(N_GROUPS), n_rows)), y = rep_len(0:1, n_rows))
}

family_of <- function(link) if (identical(link, "logit")) binomial() else binomial(link = "probit")

fit_one <- function(data, link, kept, seed, warmup = WARMUP, store = "fits") {
  fam <- family_of(link)
  stan4bart(y ~ bart(w1 + w2 + w3) + x + (1 | g), data, family = fam, chains = 1L, warmup = warmup,
            iter = warmup + kept, seed = seed, cores = 1L, verbose = -1L, store = store,
            bart_args = list(n.trees = N_TREES))
}

# The forest's prior as the fit stan4bart builds runs it: n draws of k and of
# the forest at the training rows, from a private sampler on that fit's spec.
draw_forest_prior <- function(design, link, n) {
  fit <- suppressWarnings(fit_one(design, link, kept = 1L, seed = 1L, warmup = 1L, store = "trees"))
  sampler <- fit$sampler.bart
  if (!identical(sampler$model@family, if (identical(link, "logit")) "logistic" else "probit"))
    stop("the fit's forest is not ", link)
  control <- sampler$control
  control@keepTrees <- FALSE
  control@n.chains <- 1L
  control@seed <- NA_integer_
  draw <- dbarts:::dbartsSampler$new(control, sampler$model, sampler$data)
  # the predictors as the numeric matrix the engine holds: the frame less its
  # response, a factor as its 0-based codes
  frame <- model.frame(draw$data)
  frame <- frame[-attr(attr(frame, "terms"), "response")]
  xt <- do.call(cbind, lapply(frame, function(v) if (is.factor(v)) as.integer(v) - 1L else v))
  storage.mode(xt) <- "double"
  forests <- dbarts:::drawPriorForests(draw, xt, NULL, n, 1L, FALSE)
  list(f = do.call(rbind, forests$fits),
       k = vapply(forests$hyperparameters, function(h) h$k, 0),
       leaf_scale = sampler$model@leaf.scale,
       hyperprior = sampler$model@leaf.hyperprior)
}

# The forest's prior against the spec: given k, f at a row is normal with sd
# leaf.scale / k, and k / scale is chi with df degrees of freedom.
check_forest_prior <- function(prior) {
  hp <- prior$hyperprior
  df <- hp@degreesOfFreedom
  scale <- hp@scale
  z <- prior$f[, 1:5] * prior$k / prior$leaf_scale
  p_z <- vapply(seq_len(ncol(z)), function(j) suppressWarnings(ks.test(z[, j], "pnorm"))$p.value, 0)
  p_k <- suppressWarnings(ks.test((prior$k / scale)^2, "pchisq", df))$p.value
  cat(sprintf("forest prior: leaf scale %.6g, k ~ chi(%g, %g); sd of f k / leaf scale at rows 1 to 5: %s (1 expected); KS p %s; k's KS p %.3g\n",
              prior$leaf_scale, df, scale, paste(sprintf("%.3f", apply(z, 2L, sd)), collapse = " "),
              paste(sprintf("%.3g", p_z), collapse = " "), p_k))
  if (min(c(p_z, p_k)) < 1e-4) stop("the drawn forest prior does not match the spec")
  invisible(TRUE)
}

generate <- function(link, n_rep, outfile, seed = NULL, n_rows = N_ROWS) {
  link <- match.arg(link, c("logit", "probit"))
  # distinct streams per arm by default, so the arms' forests are not the
  # same draws rescaled
  if (is.null(seed)) seed <- if (link == "logit") 1L else 2L
  design <- make_design(n_rows)
  set.seed(seed)
  prior <- draw_forest_prior(design, link, n_rep)
  check_forest_prior(prior)
  x <- design$x
  beta_scale <- c(stan4bart:::coef_prior_scale(2.5, TRUE, NULL, as.matrix(x), FALSE))
  linkinv <- link_function(link)
  reps <- lapply(seq_len(n_rep), function(r) {
    f <- prior$f[r, ]
    beta <- rnorm(1L, 0, beta_scale)
    sd_g <- rgamma(1L, shape = 1, rate = 1)
    b <- rnorm(N_GROUPS, 0, sd_g)
    eta <- f + x * beta + b[design$g]
    y <- rbinom(n_rows, 1L, linkinv(eta))
    truth <- c(beta = beta, log_sd = log(sd_g), log_k = log(prior$k[r]), b1 = b[1L], b2 = b[2L],
               b_mean = mean(b), f1 = f[1L], f2 = f[2L], f_mean = mean(f),
               loglik = bernoulli_loglik(y, eta, link), eta1 = eta[1L])
    list(y = y, truth = truth)
  })
  saveRDS(list(link = link, design = design, reps = reps, beta_scale = beta_scale, seed = seed,
               leaf_scale = prior$leaf_scale, library = basename(dirname(find.package("stan4bart"))),
               date = as.character(Sys.Date())), outfile)
  cat(sprintf("generated %d %s replicates into %s; share of y = 1 per replicate, quartiles %s\n", n_rep, link,
              outfile, paste(sprintf("%.2f", quantile(vapply(reps, function(r) mean(r$y), 0))), collapse = " ")))
}

# The 11 quantities' draws, a draws x quantities matrix (one chain).
quantity_draws <- function(fit, y, link) {
  fixef <- extract(fit, "fixef", combine_chains = TRUE)
  Sigma <- extract(fit, "Sigma", combine_chains = TRUE)$g
  ranef <- extract(fit, "ranef", combine_chains = TRUE)$g
  f <- extract(fit, "indiv.bart", combine_chains = TRUE)
  eta <- f + extract(fit, "indiv.fixef", combine_chains = TRUE) + extract(fit, "indiv.ranef", combine_chains = TRUE)
  b <- matrix(ranef, nrow = dim(ranef)[2L])
  cbind(beta = fixef[1L, ], log_sd = log(sqrt(c(Sigma))), log_k = log(c(extract(fit, "k"))),
        b1 = b[1L, ], b2 = b[2L, ], b_mean = colMeans(b), f1 = f[1L, ], f2 = f[2L, ], f_mean = colMeans(f),
        loglik = apply(eta, 2L, function(e) bernoulli_loglik(y, e, link)), eta1 = eta[1L, ])
}

fit_replicate <- function(sim, r, kept0, kept_max) {
  rep <- sim$reps[[r]]
  data <- sim$design
  data$y <- rep$y
  seed <- 100000L + r
  kept <- kept0
  started <- proc.time()[["elapsed"]]
  repeat {
    fit <- suppressWarnings(fit_one(data, sim$link, kept, seed))
    draws <- quantity_draws(fit, rep$y, sim$link)
    ess <- apply(draws, 2L, function(d) posterior::ess_bulk(d))
    min_ess <- min(ess)
    if (min_ess > L_THIN || kept >= kept_max) break
    kept <- min(kept_max, as.integer(ceiling(kept * 1.25 * (L_THIN + 1) / max(min_ess, 1))))
  }
  n <- nrow(draws)
  spacing <- max(1L, min(as.integer(ceiling(n / min_ess)), n %/% L_THIN))
  idx <- n - (rev(seq_len(L_THIN)) - 1L) * spacing
  thinned <- draws[idx, , drop = FALSE]
  ranks <- vapply(QUANTITIES, function(q) {
    below <- sum(thinned[, q] < rep$truth[[q]])
    ties <- sum(thinned[, q] == rep$truth[[q]])
    below + if (ties > 0L) sample.int(ties + 1L, 1L) - 1L else 0L
  }, 1L)
  row <- data.frame(label = Sys.getenv("SBC_LABEL", "correct"), link = sim$link, rep = r, seed = seed, kept = kept,
                    min_ess = min_ess, min_ess_at = QUANTITIES[which.min(ess)], short = min_ess <= L_THIN,
                    spacing = spacing, wall = proc.time()[["elapsed"]] - started,
                    library = basename(dirname(find.package("stan4bart"))), stringsAsFactors = FALSE)
  cbind(row, as.data.frame(as.list(setNames(ranks, paste0("rank_", QUANTITIES)))))
}

append_rows <- function(rows, outfile) {
  write.table(rows, outfile, sep = ",", row.names = FALSE, col.names = !file.exists(outfile),
              append = file.exists(outfile), qmethod = "double")
}

# Per arm and quantity, the chi-square test of the ranks in N_BINS bins.
rank_tests <- function(rows) {
  out <- list()
  for (arm in unique(paste(rows$label, rows$link))) {
    x <- rows[paste(rows$label, rows$link) == arm, , drop = FALSE]
    for (q in QUANTITIES) {
      ranks <- x[[paste0("rank_", q)]]
      counts <- tabulate(ranks %/% ((L_THIN + 1L) / N_BINS) + 1L, N_BINS)
      expected <- length(ranks) / N_BINS
      stat <- sum((counts - expected)^2 / expected)
      z <- qnorm((ranks + 0.5) / (L_THIN + 1L))
      band <- qbinom(c(0.005, 0.995), length(ranks), 1 / N_BINS)
      out[[length(out) + 1L]] <- data.frame(arm = arm, quantity = q, n = length(ranks), chisq = stat,
                                            p = pchisq(stat, N_BINS - 1L, lower.tail = FALSE),
                                            bins_outside_99 = sum(counts < band[1L] | counts > band[2L]),
                                            rank_z_mean = mean(z), rank_z_sd = sd(z), stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}

summarize_files <- function(files, pdf = NULL) {
  rows <- do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
  tests <- rank_tests(rows)
  for (arm in unique(tests$arm)) {
    x <- rows[paste(rows$label, rows$link) == arm, , drop = FALSE]
    t <- tests[tests$arm == arm, , drop = FALSE]
    cat(sprintf("\n=== %s: %d replicates; kept draws median %d (max %d); min ESS median %.0f, %d short; wall per replicate median %.1f s, total %.2f core-hours\n",
                arm, nrow(x), as.integer(median(x$kept)), max(x$kept), median(x$min_ess), sum(x$short),
                median(x$wall), sum(x$wall) / 3600))
    print(data.frame(quantity = t$quantity, chisq = round(t$chisq, 1), p = signif(t$p, 3),
                     bins_outside_99 = t$bins_outside_99, rank_z_mean = round(t$rank_z_mean, 3),
                     rank_z_sd = round(t$rank_z_sd, 3), fail = t$p <= ALPHA), row.names = FALSE)
    worst <- t[which.min(t$p), ]
    failed <- any(t$p <= ALPHA)
    cat(sprintf("VERDICT sbc-binary [%s]: %s at N = %d, %d short (smallest p %.3g, %s; threshold %.3g)\n", arm,
                if (failed) "FAIL" else "PASS", nrow(x), sum(x$short), worst$p, worst$quantity, ALPHA))
    if (failed && any(x$short)) {
      # A fail is reread without the replicates that ended short of the ESS target.
      kept <- x[!x$short, , drop = FALSE]
      tk <- rank_tests(kept)
      wk <- tk[which.min(tk$p), ]
      cat(sprintf("  without the %d short replicates: %s at N = %d (smallest p %.3g, %s; %s)\n", sum(x$short),
                  if (any(tk$p <= ALPHA)) "FAIL" else "PASS", nrow(kept), wk$p, wk$quantity,
                  paste(sprintf("%s %.3g", tk$quantity[tk$p <= ALPHA], tk$p[tk$p <= ALPHA]), collapse = ", ")))
    }
  }
  if (!is.null(pdf)) {
    grDevices::pdf(pdf, width = 11, height = 8.5)
    for (arm in unique(tests$arm)) {
      x <- rows[paste(rows$label, rows$link) == arm, , drop = FALSE]
      band <- qbinom(c(0.005, 0.5, 0.995), nrow(x), 1 / N_BINS)
      graphics::par(mfrow = c(3L, 4L), oma = c(0, 0, 2, 0))
      for (q in QUANTITIES) {
        counts <- tabulate(x[[paste0("rank_", q)]] %/% ((L_THIN + 1L) / N_BINS) + 1L, N_BINS)
        graphics::barplot(counts, main = q, ylim = c(0, max(counts, band[3L]) * 1.1), space = 0)
        graphics::abline(h = band, lty = c(2L, 1L, 2L), col = "gray40")
      }
      graphics::mtext(sprintf("%s, N = %d, 99%% binomial band", arm, nrow(x)), outer = TRUE)
    }
    grDevices::dev.off()
    cat("wrote", pdf, "\n")
  }
  invisible(tests)
}

run_fits <- function(datafile, first, last, outfile) {
  sim <- readRDS(datafile)
  workers <- env_int("SBC_WORKERS", 2L)
  kept0 <- env_int("SBC_KEPT0", 1000L)
  kept_max <- env_int("SBC_KEPT_MAX", 64000L)
  stop_on_fail <- identical(Sys.getenv("SBC_STOP_ON_FAIL"), "1")
  label <- Sys.getenv("SBC_LABEL", "correct")
  stop_alpha <- if (startsWith(label, "correct")) ALPHA / 10 else ALPHA
  # a mutant's fit that ends in an error is an outcome to count, not a stop
  skip_errors <- identical(Sys.getenv("SBC_SKIP_ERRORS"), "1") && !startsWith(label, "correct")
  checked <- 0L
  for (batch in split(first:last, ceiling(seq_along(first:last) / workers))) {
    rows <- mclapply(batch, function(r) {
      set.seed(r)
      fit_replicate(sim, r, kept0, kept_max)
    }, mc.cores = workers, mc.preschedule = FALSE)
    failed <- !vapply(rows, is.data.frame, NA)
    if (any(failed)) {
      message_text <- vapply(rows[failed], function(e) paste(as.character(e), collapse = " "), "")
      if (!skip_errors) stop("replicates ", paste(batch[failed], collapse = " "), ": ",
                             paste(message_text, collapse = "; "))
      cat(sprintf("%s %s replicate %d ended in an error, recorded in %s.errors: %s\n", label, sim$link,
                  batch[failed], outfile, message_text), sep = "")
      write.table(data.frame(label = label, link = sim$link, rep = batch[failed], error = message_text),
                  paste0(outfile, ".errors"), sep = ",", row.names = FALSE,
                  col.names = !file.exists(paste0(outfile, ".errors")),
                  append = file.exists(paste0(outfile, ".errors")), qmethod = "double")
      if (all(failed)) next
    }
    rows <- do.call(rbind, rows[!failed])
    append_rows(rows, outfile)
    cat(sprintf("%s %s replicates %s: kept %s, min ESS %s, wall %s\n", label, sim$link,
                paste(rows$rep, collapse = ","), paste(rows$kept, collapse = ","),
                paste(round(rows$min_ess), collapse = ","), paste(round(rows$wall, 1), collapse = ",")))
    if (stop_on_fail) {
      all_rows <- utils::read.csv(outfile, stringsAsFactors = FALSE)
      mine <- all_rows[all_rows$label == label & all_rows$link == sim$link, , drop = FALSE]
      if (nrow(mine) %/% 100L > checked) {
        checked <- nrow(mine) %/% 100L
        tests <- rank_tests(mine)
        if (any(tests$p <= stop_alpha)) {
          worst <- tests[which.min(tests$p), ]
          cat(sprintf("STOP %s %s: fails at N = %d (%s p %.3g, rank-normal mean %.3f sd %.3f)\n", label, sim$link,
                      nrow(mine), worst$quantity, worst$p, worst$rank_z_mean, worst$rank_z_sd))
          break
        }
      }
    }
  }
}

# The mutants as source edits, each anchor required to match exactly once.
MUTANTS <- list(
  i = list(package = "dbarts", file = "src/bartcore/chain.hpp",
           from = "drawAugmentation(true);",
           to = "if (iteration % 2 == 0) drawAugmentation(true);"),
  ii = list(package = "stan4bart", file = "src/init.cpp",
            from = "      handOff(sampler, chain, fit, draw->latents);",
            to = paste(
              "      static std::vector<std::vector<double> > previousFits(64);",
              "      std::vector<double>& previousFit(previousFits[draw->chainIndex % 64]);",
              "      if (draw->drawIndex == 0 || previousFit.size() != n) previousFit.assign(fit, fit + n);",
              "      handOff(sampler, chain, previousFit.data(), draw->latents);",
              "      previousFit.assign(fit, fit + n);", sep = "\n")),
  iii = list(package = "stan4bart", file = "R/stan4bart_fit.R",
             from = 'else if (family$link == "logit") "logistic" else "probit"',
             to = 'else if (family$link == "logit") "probit" else "probit"'))

install_package <- function(dir, lib) {
  r_libs <- paste(c(lib, Sys.getenv("R_LIBS")), collapse = .Platform$path.sep)
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--preclean", "-l", shQuote(lib), shQuote(dir)),
                    env = paste0("R_LIBS=", r_libs))
  if (status != 0L) stop("R CMD INSTALL of ", dir, " failed with status ", status)
}

mutant_build <- function(name, dbarts_src, stan4bart_src, lib) {
  mutant <- MUTANTS[[name]]
  if (is.null(mutant)) stop("unknown mutant '", name, "'; one of ", paste(names(MUTANTS), collapse = ", "))
  dir.create(lib, showWarnings = FALSE, recursive = TRUE)
  work <- tempfile("sbc-mutant-")
  dir.create(work)
  src <- c(dbarts = dbarts_src, stan4bart = stan4bart_src)
  copy <- file.path(work, mutant$package)
  dir.create(copy)
  file.copy(list.files(src[[mutant$package]], all.files = TRUE, full.names = TRUE, no.. = TRUE), copy,
            recursive = TRUE)
  path <- file.path(copy, mutant$file)
  text <- paste(readLines(path, warn = FALSE), collapse = "\n")
  hits <- gregexpr(mutant$from, text, fixed = TRUE)[[1L]]
  if (length(hits) != 1L || hits[1L] < 0L)
    stop("mutant ", name, ": the anchor matches ", sum(hits > 0L), " times in ", mutant$file)
  writeLines(sub(mutant$from, mutant$to, text, fixed = TRUE), path)
  cat(sprintf("mutant %s: %s edited\n", name, mutant$file))
  if (mutant$package == "dbarts") {
    install_package(copy, lib)
    install_package(stan4bart_src, lib)
  } else {
    install_package(copy, lib)
  }
  cat(sprintf("mutant %s installed in %s\n", name, lib))
}

smoke <- function() {
  dir <- file.path(tempdir(), "sbc-smoke")
  dir.create(dir, showWarnings = FALSE)
  Sys.setenv(SBC_KEPT0 = "200", SBC_KEPT_MAX = "400", SBC_WORKERS = "2")
  out <- file.path(dir, "ranks.csv")
  for (link in c("logit", "probit")) {
    datafile <- file.path(dir, sprintf("%s.rds", link))
    generate(link, 200L, datafile)
    run_fits(datafile, 1L, 4L, out)
  }
  summarize_files(out)
}

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1L] else ""
  if (mode == "generate") {
    if (length(args) < 4L) stop("generate needs <logit|probit> <N> <data.rds> [seed [n]]")
    seed <- if (length(args) >= 5L && args[5L] != "NA") as.integer(args[5L]) else NULL
    generate(args[2L], as.integer(args[3L]), args[4L], seed, if (length(args) >= 6L) as.integer(args[6L]) else N_ROWS)
  } else if (mode == "fit") {
    if (length(args) < 5L) stop("fit needs <data.rds> <first> <last> <ranks.csv>")
    run_fits(args[2L], as.integer(args[3L]), as.integer(args[4L]), args[5L])
  } else if (mode == "summarize") {
    pdf <- NULL
    at <- match("--pdf", args)
    if (!is.na(at)) {
      pdf <- args[at + 1L]
      args <- args[-c(at, at + 1L)]
    }
    summarize_files(args[-1L], pdf)
  } else if (mode == "mutant-build") {
    if (length(args) < 5L) stop("mutant-build needs <i|ii|iii> <dbarts-src> <stan4bart-src> <lib>")
    mutant_build(args[2L], args[3L], args[4L], args[5L])
  } else if (mode == "smoke") {
    smoke()
  } else {
    stop("usage: sbc-binary.R generate | fit | summarize | mutant-build | smoke (see the header)")
  }
}
