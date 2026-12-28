if (FALSE) getSigma <- function(cnms, samples) {
  thetas <- samples[grep("^theta_L", rownames(samples)),,drop = FALSE]
  nc <- sapply(cnms, FUN = length)
  nms <- names(cnms)
  Sigma <- apply(thetas, 2L, function(theta) mkVarCorr(sc = 1, cnms, nc, theta, nms))
  Sigmas <- lapply(seq_along(Sigma[[1L]]), function(j) {
    raw <- sapply(Sigma, function(Sigma.i) Sigma.i[[j]])
    array(raw, c(NROW(Sigma[[1L]][[j]]), NCOL(Sigma[[1L]][[j]]), length(Sigma)),
          dimnames = list(rownames(Sigma[[1L]][[j]]), colnames(Sigma[[1L]][[j]]), NULL))
  })
  names(Sigmas) <- names(Sigma[[1L]])
  Sigmas
}

if (FALSE) getFixef <- function(samples)
  samples[grep("^(?:beta|gamma)\\.", rownames(samples), perl = TRUE),,drop = FALSE]

if (FALSE) getRanef <- function(group, samples) {
  ranef <- samples[grep("^b\\.", rownames(samples)),,drop = FALSE]
  numGroupingFactors <- length(group$cnms)
  numRanefPerGroupingFactor <- unname(sapply(group$cnms, length))
  
  res <- lapply(seq_len(numGroupingFactors), function(j) {
    ranef.group <- ranef[seq.int(group$Gp[j] + 1L, group$Gp[j + 1L]),,drop = FALSE]
    array(ranef.group, c(numRanefPerGroupingFactor[j], nrow(ranef.group) %/% numRanefPerGroupingFactor[j], ncol(ranef.group)),
          dimnames = list(group$cnms[[j]], levels(group$flist[[j]]), NULL))
  })
  names(res) <- names(group$cnms)
  res
}

# Whether the user's offset replaces a part of the model, "fixef", "ranef" or
# "bart", in place of being added to all of them. Without an offset the type
# says nothing.
offset_replaces <- function(object, part)
  length(object$offset) > 0L &&
    object$offset_type %in% c(part, if (part != "bart") "parametric")

# The model a fit samples, of what stan4bart() has parsed: without the parts its
# offset replaces, whose place in the linear predictor the offset takes. Where
# the BART part is what is replaced it stays, since its sampler drives the
# loop, and 'offset_type' stays "bart"; else the offset is one that is added,
# which is none where it is zero on every row.
sampled_model <- function(object) {
  if (offset_replaces(object, "fixef")) {
    object$X <- object$X[, 0L, drop = FALSE]
    object$X_means <- object$X_means[0L]
  }
  if (offset_replaces(object, "ranef")) object$reTrms <- list()
  if (!offset_replaces(object, "bart")) {
    object$offset_type <- "default"
    if (all(object$offset == 0)) object$offset <- double()
  }
  object
}

# one whole positive cut count per column of 'x', the BART design, from one count, one
# per column, or counts by name as dbarts reads them, a .default for the rest
resolve_n_cuts <- function(n.cuts, x)
{
  n.cols <- ncol(x)
  if (!is.null(names(n.cuts))) {
    if (!is.numeric(n.cuts) || !all(is.finite(n.cuts)) || any(n.cuts < 1) ||
        any(n.cuts > .Machine$integer.max) || any(n.cuts != round(n.cuts)))
      stop("'n.cuts' must contain only positive integers", call. = FALSE)
    n.cuts <- dbarts_internal("readCutCounts")(n.cuts, x)
  }
  if (!is.numeric(n.cuts) || !all(is.finite(n.cuts)) ||
      !(length(n.cuts) %in% c(1L, n.cols)) ||
      any(n.cuts < 1) || any(n.cuts > .Machine$integer.max) || any(n.cuts != round(n.cuts)))
    stop("'n.cuts' must be one positive whole number, or one per BART column", call. = FALSE)
  rep_len(as.integer(n.cuts), n.cols)
}

# 'rngKind' and 'rngNormalKind' were dbartsControl formals in 0.0-13
rng_removed_hint <- function(unknown) {
  if (!any(c("rngKind", "rngNormalKind") %in% unknown)) return("")
  paste0("; 'rngKind' and 'rngNormalKind' were removed: every chain runs its own generator, ",
         "and 'seed' (or set.seed() before the fit, when unseeded) makes a run reproducible")
}

# an entry of bart_args or stan_args without a name gives no argument, and would be dropped
# by the name checks that follow, as though it had been honored
check_bart_args_named <- function(bart_args, arg = "bart_args") {
  if (length(bart_args) > 0L &&
      (is.null(names(bart_args)) || !all(nzchar(names(bart_args)))))
    stop("every element of '", arg, "' must be named for the argument it gives", call. = FALSE)
  invisible(NULL)
}

# bart_args as a named list: NULL is none, and a named vector such as c(n.cuts = 20)
# gives its elements, as a list would
as_bart_args <- function(bart_args) {
  bart_args <- as.list(bart_args)
  check_bart_args_named(bart_args)
  bart_args
}

# The dbartsControl names both stan4bart() and mvbart() refuse in bart_args, each with
# the reason it cannot apply, 'who' naming the function. Each function sets the rest
# of its own names in a table passed as 'own', a named character vector of reasons.
# The first name given that is refused stops the call, naming
# where the setting lives, rather than being overridden or dropped without a word.
# keepTrainingFits and keepFits are refused because neither function can run without
# the fits it reads. The test-fit cutoff routes a chain's test fit to threads beyond
# one per chain, and neither function gives a sampler more threads than chains. The
# sparse threshold and the grow-from-root cap are settings of paths neither function
# takes.
refuse_bart_args <- function(bart_args, who, own = character())
{
  shared <- c(
    updateState = paste0(who, " keeps each sampler's state itself"),
    keepTrainingFits = paste0(who, " reads each sampler's fits, so they are always kept"),
    keepFits = paste0(who, " reads each sampler's fits, so they are always kept"),
    categoricalExhaustiveCap = paste0("only the grow-from-root scan reads it, and ",
                                      who, " never runs one"),
    testFitParallelCutoff = paste0("it routes a chain's test fit to threads beyond one per chain, and ",
                                   who, " runs no more threads than chains"),
    sparseDensityThreshold = paste0("it lays out a sparse design, and ", who,
                                    " builds dense ones"))
  reasons <- c(own, shared)
  refused <- intersect(names(bart_args), names(reasons))
  if (length(refused) > 0L)
    stop("bart_args cannot set '", refused[1L], "'; ", reasons[[refused[1L]]], call. = FALSE)
  invisible(NULL)
}

# dbarts's own refusal of a leaf prior object given with the k shorthand, worded as
# dbarts words it so that stan4bart() and mvbart() refuse it alike
refuse_k_with_leaf_prior <- function(bart_args)
{
  if (!is.null(bart_args[["k"]]) && !is.null(bart_args[["leaf.prior"]]))
    stop("'leaf.prior' cannot be combined with 'k': supply the prior either as an object ",
         "or through its shorthand arguments, not both", call. = FALSE)
  invisible(NULL)
}

# A fit's chains, every one in one dbarts sampler that runs them on its own
# threads: the parametric step and the hand-off run on the chain's thread,
# inside the sampler's run (init.cpp). Returns one list per chain, with the
# sampler's stored state of every chain as attribute "bart.state" when the
# trees are kept.
stan4bart_fit_chains <- function(control.bart, data.bart, model.bart, data.stan, control.stan, control.common)
{
  # chain 1's parametric seed is drawn first and the sampler's chain seeds
  # next, chain 1's first, as a one-chain fit draws them, so chain 1 is the
  # one-chain fit; every other chain's parametric seed derives from chain 1's
  # and the chain's number (chainSeed, init.cpp)
  control.stan$seed <- sample.int(.Machine$integer.max, 1L)

  # a verbose control prints the bart initial summary during creation
  if (control.common$verbose > 0L) control.bart@verbose <- TRUE
  # dbarts.h carries no creation entry: the sampler is built here, from the
  # triple dbartsSpec resolved, and the C++ reads the handle out of the
  # object's own external pointer. The object has to outlive the handle, which
  # C_stan4bart_create pins in its own pointer's protection slot.
  sampler.bart <- new("dbartsSampler", control.bart, model.bart, data.bart)
  # the one response range every chain shares goes on before the C++ takes
  # the sampler, which holds it from then on
  if (!is.null(control.common$range_bart))
    install_bart_range(sampler.bart, control.common$range_bart)
  sampler <- .Call(C_stan4bart_create, sampler.bart$getPointer(), control.bart,
                   data.stan, control.stan, control.common)
  if (control.common$verbose > 0L)
    .Call(C_stan4bart_printInitialSummary, sampler)
  n_chains <- control.bart@n.chains
  results <- lapply(seq_len(n_chains), function(chain) list())
  if (control.common$warmup > 0L) {
    warmup_runs <- .Call(C_stan4bart_run, sampler, control.common$warmup, TRUE)
    for (chain in seq_len(n_chains)) {
      warmup_run <- warmup_runs[[chain]]
      if (isTRUE(control.common$save_warmup)) {
        # opt-in: keep the full per-draw warmup, historical behavior
        results[[chain]]$warmup <- warmup_run
      } else if (!is.null(warmup_run$parametric)) {
        # default: a thinned trace of the monitored scalars (parametric rows +
        # BART sigma) plus a warmup-end snapshot; the n x warmup bart_train
        # block is discarded. k thins to ~50-100 surviving rows. Slot names
        # avoid the "warmup" prefix so `$warmup` cannot partial-match them.
        n_warmup <- dim(warmup_run$parametric)[2L]
        keep_cols <- seq.int(1L, n_warmup, by = ceiling(n_warmup / 100))
        results[[chain]]$trace <- list(
          parametric = warmup_run$parametric[, keep_cols, drop = FALSE],
          sigma = if (!is.null(warmup_run$bart$sigma)) warmup_run$bart$sigma[keep_cols] else NULL)
        results[[chain]]$snapshot <- warmup_run$parametric[, n_warmup]
      }
    }
    rm(warmup_runs, warmup_run)
  }
  .Call(C_stan4bart_disengageAdaptation, sampler)
  # Frozen tuning summaries, captured at the adaptation freeze, and the
  # cumulative leapfrog eval counts at the warmup/sampling boundary;
  # differenced after the sampling run below, the counts give mean leapfrog per
  # transition per phase (the runtime diagnostic,
  # docs/plans/walnuts-warmup.md C0). Draw-neutral.
  adaptation <- if (control.common$warmup > 0L) .Call(C_stan4bart_getAdaptationInfo, sampler)
  evals_warmup <- .Call(C_stan4bart_getEvalCount, sampler)
  sample_runs <- .Call(C_stan4bart_run, sampler, control.common$iter - control.common$warmup, FALSE)
  evals_total <- .Call(C_stan4bart_getEvalCount, sampler)
  n_sample <- control.common$iter - control.common$warmup
  for (chain in seq_len(n_chains)) {
    if (!is.null(adaptation)) {
      results[[chain]]$adaptation <- adaptation[[chain]]
      # per parametric TRANSITION, not per sweep: sampling runs
      # control.stan$skip transitions per sweep, so the sweep count alone would
      # scale the diagnostic by skip. Warmup runs one per sweep at any skip, so
      # its divisor is the sweep count.
      results[[chain]]$adaptation$mean_leapfrog <-
        if (n_sample > 0L) (evals_total[chain] - evals_warmup[chain]) / (n_sample * control.stan$skip) else NA_real_
      results[[chain]]$adaptation$mean_leapfrog_warmup <- evals_warmup[chain] / control.common$warmup
    }
    results[[chain]]$sample <- sample_runs[[chain]]
  }

  # predictions from a restored sampler arrive on the original response
  # scale (the state carries the fit's transform), so only the state exports:
  # the sampler that ran holds the fit's sweep hook, and its engine goes with
  # the fit's handle
  if (control.bart@keepTrees) {
    sampler.bart$storeState()
    attr(results, "bart.state") <- sampler.bart$state
  }

  results
}

# Whether a move beside the parametric sampler runs, from its option
# 'stan4bart.<name>', which is for measuring what the move buys.
move_is_on <- function(name)
{
  option <- paste0("stan4bart.", name)
  value <- getOption(option, TRUE)
  if (!is.logical(value) || length(value) != 1L || is.na(value))
    stop("option '", option, "' must be TRUE or FALSE")
  value
}

# The value of a count option that only tests set: 0 when it is unset, else
# one positive whole number.
test_option_count <- function(name)
{
  value <- getOption(name)
  if (is.null(value)) return(0L)
  if (!is.numeric(value) || length(value) != 1L || is.na(value) || value < 1 || value != round(value))
    stop("option '", name, "' must be a positive whole number")
  as.integer(value)
}

# The NUTS control vocabulary that the WALNUTS sampler accepts-but-ignores
# (docs/design/walnuts.md): parsed into StanControl at the C++ level
# (src/parametric_control.cpp) for accept-but-ignore source compatibility,
# but never consumed by WalnutsSampler. init_r IS still consumed (it sizes
# WALNUTS' uniform initial-position radius) and is deliberately excluded
# here; adapt_delta is consumed too (it maps to WALNUTS' step-size
# acceptance-rate target) and is likewise excluded, as is max_energy_error, which
# was never one of Stan's; skip/seed are loop-level and excluded as well.
ignored_nuts_args <- c("adapt_gamma", "adapt_kappa", "adapt_t0",
                       "adapt_init_buffer", "adapt_term_buffer", "adapt_window",
                       "stepsize", "stepsize_jitter", "max_treedepth")

warn_ignored_nuts_args <- function(stan_args) {
  ignored <- intersect(names(stan_args), ignored_nuts_args)
  if (length(ignored) > 0L) {
    warning(paste0(sprintf(
      "'%s' is ignored by the gradient-based sampler and is deprecated; it will be removed in a future release",
      ignored), collapse = "\n"), call. = FALSE)
  }
}

# A coefficient prior's scales as the parametric sampler takes them: an
# autoscaled prior is stated in units of the response, for a continuous one,
# and, without QR, per unit of its column, a column of one value counting as
# one unit.
coef_prior_scale <- function(scale, autoscale, ss, x, QR)
{
  if (autoscale) {
    if (!is.null(ss)) scale <- ss * scale
    if (!QR)
      scale <- pmax(1e-12, scale / apply(x, 2L, function(x_j) if (length(unique(x_j)) == 1L) 1 else sd(x_j)))
  }
  as.array(pmin(.Machine$double.xmax, scale))
}

# A coefficient prior, as handle_glm_prior() returns it, with the scales the
# sampler takes. Autoscaled it is the prior written, on the coefficients of a
# response and predictors each divided by its spread, which multiplies the
# scale of a coefficient by sd(y) / sd(x). Under product_normal that is
# shared among a coefficient's df factors. Under hs and hs_plus the global
# scale is a multiple of the residual standard deviation, in units of the
# response already, so the slab alone takes sd(y) and both take 1 / sd(x). An
# infinite slab stays so: times the sd of a constant response, 0, it is NaN.
autoscale_coef_prior <- function(prior, ss, x, QR)
{
  autoscaled <- prior$prior_dist > 0L && prior$prior_autoscale
  if (prior$prior_dist_name %in% c("hs", "hs_plus")) {
    prior$prior_scale <- coef_prior_scale(prior$prior_scale, autoscaled, NULL, x, QR)
    if (autoscaled && !is.null(ss) && is.finite(prior$slab_scale)) prior$slab_scale <- max(1e-12, ss * prior$slab_scale)
  } else if (prior$prior_dist_name %in% "product_normal") {
    unit <- coef_prior_scale(rep(1, ncol(x)), autoscaled, ss, x, QR)
    prior$prior_scale <- prior$prior_scale * unit^(1 / prior$prior_df)
  } else {
    prior$prior_scale <- coef_prior_scale(prior$prior_scale, autoscaled, ss, x, QR)
  }
  prior
}

# The group terms on each grouping factor, by the factor's name: (x || g) is two
# terms on g.
group_factor_terms <- function(reTrms)
  setNames(lapply(seq_along(reTrms$flist), function(i) which(attr(reTrms$flist, "assign") == i)),
           names(reTrms$flist))

# The positions in cnms of the parts of each group term of the formula, by the
# term's grouping factor: one part for each term but diag(x | g), which has one
# for each of its columns. A fit saved by 0.0-13 has a part for each term.
written_group_terms <- function(reTrms) {
  term <- reTrms$term %ORifNULL% seq_along(reTrms$cnms)
  setNames(unname(split(seq_along(term), term)), names(reTrms$cnms)[!duplicated(term)])
}

# The count of levels of each group term's grouping factor, in the order of the
# terms.
group_term_levels <- function(reTrms)
  vapply(attr(reTrms$flist, "assign"), function(i) nlevels(reTrms$flist[[i]]), 0L)

# Each group term's design, n x p: a row's entries in its level's columns of
# the term's part of Z (n x sum(p * l), a level's p columns together).
group_term_designs <- function(reTrms) {
  Z <- Matrix::t(reTrms$Zt)
  p <- lengths(reTrms$cnms, use.names = FALSE)
  l <- group_term_levels(reTrms)
  offsets <- c(0L, cumsum(p * l))
  lapply(seq_along(p), function(i) {
    columns <- offsets[i] + seq_len(p[i] * l[i])
    as.matrix(Z[, columns, drop = FALSE] %*% kronecker(rep(1, l[i]), diag(p[i])))
  })
}

# A group term's level direction: the v for which 'design' %*% v is 1 on every
# row, found by solving for the constant at lm's tolerance; NULL where no
# solution exists. An intercept column gives its unit vector, (0 + f | g) all
# ones and (0 + x | g) none, with no reading of column names. The solution is
# taken rounded to that tolerance where the rounded one solves the system no
# worse, which makes those three exact.
level_direction <- function(design) {
  residual <- function(direction) max(abs(design %*% direction - 1))
  direction <- qr.coef(qr(design, tol = 1e-7), rep(1, nrow(design)))
  direction[is.na(direction)] <- 0
  rounded <- round(direction, 7L)
  if (residual(rounded) <= residual(direction)) direction <- rounded
  if (residual(direction) > 1e-7) NULL else unname(direction)
}

# The value each column of a group term's design is read from by its covariance
# prior, 'from', and the one it is read over, 'unit'. A column that 'numeric'
# marks is read from its mean and over its standard deviation, on every row; one
# of two values as 0 and 1; and one of a single value, up to rounding, over that
# value. The intercept and a factor's columns are read as they are, from 0 and
# over 1. Reading a column from another value than 0 takes a constant off it,
# which leaves the model as it is only where the columns read from 0 hold one,
# as an intercept is and a factor's indicators add up to; elsewhere the column
# is divided alone. 'constant' is that combination of the columns read from 0,
# NULL where no column is moved.
group_column_units <- function(design, numeric) {
  p <- ncol(design)
  from <- double(p)
  unit <- rep(1, p)
  for (j in which(numeric)) {
    x <- design[, j]
    ends <- range(x)
    size <- max(abs(ends))
    if (diff(ends) <= 1e-12 * size) {
      if (size > 0) unit[j] <- size
    } else if (all(x == ends[1L] | x == ends[2L])) {
      from[j] <- ends[1L]
      unit[j] <- diff(ends)
    } else {
      from[j] <- mean(x)
      unit[j] <- sd(x)
    }
  }
  moved <- from != 0
  constant <- if (any(moved) && !all(moved)) level_direction(design[, !moved, drop = FALSE])
  if (is.null(constant)) from <- double(p)
  list(from = from, unit = unit, constant = constant)
}

# The p x p matrix that takes a group term's design to the one its covariance
# prior reads, 'design' %*% map, and so the effects the prior is stated for to
# those of the design.
group_effect_map <- function(units) {
  map <- diag(1 / units$unit, length(units$unit))
  moved <- units$from != 0
  if (any(moved)) map[!moved, moved] <- -outer(units$constant, units$from[moved] / units$unit[moved])
  map
}

# How the covariance prior reads each group term, a list for each, none for a
# model without group terms: the group_column_units() of its design, their
# 'map' and the level 'direction' of the design as read. A term whose
# 'autoscale' is FALSE, one value or one for each term, is read as it is.
group_term_readings <- function(reTrms, autoscale) {
  if (length(reTrms) == 0L || length(reTrms$flist) == 0L) return(list())
  designs <- group_term_designs(reTrms)
  unname(Map(function(design, numeric, scaled) {
    units <- group_column_units(design, numeric & scaled)
    map <- group_effect_map(units)
    c(units[c("from", "unit")], list(map = map, direction = level_direction(design %*% map)))
  }, designs, reTrms$numeric, rep_len(autoscale, length(designs))))
}

# What a warning says of predictors of standard deviations 'sds' that a prior
# reads in their own units.
own_units_clause <- function(sds) {
  several <- length(sds) > 1L
  paste0("reads ", paste(names(sds), collapse = ", "), " in ",
         if (several) "their own units, and their standard deviations are "
         else "its own units, and its standard deviation is ",
         paste(signif(sds, 2L), collapse = ", "))
}

# Each numeric column of a group slope, in a term with an intercept, for which
# 0 lies farther from the nearest value than the values are wide: the intercept
# a prior reading the columns as they are is stated for is then far outside the
# data. A column of one value has no width.
far_from_zero <- function(reTrms) {
  unlist(Map(function(design, names, numeric) {
    if (!"(Intercept)" %in% names) return(NULL)
    names[numeric & apply(design, 2L, function(x) {
      ends <- range(x)
      width <- diff(ends)
      width > 0 && max(ends[1L], -ends[2L]) > width
    })]
  }, group_term_designs(reTrms), unname(reTrms$cnms), reTrms$numeric))
}

# The two priors that can read units unasked, at the sizes that do harm, of
# those at which lme4 speaks of a predictor's scale. A 'prior' whose call wrote a
# scale and no 'autoscale' pulls the coefficient of a predictor of very small sd
# to nothing, and is only flatter at a large one; under QR = TRUE it reads
# columns that have no unit. One with no 'autoscale_given' is rstanarm's or made
# by hand, and only stan4bart's own constructor can say what it was written
# with. A covariance prior with no 'autoscale', as rstanarm's decov() makes,
# fails at either end, and where 0 is far from a predictor of a group slope. A
# 'prior' that is no list is refused by the fit.
warn_units_as_written <- function(X, reTrms, parametric) {
  prior <- parametric$prior
  if (length(X) > 0L && length(prior) > 0L && is.list(prior) && !isTRUE(parametric$QR) &&
      !isTRUE(prior$autoscale) && !isTRUE(prior$autoscale_given)) {
    sds <- apply(X, 2L, sd)
    sds <- sds[sds > 0 & sds < 1e-3]
    if (length(sds) > 0L) {
      several <- length(sds) > 1L
      name <- prior_constructor_name(prior)
      warning("'prior' ", own_units_clause(sds), ", so ",
              if (several) "their coefficients" else "its coefficient", " may be pulled to 0; rescale ",
              if (several) "them" else "it",
              if (is.null(prior$autoscale_given))
                paste0(", or write the prior in the call with stan4bart's own ", name, "(): prior = ", name,
                       "(..., autoscale = TRUE) scales it, and autoscale = FALSE keeps it as written")
              else ", or set autoscale = TRUE in the prior, or autoscale = FALSE to keep it as written",
              call. = FALSE)
    }
  }
  if (length(reTrms) > 0L && is.null(parametric$prior_covariance$autoscale)) {
    sds <- unlist(Map(function(design, names, numeric)
      setNames(apply(design, 2L, sd), names)[numeric], group_term_designs(reTrms), unname(reTrms$cnms), reTrms$numeric))
    sds <- sds[sds > 0 & !duplicated(names(sds))]
    sds <- sds[sds < 1e-3 | sds > 1e3]
    far <- unique(far_from_zero(reTrms))
    clauses <- c(
      if (length(sds) > 0L) own_units_clause(sds),
      if (length(far) > 0L)
        paste0("puts its prior on the groups' intercepts where ", paste(far, collapse = " and "),
               if (length(far) > 1L) " are" else " is", " 0, far outside the data"))
    if (length(clauses) > 0L)
      warning("'prior_covariance' ", paste(clauses, collapse = ", and "), ", so the group effects may be wrong; ",
              if (length(far) == 0L) paste0("rescale ", if (length(sds) > 1L) "them" else "it", ", or "),
              "write prior_covariance = decov() in the call",
              if (length(far) == 0L) ", since rstanarm's decov() takes no autoscale", call. = FALSE)
  }
}

# Warns where the offset that replaces the BART part looks to leave out the
# overall level, which it stands for: the response less the offset then averages
# more than one standard deviation from 0, past which the missing level
# outweighs all other variation. Rows and weights are those of the fit.
warn_offset_without_level <- function(y, offset, weights) {
  rows <- rows_in_likelihood(weights, length(y))
  residual <- (y - offset)[rows]
  w <- if (length(weights) > 0L) weights[rows] else rep(1, length(residual))
  center <- weighted.mean(residual, w)
  spread <- sqrt(weighted.mean((residual - center)^2, w))
  if (abs(center) > spread)
    warning("the response less 'offset' has a mean of ", signif(center, 2L), ", more than one standard deviation (",
            signif(spread, 2L), ") from 0; under offset_type = \"bart\" the offset must include the overall level, ",
            "or the spread of the errors or of the group effects comes out too large; add the overall level ",
            "to 'offset'", call. = FALSE)
}

# A model's random-effect structure with its design as the covariance prior
# reads it, for the initial fits by lme4: a predictor far from zero in its own
# units ends lme4's optimizer at a wrong optimum.
standard_reTrms <- function(reTrms, autoscale, readings = group_term_readings(reTrms, autoscale)) {
  maps <- lapply(readings, `[[`, "map")
  if (all(vapply(maps, function(map) identical(map, diag(nrow(map))), NA))) return(reTrms)
  by_level <- Matrix::bdiag(Map(function(map, levels) kronecker(diag(levels), map), maps, group_term_levels(reTrms)))
  reTrms$Zt <- as(as(Matrix::crossprod(by_level, reTrms$Zt), "generalMatrix"), "CsparseMatrix")
  reTrms
}

# The random-effect fields of the parametric data list, from lme4's reTrms, the
# covariance prior and its group_term_readings(), for n rows.
random_effect_data <- function(group, readings, decov, n) {
  if (length(readings) == 0L)
    return(list(t = 0L, p = integer(0), l = integer(0), q = 0L, len_theta_L = 0L,
                num_non_zero = 0L, w = double(0), v = integer(0), u = rep.int(0L, n + 1L),
                shape = double(0), scale = double(0), concentration = double(0),
                regularization = double(0), len_regularization = 0L,
                effect_map = double(0), has_level_direction = integer(0), level_direction = double(0)))
  check_reTrms(group)

  Z <- t(group$Zt)
  p <- lengths(group$cnms)
  l <- group_term_levels(group)
  t <- length(l)
  parts <- extract_sparse_parts(Z)
  directions <- lapply(readings, `[[`, "direction")
  list(t = t, p = as.array(p), l = as.array(l), q = ncol(Z),
       len_theta_L = sum(choose(p, 2), p),
       num_non_zero = length(parts$w), w = parts$w, v = parts$v - 1L, u = parts$u - 1L,
       shape = as.array(maybe_broadcast(decov$shape, t)),
       scale = as.array(maybe_broadcast(decov$scale, t)),
       concentration = as.array(maybe_broadcast(decov$concentration, sum(p[p > 1]))),
       len_regularization = sum(p > 1),
       regularization = as.array(maybe_broadcast(decov$regularization, sum(p > 1))),
       effect_map = unlist(lapply(readings, `[[`, "map")),
       has_level_direction = as.integer(!vapply(directions, is.null, logical(1L))),
       level_direction = unlist(lapply(seq_len(t), function(i)
         if (is.null(directions[[i]])) double(p[i]) else directions[[i]])))
}

stan4bart_fit <-
  function(object,
           family,
           bart_offset_init,
           sigma_init,
           range_bart,
           verbose,
           iter,
           warmup,
           skip,
           chains,
           cores,
           refresh,
           seed,
           keep_fits,
           save_warmup,
           callback,
           callbackEnv,
           stan_args,
           bart_args,
           bart_env,
           group_readings = group_term_readings(object$reTrms, stan_args$prior_covariance$autoscale))
{
  matched_call <- match.call()
  
  supported_families <- c("binomial", "gaussian")
  fam <- which(pmatch(supported_families, family$family, nomatch = 0L) == 1L)
  
  # Use the rstanarm code to be consistent about ordering, but enforce
  # explicit constraint on allowable families.
  supported_links <- supported_glm_links(supported_families[fam])
  link <- which(supported_links == family$link)
  #if (!length(link)) 
  #  stop("'link' must be one of ", paste(supported_links, collapse = ", "))
  
  if (family$family == "gaussian" && family$link != "identity")
    stop("'link' must be 'identity' if family is 'gaussian'") 
  # the response's link for the C++: 0 identity, 1 probit, 2 logit
  link_code <- match(family$link, c("identity", "probit", "logit")) - 1L
  
  
  # stan_args is the resolved parametric arguments (resolve_parametric_args),
  # defaults filled in; a NULL prior or prior_aux is the flat prior. Called
  # direct, with none, it takes the defaults.
  if (is.null(stan_args))
    stan_args <- resolve_parametric_args(list(), list())
  decov <- stan_args[["prior_covariance"]]

  x <- object$X
  y <- object$y
  data.bart   <- object$bartData
  weights     <- object$weights
  offset      <- object$offset
  group       <- object$reTrms
  # the parts the offset replaces are gone (sampled_model), but for this one
  replaces_bart <- offset_replaces(object, "bart")

  # The C++ sizes its arrays by the forest's rows and reads every other piece
  # to that length, so a piece on other rows is refused here, where it is
  # still an R error.
  n_rows <- c(nrow(x), nrow(data.bart@x), if (length(group) > 0L) ncol(group$Zt),
              if (length(weights) > 0L) length(weights), if (length(offset) > 0L) length(offset),
              length(bart_offset_init))
  if (any(n_rows != length(y)))
    stop("internal error: the response, the designs, the weights and the offset are not on the same rows")

  # What a prior takes from the response it reads on these rows alone, so that a
  # row of weight 0 has no say in the fit, whatever response it holds. Where
  # they hold fewer than two distinct values every row is read, as dbarts does,
  # with a warning, for the range it scales the response by.
  y_in <- y[rows_in_likelihood(weights, length(y))]
  n_in <- length(y_in)
  scale_from_all <- n_in < length(y) && length(unique(y_in)) < 2L
  if (scale_from_all) y_in <- y
  range_supplied <- identical(object$range.route, "supplied") && !is.null(range_bart)

  # The BART part carries the overall level, so the coefficients are of
  # predictors less their means, also where the offset stands for that part.
  x_stuff <- center_x(x, FALSE)
  xtemp <- xbar <- has_intercept <- NULL # R CMD check
  for (i in names(x_stuff)) # xtemp, xbar, has_intercept
    assign(i, x_stuff[[i]])
  nvars.fixef <- ncol(xtemp)
  
  # The coefficients' prior scale is not adjusted by the link under either
  # binary link: under logit that is rstanarm's own default, which adjusts only
  # probit's, and under probit it is the scale stan4bart has always taken.
  prior_stuff <- handle_glm_prior(
    stan_args$prior,
    nvars = nvars.fixef
  )
  # prior_{dist, mean, scale, df, dist_name, autoscale}, 
  # global_prior_df, global_prior_scale, slab_df, slab_scale
  for (name in names(prior_stuff))
    stan_args[[name]] <- prior_stuff[[name]]
  
  if (isTRUE(is.list(stan_args$prior_intercept)) && 
      isTRUE(stan_args$prior_intercept$default)) 
  {
    m_y <- 0
    if (family$family == "gaussian" && family$link == "identity") {
      if (!is.null(y)) m_y <- mean(y_in) # y can be NULL if prior_PD=TRUE
    }
    stan_args$prior_intercept$location <- m_y
  }
  prior_intercept_stuff <- handle_glm_prior(
    stan_args$prior_intercept,
    nvars = 1
  )
   # prior_{dist, mean, scale, df, dist_name, autoscale}_for_intercept
  names(prior_intercept_stuff) <- paste0(names(prior_intercept_stuff), "_for_intercept")
  for (name in names(prior_intercept_stuff))
    stan_args[[name]] <- prior_intercept_stuff[[name]]
  
  prior_aux_stuff <-
    handle_glm_prior(
      stan_args$prior_aux,
      nvars = 1
    )
  
  # prior_{dist, mean, scale, df, dist_name, autoscale}_for_aux
  names(prior_aux_stuff) <- paste0(names(prior_aux_stuff), "_for_aux")
  if (is.null(stan_args$prior_aux))
    prior_aux_stuff$prior_scale_for_aux <- Inf
  
  for (name in names(prior_aux_stuff)) 
    stan_args[[name]] <-  prior_aux_stuff[[name]]
  
  famname <- supported_families[fam]
  is_bernoulli <- famname == "binomial"
  is_gaussian <- !is_bernoulli
  is_continuous <- is_gaussian
  
  # require intercept for certain family and link combinations
  if (!has_intercept) {
    linkname <- supported_links[link]
    needs_intercept <- (!is_gaussian && linkname == "identity") ||
      # is_gamma && linkname == "inverse" ||
      (is.binomial(famname) && linkname == "log")
    if (needs_intercept)
      stop("to use this combination of family and link ", 
           "the model must have an intercept")
  }
  
  ss <- NULL
  if (is_gaussian) {
    ss <- sd(y_in)
    # A constant response fits with BART's own warning under a residual prior
    # of a stated scale. Scaled by the response's standard deviation that
    # prior has no scale, and the parametric sampler cannot start: the call
    # stops here, before a sampler exists.
    if (stan_args$prior_dist_for_aux > 0L && stan_args$prior_autoscale_for_aux && !isTRUE(ss > 0))
      stop("the response is constant: the prior on the residual standard deviation is scaled ",
           "by the response's standard deviation, which is zero; give it a scale, as in ",
           "prior_aux = exponential(1)", call. = FALSE)
    if (stan_args$prior_dist_for_intercept > 0L && stan_args$prior_autoscale_for_intercept) 
      stan_args$prior_scale_for_intercept <- ss * stan_args$prior_scale_for_intercept
    if (stan_args$prior_dist_for_aux > 0L && stan_args$prior_autoscale_for_aux)
      stan_args$prior_scale_for_aux <- ss * stan_args$prior_scale_for_aux
  }
  
  stan_args[c("prior_scale", "slab_scale")] <-
    autoscale_coef_prior(prior_stuff, ss, xtemp, stan_args$QR)[c("prior_scale", "slab_scale")]
  priors <- used_priors(stan_args, ss, xtemp, group, group_readings)
  # dbarts' warning that it reads every row is not passed on under a range the
  # user gave, which replaces the scale it speaks of (eval_bart_spec), so a
  # prior here that reads every row is said here
  if (is_gaussian && scale_from_all && range_supplied &&
      ((stan_args$prior_dist_for_aux > 0L && stan_args$prior_autoscale_for_aux) ||
       (ncol(xtemp) > 0L && stan_args$prior_dist > 0L && stan_args$prior_autoscale)))
    warning("fewer than two distinct values of the response are on rows of positive weight (", n_in,
            " of ", length(y), " rows), so the priors scaled by the response take their scale from all ",
            length(y), " rows", call. = FALSE)
  # The sampler measures each coefficient in the smaller of its prior's scale
  # and the default prior's, the latter alone under a flat prior, and, where
  # that is the default's, from beta = 0. It starts within init_r units of
  # that origin, so the units must be of the order of the posterior spread,
  # which a prior wider than the default does not bound. The default's scale
  # is stated in the basis the coefficients are sampled in, below under QR.
  # Under hs, hs_plus and product_normal the sampler draws the prior's own
  # standard normals and does not read this one.
  default_prior <- default_prior_coef_gaussian()
  default_coef_scale <-
    coef_prior_scale(rep_len(default_prior$scale, ncol(xtemp)), default_prior$autoscale,
                     ss, xtemp, stan_args$QR)
  stan_args$prior_scale_for_intercept <- 
    min(.Machine$double.xmax, stan_args$prior_scale_for_intercept)
  
  # takes coefficients on the rotated columns to those on X's; NULL without QR
  R_inv <- NULL
  if (stan_args$QR && ncol(xtemp) > 0L) {
    if (ncol(xtemp) <= 1)
      stop("'QR' can only be specified when there are multiple predictors.")
    #if (sparse)
    #  stop("'QR' and 'sparse' cannot both be TRUE.")
    cn <- colnames(xtemp)
    decomposition <- qr(xtemp)
    Q <- qr.Q(decomposition)
    if (stan_args$prior_autoscale) scale_factor <- sqrt(nrow(xtemp) - 1L)
    else scale_factor <- diag(qr.R(decomposition))[ncol(xtemp)]
    R_inv <- qr.solve(decomposition, Q) * scale_factor
    xtemp <- Q * scale_factor
    colnames(xtemp) <- cn
    xbar <- c(xbar %*% R_inv)
    # The default's scale assumes the autoscaled basis, whose columns have
    # standard deviation one; these have abs(scale_factor) / sqrt(n - 1).
    default_coef_scale <- default_coef_scale * (sqrt(nrow(xtemp) - 1L) / abs(scale_factor))
  }
  coef_coordinate_scale <- if (stan_args$prior_dist > 0L)
    pmin(stan_args$prior_scale, default_coef_scale) else default_coef_scale
    
  if (length(weights) > 0L && all(weights == 1)) weights <- double()
  
  # create entries in the data block of the .stan file
  data.stan <- with(stan_args, nlist(
    N = length(y),
    K = ncol(xtemp),
    has_weights = length(weights) > 0L,
    prior_dist_for_aux = prior_dist_for_aux,
    #family = stan_family_number(famname),  # hard-coded in model
    #link,                                  # hard-coded in model
    has_intercept,
    link = link_code,
    prior_dist,
    prior_mean,
    prior_scale,
    prior_df,
    prior_dist_for_intercept,
    prior_scale_for_intercept = c(prior_scale_for_intercept),
    prior_mean_for_intercept = c(prior_mean_for_intercept),
    prior_df_for_intercept = c(prior_df_for_intercept), 
    prior_df2, global_prior_df, global_prior_scale, slab_df, slab_scale, # for hs priors
    prior_df_for_intercept = c(prior_df_for_intercept),
    prior_dist_for_aux = prior_dist_for_aux,
    num_normals = if(prior_dist == 7) as.integer(prior_df) else integer(0)
    # mean,df,scale for aux added below depending on family
  ))

  data.stan <- c(data.stan, random_effect_data(group, group_readings, decov, length(y)))
  
  data.stan$coef_coordinate_scale <- as.array(coef_coordinate_scale)
  data.stan$X <- xtemp
  data.stan$y <- y
  data.stan$weights <- weights
  data.stan$offset_ <- numeric(length(y))

  # A reference for tests only (option stan4bart.logit_reference): under logit
  # the parametric step conditions on the forest's Polya-Gamma precisions
  # omega, as the Gaussian likelihood at sd 1 with weights omega on the
  # response w (y - 1/2) / omega, which each draw's hand-off refreshes. A row
  # of weight w stands for w observations, whose precisions its omega sums. It
  # starts from dbarts' cold start of the precisions, w / 4.
  logit_reference <- isTRUE(getOption("stan4bart.logit_reference")) && identical(family$link, "logit")
  if (logit_reference) {
    if (replaces_bart)
      stop("option 'stan4bart.logit_reference' reads the trees' precisions, which offset_type = \"bart\" does not use")
    data.stan$link <- 1L
    data.stan$has_weights <- TRUE
    data.stan$weights <- (if (length(weights) > 0L) weights else rep(1, length(y))) / 4
    data.stan$y <- 4 * (y - 0.5)
  }
  

  if (is_continuous) {
    data.stan$ub_y <- Inf
    data.stan$lb_y <- if (is_gaussian) -Inf else 0
    data.stan$prior_scale_for_aux <- stan_args$prior_scale_for_aux %ORifINF% 0
    data.stan$prior_df_for_aux <- c(stan_args$prior_df_for_aux)
    data.stan$prior_mean_for_aux <- c(stan_args$prior_mean_for_aux)
    data.stan$len_y <- length(y)
  } else if (is_bernoulli) {
    data.stan$ub_y <- Inf
    data.stan$lb_y <- -Inf
    data.stan$prior_scale_for_aux <- 0
    data.stan$prior_mean_for_aux <- 0
    data.stan$prior_df_for_aux <- 0
    data.stan$len_y <- length(y)
  }
    
  for (varName in names(data.stan))
    if (is.logical(data.stan[[varName]]))
      data.stan[[varName]] <- as.integer(data.stan[[varName]])
  for (varName in c("len_theta_L"))
    data.stan[[varName]] <- as.integer(data.stan[[varName]])
  
   
  if (!is.numeric(iter) || length(iter) != 1L || iter <= 0)
    stop("'iter' must be a positive integer")
  iter <- as.integer(iter)
  if (!is.numeric(warmup) || length(warmup) != 1L || warmup < 0)
    stop("'warmup' must be a non-negative integer")
  warmup <- as.integer(warmup)
  if (!is.numeric(skip) || length(skip) < 1L || length(skip) > 2L || any(skip <= 0))
    stop("'skip' must be one or two positive integers")
  if ("stan" %in% names(skip)) {
    if ("parametric" %in% names(skip))
      stop("'skip' names both 'parametric' and 'stan', its old name; give 'parametric' alone", call. = FALSE)
    warn_stan_name("stan_skip", "'stan' in 'skip'", "'parametric', as in skip = c(bart = 1, parametric = 3)")
    names(skip)[names(skip) %in% "stan"] <- "parametric"
  }
  unknown <- setdiff(names(skip)[nzchar(names(skip))], c("bart", "parametric"))
  if (length(unknown) > 0L)
    stop("'skip' has unrecognized name", if (length(unknown) > 1L) "s" else "", ": ",
         paste0("'", unknown, "'", collapse = ", "), "; it accepts 'bart' and 'parametric'", call. = FALSE)
  if (length(skip) == 2L && sum(nzchar(names(skip))) == 1L)
    stop("'skip' names one of its two elements; name both, as in skip = c(bart = 1, parametric = 3), ",
         "or neither, as in skip = c(1, 3)", call. = FALSE)
  if (!is.null(names(skip)) && any(c("bart", "parametric") %in% names(skip))) {
    skip.bart <- if ("bart" %in% names(skip)) skip[["bart"]] else 1L
    skip.parametric <- if ("parametric" %in% names(skip)) skip[["parametric"]] else 1L
  } else {
    skip.bart <- skip[1L]
    skip.parametric <- if (length(skip) > 1L) skip[2L] else skip[1L]
  }
  skip.bart <- as.integer(skip.bart)
  skip.parametric <- as.integer(skip.parametric)
  
  if (!is.numeric(chains) || length(chains) != 1L || chains <= 0)
    stop("'chains' must be a positive integer")
  chains <- as.integer(chains)
  if (!is.numeric(cores) || length(cores) != 1L || is.na(cores) || cores < 1 || cores != round(cores))
    stop("'cores' must be a positive integer")
  n_threads <- as.integer(min(cores, chains))
  
  
  if (is.logical(verbose)) verbose <- as.integer(verbose)
  if (!is.numeric(verbose) || length(verbose) != 1L || is.na(verbose))
    stop("'verbose' must an integer")
  verbose <- as.integer(verbose)
  
  if (is.na(refresh)) refresh <- max(iter %/% 10L, 1L)
  if (!is.numeric(refresh) || length(refresh) != 1L || (!is.na(refresh) && refresh < 0))
    stop("'refresh' must be a non-negative integer")
  refresh <- as.integer(refresh)
  
  if (!is.logical(keep_fits) || length(keep_fits) != 1L || is.na(keep_fits))
    stop("'keep_fits' must be TRUE or FALSE")
  if (!is.logical(save_warmup) || length(save_warmup) != 1L || is.na(save_warmup))
    stop("'save_warmup' must be TRUE or FALSE")
  # the callback resolve_callback() checked: an R function, of the draw or of
  # 0.0-13's three arguments, or a compiled one
  callback_three <- isTRUE(callback$three)
  
  # dbarts spells the leaf prior 'leaf.prior'; dbartsSpec does not take the
  # old name, so it is refused here naming the new one rather than reported as
  # unrecognized
  if ("node.prior" %in% names(bart_args))
    stop("bart_args: 'node.prior' is now 'leaf.prior'", call. = FALSE)

  # a name stan4bart sets itself, or whose value could not apply, is refused by
  # name, pointing to where it is set, rather than dropped in silence: the
  # control below fixes the counts, the thinning and the thread, and the C++
  # resets the sampler's printing to quiet after creation
  # the two fit switches name stan4bart's own memory settings, which a user
  # writing either one wants
  keep_fits_reason <- paste0("stan4bart keeps each draw's fits; use store = \"trees\" ",
                             "to drop them from the fit, or keep_fits = FALSE to store no draws")
  refuse_bart_args(bart_args, "stan4bart",
    own = c(n.samples = "use stan4bart's own 'iter' and 'warmup' arguments",
            n.burn = "use stan4bart's own 'warmup' argument",
            n.chains = "use stan4bart's own 'chains' argument",
            n.thin = "use stan4bart's own 'skip' argument",
            verbose = "use stan4bart's own 'verbose' argument",
            printEvery = "stan4bart prints its own progress; see its 'verbose' argument",
            printCutoffs = "stan4bart prints its own progress; see its 'verbose' argument",
            seed = "use stan4bart's own 'seed' argument",
            rngSeed = "use stan4bart's own 'seed' argument",
            keepTrainingFits = keep_fits_reason,
            keepFits = keep_fits_reason,
            n.threads = "stan4bart runs each chain on one thread; 'cores' sets how many chains run at once",
            family = "use stan4bart's own 'family' argument",
            control = "stan4bart builds the BART control itself; give its settings as bart_args entries",
            data = "stan4bart builds the BART data from the formula and 'data'",
            # it would leave rows out of the BART component alone
            active = "to leave rows out, give them weight 0 in 'weights' or drop them from 'data'",
            parentEnv = "stan4bart resolves the BART formula where it was called"))

  # every bart_args name has to be consumed by something below - either a
  # dbartsControl/dbartsSpec formal, one of the k/power/base/split.probs
  # shorthands, or 'sigma'/'resid.dist'/'resid.prior' (none a dbartsSpec
  # formal, all reserved further down alongside the other residual-model
  # names) - so any other name is refused here rather than dropped.
  known_bart_args <- unique(c(names(formals(dbarts::dbartsControl)),
                              names(formals(dbarts::dbartsSpec)),
                              "k", "power", "base", "split.probs", "n.cuts",
                              "sigma", "resid.dist", "resid.prior"))
  unknown_bart_args <- setdiff(names(bart_args), known_bart_args)
  if (length(unknown_bart_args) > 0L)
    stop("bart_args has unrecognized name",
         if (length(unknown_bart_args) > 1L) "s" else "", ": ",
         paste0("'", unknown_bart_args, "'", collapse = ", "),
         rng_removed_hint(unknown_bart_args), call. = FALSE)

  control_call <- quote(dbarts::dbartsControl(n.chains = chains, n.samples = 1L, n.burn = 0L,
                                              n.thin = skip.bart, n.threads = n_threads,
                                              updateState = FALSE))
  # n.trees goes to dbartsSpec, n.cuts and useQuantiles to the data object;
  # on a control they are read with a deprecation warning
  moved_args <- c("n.trees", "n.cuts", "useQuantiles")
  control_formals <- setdiff(names(formals(dbarts::dbartsControl)), moved_args)
  # an entry is assigned by [, which keeps a NULL for dbarts to read
  for (name in intersect(names(bart_args), setdiff(control_formals, names(control_call))))
  {
    control_call[name] <- bart_args[name]
  }
  control.bart <- eval(control_call)

  if (length(weights) > 0L) data.bart@weights <- weights

  # n.cuts lives on the data object; when not given, dbarts's default stands
  if ("n.cuts" %in% names(bart_args))
    data.bart@n.cuts <- resolve_n_cuts(bart_args[["n.cuts"]], data.bart@x)
  if ("useQuantiles" %in% names(bart_args)) {
    use_quantiles <- bart_args[["useQuantiles"]]
    if (!is.logical(use_quantiles) || length(use_quantiles) != 1L || is.na(use_quantiles))
      stop("'useQuantiles' must be TRUE or FALSE", call. = FALSE)
    data.bart@useQuantiles <- use_quantiles
  }
  # dbarts::dbartsSpec resolves the control/model/data triple and the family
  # token exactly as dbarts() does, so every model-level knob it understands -
  # the priors, monotone, interactions(), blocks() - rides through bart_args
  # instead of being hand-wired here one name at a time.
  #
  # Some of its arguments are this package's to set, not the caller's. The
  # parametric block draws the residual standard deviation and pushes it into
  # the forest with setSigma every sweep, so a continuous response's family
  # fixes the residual variance at 1 (family = gaussian(sigma = fixed(1))),
  # dbarts's one home for that prior, and can carry neither a residual prior
  # nor a residual distribution nor a variance forest of its own; a binary
  # response takes dbarts' family of its link, and with it dbarts' leaf
  # scale for that link.
  # dbartsSpec spells the creation-time estimate 'sigest'; 'sigma' is its
  # 0.9-x spelling on dbarts, so both names are reserved.
  reserved <- intersect(names(bart_args), c("sigma", "sigest", "resid.prior", "resid.dist", "variance"))
  if (length(reserved) > 0L)
    stop("bart_args cannot set ", paste0("'", reserved, "'", collapse = ", "),
         "; the parametric component draws the residual standard deviation and ",
         "the BART component conditions on it", call. = FALSE)
  # 'forests' is reserved for a different reason: the Gibbs loop above wires a
  # single BART forest, not dbarts's multi-forest 'forests' list. Refuse it
  # here rather than let it ride the generic forwarding loop below, where it
  # would only fail later, inside dbarts, with a less useful error.
  if ("forests" %in% names(bart_args))
    stop("bart_args cannot set 'forests'; stan4bart wires a single BART forest, ",
         "not dbarts's multi-forest interface", call. = FALSE)

  bart_family <- if (is_continuous) "gaussian" else if (family$link == "logit") "logistic" else "probit"

  # the prior arguments are looked up where the user wrote them
  spec_call <- quote(dbarts::dbartsSpec(data = data.bart, control = control.bart,
                                        parentEnv = bart_env))
  spec_call[["family"]] <- bart_family
  # The unit-variance fix rides the family object now; the binary families'
  # scale is already fixed and takes no residual prior of its own.
  if (is_continuous) spec_call[["family"]] <- quote(gaussian(sigma = fixed(1)))
  # a name both take went to the control above, and dbartsSpec refuses it twice
  for (name in intersect(names(bart_args),
                         setdiff(names(formals(dbarts::dbartsSpec)),
                                 c(names(spec_call), control_formals))))
  {
    spec_call[name] <- bart_args[name]
  }

  # 'k' remains spellable at the top level of bart_args, as it was before the
  # priors themselves were reachable; power, base and split.probs are
  # dbartsSpec formals and were forwarded above
  if (!is.null(bart_args[["k"]])) {
    refuse_k_with_leaf_prior(bart_args)
    end_node_prior <- quote(normal(k = k))
    end_node_prior[[2L]] <- bart_args[["k"]]
    spec_call[["leaf.prior"]] <- end_node_prior
  }

  # what a rebuild of the sampler's data starts from, before the spec reads it
  spec_control <- control.bart
  cut_args <- list()
  for (name in intersect(c("n.cuts", "useQuantiles"), names(bart_args)))
    cut_args[[name]] <- methods::slot(data.bart, name)
  bart_spec <- eval_bart_spec(spec_call, data.bart, control.bart, bart_env,
                              range_supplied)
  control.bart <- bart_spec$control
  model.bart   <- bart_spec$model
  data.bart    <- bart_spec$data

  
  # The moves beside the parametric sampler, each on by default, with an off
  # switch for measuring what it buys. Where the offset replaces the BART part
  # the forest is no part of the model, and shares no level.
  ridge_move <- move_is_on("ridge_move")
  level_move <- move_is_on("level_move") && !replaces_bart
  coef_move <- move_is_on("coef_move")

  control.stan <- list(
    init_r = stan_args[["init_r"]] %ORifNULL% 2.0,
    skip = skip.parametric,
    ridge_move = as.integer(ridge_move),
    level_move = as.integer(level_move),
    coef_move = as.integer(coef_move),
    adapt_gamma = NULL,
    adapt_delta = stan_args[["adapt_delta"]],
    max_energy_error = stan_args[["max_energy_error"]],
    adapt_kappa = NULL,
    # opt-in raw rows for funnel forensics; default off, so the
    # stored parametric draw is only the transformed block consumers read
    save_raw_parameters = as.integer(isTRUE(getOption("stan4bart.save_raw_parameters")))
  )

  # chunk, fail_chain and stop_chain are for tests: a run length, which cannot
  # move a draw, a chain whose parametric step is made to fail and one whose
  # sweep hook stops the run
  control.common <- nlist(iter, warmup, verbose, refresh, link = link_code,
                          offset, offset_replaces_bart = replaces_bart, response = as.double(object$y),
                          weights = as.double(weights),
                          bart_offset_init, sigma_init, range_bart,
                          keep_fits, save_warmup, coef_map = R_inv,
                          callback = callback$r,
                          callbackEnv, callback_three,
                          compiled_callback = callback$compiled,
                          callback_length = callback$length,
                          chunk = test_option_count("stan4bart.chunk"),
                          fail_chain = test_option_count("stan4bart.fail_chain"),
                          stop_chain = test_option_count("stan4bart.stop_chain"),
                          logit_reference = logit_reference)

  if (verbose > 0L)
    cat("fitting ", chains, if (chains > 1L) " chains" else " chain", " on ", n_threads,
        if (n_threads > 1L) " threads" else " thread", "\n", sep = "")
  if (!is.null(seed)) {
    # a seeded fit leaves R's generator as it found it
    old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(if (is.null(old_seed)) rm(".Random.seed", envir = globalenv())
            else assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
    set.seed(seed)
  }
  chainResults <- stan4bart_fit_chains(control.bart, data.bart, model.bart, data.stan,
                                       control.stan, control.common)
  
  state <- attr(chainResults, "bart.state")
  if (!is.null(state)) {
    # restoration needs tree storage sized to the saved sampling iterations;
    # a prediction passes its own thread count (prediction_threads)
    control.bart@n.threads <- 1L
    control.bart@keepTrees <- TRUE
    control.bart@n.samples <- as.integer(iter - warmup)
    attr(chainResults, "sampler.bart") <-
      restoreBartSampler(control.bart, model.bart, data.bart, state, range_bart)

    # Retain the SERIALIZABLE inputs so the stored-tree external pointer can be
    # rebuilt lazily after saveRDS/readRDS (the live pointer dies on reload).
    # The sampler's data is not retained: a rebuild makes it again from the
    # fit's $bartData by the same dbartsSpec call (rebuild_bart_data), which
    # needs the call, its control and the values its arguments read where the
    # user wrote them.
    attr(chainResults, "state.bart") <-
      list(state = state, control = control.bart, model = model.bart,
           spec = list(call = spec_call, control = spec_control,
                       env = spec_call_values(spec_call, bart_env), cut = cut_args))
  }

  attr(chainResults, "priors") <- priors
  chainResults
}



