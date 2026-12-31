## The dbarts spellings of arguments this package spells with underscores, so
## that a call written for a dbarts fit is told its argument was not read
## rather than that something was.
dbarts_spellings <- c(combineChains = "combine_chains")

## 'takes' is the argument names of the calling method: a spelling is only
## pointed at an argument that method has.
warn_unused_arguments <- function(dots, takes)
{
  if (length(dots) == 0L) return(invisible(NULL))
  
  argNames <- names(dots)
  if (is.null(argNames)) argNames <- character(length(dots))
  named <- nzchar(argNames)
  
  msg <- "unused arguments ignored"
  labels <- c(if (any(named)) paste0("'", argNames[named], "'"),
              if (any(!named)) paste0(sum(!named), " unnamed"))
  msg <- paste0(msg, ": ", paste0(labels, collapse = ", "))
  
  known <- argNames[named & argNames %in% names(dbarts_spellings)]
  known <- known[dbarts_spellings[known] %in% takes]
  if (length(known) > 0L)
    msg <- paste0(msg, "; ",
                  paste0("'", known, "' is dbarts's spelling of '", dbarts_spellings[known], "'", collapse = ", "))
  
  warning(msg, call. = FALSE)
}

## match.arg's own refusal of a vector says only that 'arg' is not of length
## one, which a caller forwarding a wrapper's default cannot trace to 'type'.
## The whole default vector still means its first element, and so does NULL.
match_type <- function(type, choices)
{
  type <- read_type_name(type, choices)
  if (is.character(type) && length(type) != 1L && !identical(type, choices))
    stop("'type' must be a single string, one of ",
         paste0("'", choices, "'", collapse = ", "), "; it has length ", length(type),
         call. = FALSE)
  match.arg(type, choices)
}

combine_chains_f <- function(x) {
  if (is.array(x) && length(dim(x)) > 2L) {
    d <- dim(x)
    l_d <- length(d)
    dn <- dimnames(x)
    if (!is.null(dn)) {
      dn <- dn[seq.int(1L, l_d - 2L)]
      dn[l_d - 1L] <- list(NULL)
      names(dn)[l_d - 1L] <- "iterations:chains"
    }
    # merging the last two dims (iterations, chains) into one never reorders
    # the underlying column-major data, so this is a pure reshape: dim<-/
    # dimnames<- attach the new shape in place instead of array()'s copy.
    dim(x) <- c(d[seq.int(1L, l_d - 2L)], prod(d[seq.int(l_d - 1L, l_d)]))
    dimnames(x) <- dn
    x
  } else if (is.matrix(x) || (!is.null(dim(x)) && length(dim(x)) == 2L)) {
    as.vector(x)
  }
}

# Guard the include_warmup accessors against a fit that did not store warmup
# (the save_warmup = FALSE default): error informatively rather than let the
# NULL $warmup surface as a cryptic subsetting failure.
check_warmup_stored <- function(object, include_warmup) {
  wants_warmup <- isTRUE(include_warmup) ||
    (is.character(include_warmup) && length(include_warmup) == 1L && include_warmup == "only")
  if (wants_warmup && is.null(object$warmup))
    stop("this fit was created with save_warmup = FALSE, so full warmup draws were not ",
         "stored; refit with save_warmup = TRUE to inspect them. A thinned warmup trace is ",
         "in 'fit$adaptation$trace' and the frozen tuning summaries in 'fit$adaptation'.",
         call. = FALSE)
  invisible(NULL)
}

as.array.stan4bartFit <- function (x, include_warmup = FALSE, ...)
{
  # get_samples()'s warmup-expression rewriter only recognizes an object
  # literally named 'object' (matching extract.stan4bartFit's argument);
  # alias so include_warmup actually reaches x$warmup$parametric instead of
  # silently re-reading the post-warmup samples
  object <- x
  include_warmup_orig <- include_warmup
  if (is.character(include_warmup)) {
    if (length(include_warmup) != 1L || include_warmup != "only")
      stop("'include_warmup' must be logical or \"only\"")
    include_warmup <- TRUE
    only_warmup <- TRUE
  } else if (!is.logical(include_warmup) || length(include_warmup) != 1L || is.na(include_warmup)) {
    stop("'include_warmup' must be logical or \"only\"")
  } else {
    only_warmup <- FALSE
  }
  if (is.null(x$parametric))
    stop("as.array() and as.matrix() read the fit's draws, which keep_fits = FALSE does not store",
         call. = FALSE)
  check_warmup_stored(x, include_warmup_orig)

  result <- get_samples(object$parametric[grep("^(?:gamma|beta|b|aux)\\.", dimnames(object$parametric)[[1L]], perl = TRUE),,,drop = FALSE], include_warmup, only_warmup)
  
  # none in a binary fit whose offset replaced the whole parametric part
  par_names <- as.character(dimnames(result)[[1L]])
  if ("gamma.1" %in% par_names) {
    par_names[match("gamma.1", par_names)] <- "(Intercept)"
  }
  if (any(startsWith(par_names, "beta."))) {
    beta_names <- par_names[startsWith(par_names, "beta")]
    beta_col <- as.integer(sub("beta\\.", "", beta_names))
    has_intercept <- "(Intercept)" %in% colnames(x$X)
    
    par_names[startsWith(par_names, "beta")] <- colnames(x$X)[beta_col + as.integer(has_intercept)]
  }
  if (any(startsWith(par_names, "b."))) {
    # term by term, as they are stored; two terms can share a grouping factor
    flist <- x$reTrms$flist
    ranef_names <- unlist(Map(function(predictors, i)
      paste0("b[", predictors, " ", names(flist)[i], ":",
             rep(levels(flist[[i]]), each = length(predictors)), "]"),
      x$reTrms$cnms, attr(flist, "assign")))
    
    par_names[startsWith(par_names, "b.")] <- ranef_names
  }
  if ("aux.1" %in% par_names) {
    par_names[match("aux.1", par_names)] <- "sigma"
  }
  
  dimnames(result)[[1L]] <- par_names
  
  # TODO: modify this to avoid using extract and pull directly from theta_L
   # very low priority
  if (any(startsWith(par_names, "theta_L."))) {
    Sigmas <- extract(x, "Sigma", include_warmup = include_warmup_orig, combine_chains = FALSE)
    if (length(Sigmas) > 0L) {
      Sigmas.list <- lapply(Sigmas, function(Sigma) {
        r <- apply(Sigma, c(3L, 4L), function(x) x[upper.tri(x, diag = TRUE)])
        if (length(dim(r)) == 2L) r <- array(r, c(1L, dim(r)))
        
        dn <- outer(dimnames(Sigma)[[1]], dimnames(Sigma)[[2]], FUN = paste, sep = ",")
        dimnames(r)[[1L]] <- dn[upper.tri(dn, diag = TRUE)]
        aperm(r, c(2L, 3L, 1L))
      })
      n_samples <- dim(Sigmas.list[[1L]])[1L]
      n_chains  <- dim(Sigmas.list[[1L]])[2L]
      n_pars    <- sapply(Sigmas.list, function(x) dim(x)[3L])
      
      Sigma_names <- paste0("Sigma[",
                            rep(names(Sigmas), times = n_pars),
                            ":",
                            unlist(lapply(Sigmas.list, function(x) dimnames(x)[[3L]])),
                            "]")
      Sigmas.arr <- array(unlist(Sigmas.list),
                          dim = c(n_samples, n_chains, sum(n_pars)),
                          dimnames = list(iterations = NULL, chains = dimnames(Sigmas[[1L]])[[3L]],
                                          Sigma_names))
      result <- aperm(result, c(2L, 3L, 1L))
      result <- array(c(result, Sigmas.arr),
                      dim = c(n_samples, n_chains, dim(result)[3L] + dim(Sigmas.arr)[3L]),
                      dimnames = list(iterations = dimnames(result)[[1]],
                                      chains = dimnames(result)[[2]],
                                      parameters = c(dimnames(result)[[3L]], dimnames(Sigmas.arr)[[3L]])))
      
      result <- aperm(result, c(3L, 1L, 2L))
    }
  }
  aperm(result, c(2L, 3L, 1L))
}

as.matrix.stan4bartFit <- function (x, ...)
{
  result <- as.array(x, ...)
  d <- dim(result)

  result <- matrix(result, d[1L] * d[2L], d[3L],
                    dimnames = list(NULL, dimnames(result)[[3L]]))
  names(dimnames(result)) <- c("iterations:chains", "parameters")
  result
}

array_bind_samples <- function(x, y) {
  if (is.null(dim(x)) || length(dim(x)) == 1L) {
    c(x, y)
  } else if (length(dim(x)) == 3L) {
    aperm(array(c(aperm(x, c(1L, 3L, 2L)),
                  aperm(y, c(1L, 3L, 2L))),
                dim = c(dim(x)[1L], dim(x)[3L], dim(x)[2L] + dim(y)[2L]),
                dimnames = list(parameters = dimnames(x)[[1L]],
                chain = dimnames(x)[[3L]],              
                iterations = NULL)),
          c(1L, 3L, 2L))
  } else if (length(dim(x)) == 2L) {
    t(matrix(c(t(x), t(y)),
             nrow = ncol(x), ncol = nrow(x) + nrow(y),
             dimnames = list(chain = colnames(x), iterations = NULL)))
  } else {
    stop("unrecognized dimensions of input x: ", paste0(dim(x), collapse = " x "))
  }
}

get_samples <- function(expr, include_warmup, only_warmup)
{
  get_warmup_expression <- function(expr) {
    if (length(expr) == 3L) {
      if ((expr[[1L]] == "$" || expr[[1L]] == "[[") && expr[[2L]] == "object") {
        lhs <- expr[[2L]] # it can be x$parametric or object$parametric, depending on context
        expr[[2L]] <- quote(object$warmup)
        expr[[2L]][[2L]] <- lhs
        expr[[3L]] <- get_warmup_expression(expr[[3L]])
      } else {
        expr[[2L]] <- get_warmup_expression(expr[[2L]])
        expr[[3L]] <- get_warmup_expression(expr[[3L]])
      }
    } else if (length(expr) > 1L) {
      for (i in seq.int(2L, length(expr)))
        expr[[i]] <- get_warmup_expression(expr[[i]])
    }
    expr
  }
  mc <- match.call()
  expr_sample <- mc$expr
  expr_warmup <- get_warmup_expression(expr_sample)
  
  if (!include_warmup) {
    result <- eval(expr_sample, envir = parent.frame())
  } else if (only_warmup) {
    result <- eval(expr_warmup, envir = parent.frame())
  } else {
    warmup <- eval(expr_warmup, envir = parent.frame())
    sample <- eval(expr_sample, envir = parent.frame())
    result <- array_bind_samples(warmup, sample)
  }
  result
}

# Runs the dbartsSpec call a fit made (spec_call, in stan4bart_fit) on the
# given data and control, its arguments read in bart_env. The call names these
# three and finds nothing else in the frame it runs in.
#
# dbarts says here that the response's scale and center are taken from every
# row when fewer than two distinct values are in the likelihood, which is
# false under a range the user gave: it is installed on the sampler built
# from this spec, and stan4bart_fit warns for its own priors. Other warnings
# pass.
#
# dbarts words its warning for a retired name by the function it was written
# to, dbartsSpec, which a stan4bart caller never called: it was written in
# bart_args, and is said so. A rebuild of a saved fit's data says neither again.
eval_bart_spec <- function(spec_call, data, control, bart_env, range_supplied, rebuild = FALSE) {
  in_bart_args <- function(w) {
    message <- conditionMessage(w)
    if (!grepl(" has left 'dbartsSpec': ", message, fixed = TRUE)) return(invisible(NULL))
    message <- sub("'dbartsSpec'", "'bart_args'", message, fixed = TRUE)
    w$message <- sub(", as bart() takes them", " in bart_args", message, fixed = TRUE)
    warning(w)
    invokeRestart("muffleWarning")
  }
  muffle <- function(w) invokeRestart("muffleWarning")
  vars <- list(data.bart = data, control.bart = control, bart_env = bart_env)
  run <- function() eval(spec_call, vars, environment())
  # a rebuild says again nothing the fit said
  deprecated <- if (rebuild) muffle else in_bart_args
  if (range_supplied || rebuild) {
    withCallingHandlers(run(), dbartsScaleFallbackWarning = muffle,
                        dbartsDeprecatedWarning = deprecated)
  } else {
    withCallingHandlers(run(), dbartsDeprecatedWarning = deprecated)
  }
}

# The values the spec call's arguments read where the user wrote them, in an
# environment that saves with the fit: the call's variables other than the
# three eval_bart_spec supplies, as found from bart_env.
spec_call_values <- function(spec_call, bart_env) {
  values <- new.env(parent = globalenv())
  for (name in setdiff(all.vars(spec_call), c("data.bart", "control.bart", "bart_env")))
    if (exists(name, envir = bart_env))
      assign(name, get(name, envir = bart_env), envir = values)
  values
}

# The sampler's data of a saved fit, made again from the fit's bartData as
# stan4bart_fit made it: the weights and cut settings it gave the data, then
# the dbartsSpec call it kept, cut to the arguments the data read: the data,
# the control, the family (the response and the scale it fixes) and the
# environment. The model comes from the fit's bundle, so a prior argument is
# not run again: it may call a function the reading session lacks.
rebuild_bart_data <- function(object) {
  spec <- object$state.bart$spec
  data <- object$bartData
  if (length(object$weights) > 0L) data@weights <- object$weights
  for (name in names(spec$cut)) methods::slot(data, name) <- spec$cut[[name]]
  call <- spec$call
  call[setdiff(names(call), c("", "data", "control", "family", "parentEnv"))] <- NULL
  eval_bart_spec(call, data, spec$control, spec$env,
                 identical(object$range.route, "supplied") && !is.null(object$range.bart),
                 rebuild = TRUE)$data
}

# Builds the one dbarts sampler a restored fit drives, holding every chain:
# dbarts.h has no creation entry, so it is a dbartsSampler object built here
# from the (control, model, data) triple and handed the saved forests of every
# chain through the object's own setState. dbarts installs a state as stored,
# read against the receiving sampler's response range, so the sampler is first
# put on 'range', the one range a continuous fit fixes for every chain; NULL,
# for a binary response or a constant one, leaves the range the sampler's
# creation maps. The state is dropped from the object afterwards because the
# fit retains its own serializable copy (state.bart) and must not write a
# second one into saveRDS; the dead-pointer rebuild after a reload is
# getBartSampler's below, not dbarts's transparent re-creation.
restoreBartSampler <- function(control, model, data, state, range = NULL) {
  sampler <- new("dbartsSampler", control, model, data)
  if (!is.null(range)) sampler$setResponseRange(range, updateState = FALSE)
  sampler$setState(state, forceUpdate = TRUE)
  sampler$state <- NULL
  sampler
}

# Liveness probe for a fit's restored sampler: TRUE when there is one and it is
# live. The sampler's 'pointer' field is read directly rather than through
# $getPointer(), which would re-create the engine instead of reporting it dead;
# predictBART null-checks the handle BEFORE its early return on a NULL test
# matrix, so predictBART(pointer, NULL, 1L) is a cheap, side-effect-free test:
# NULL for a live pointer, an error for the dead one a saveRDS/readRDS round
# trip leaves behind.
bart_pointer_is_live <- function(sampler) {
  inherits(sampler, "dbartsSampler") &&
    !inherits(tryCatch(.Call(C_stan4bart_predictBART, sampler$pointer, NULL, 1L),
                       error = function(e) e), "error")
}

# Stops unless the fit holds its kept trees in the stored state a session
# rebuilds them from. A fit saved by stan4bart 0.0-13 or earlier carries a
# sampler but no state: it kept the trees only in the session that made it.
require_kept_trees <- function(object, what) {
  if (!is.null(object$state.bart)) return(invisible(NULL))
  if (!is.null(object$sampler.bart))
    stop(what, " requires the fit's kept trees, which stan4bart 0.0-13 and earlier kept only in ",
         "the session that made the fit; refit the model to read them", call. = FALSE)
  stop(what, " requires stan4bart to be called with `bart_args = list(keepTrees = TRUE)`", call. = FALSE)
}

# Stops where a fit made with keep_fits = FALSE, which stores of the draws
# only sigma, the fixed coefficients, the covariance factor and its callback's,
# is asked for a type that reads others: the fixed part is computed from the
# coefficients, and the BART component alone is replayed from the kept trees,
# at the rows asked for.
refuse_unstored_draws <- function(object, type, verb) {
  if (!is.null(object$parametric) || type == "callback" ||
      (type %in% c("fixef", "indiv.fixef", "sigma", "Sigma") && !is.null(object$kept_pars)))
    return(invisible(NULL))
  if (type != "indiv.bart")
    stop(verb, " with type '", type, "' reads the fit's draws, which keep_fits = FALSE does not store",
         call. = FALSE)
  require_kept_trees(object, "the bart component of a fit made with keep_fits = FALSE")
}

# The parts a fit's expected value is made of: those the model has and its
# offset does not replace.
model_parts <- function(object)
  c(fixef = any(grepl("^(beta|gamma)\\.", dimnames(object$parametric %ORifNULL% object$kept_pars)[[1L]])) &&
      !offset_replaces(object, "fixef"),
    ranef = length(object$reTrms) > 0L && !offset_replaces(object, "ranef"),
    bart  = !offset_replaces(object, "bart"))

# Stops where a fit is asked for the draws of a part its offset replaced, which
# it has none of. The trees are drawn whatever the offset, but their fit is none
# of the model's.
refuse_replaced_part <- function(object, type, verb) {
  part <- switch(type, fixef = , indiv.fixef = "fixef", ranef = , indiv.ranef = , Sigma = "ranef",
                 indiv.bart = "bart")
  if (!is.null(part) && offset_replaces(object, part))
    stop(verb, " with type '", type, "': this fit has no ",
         switch(part, fixef = "fixed effects: its offset takes their place",
                ranef = "random effects: its offset takes their place",
                bart = "BART part: its offset takes its place"),
         " (offset_type = \"", object$offset_type, "\")", call. = FALSE)
}

# Return the live dbarts sampler for `object`, rebuilding it from the retained
# serializable state (object$state.bart) when the live pointer has died in a
# fresh session after reload. The sampler's data, which the retained bundle
# does not keep, is made again from $bartData (rebuild_bart_data). The
# rebuilt sampler is cached in object$bart_env (a reference cell), so a
# reloaded fit rebuilds at most once and holds it for the session; the
# in-session path returns the original live sampler untouched.
#
# A new sampler draws its seeds from R's generator. None of them reaches a kept
# tree, so the generator is put back as it was: what a prediction draws after
# is then what it draws on the live fit.
getBartSampler <- function(object) {
  if (bart_pointer_is_live(object$sampler.bart))
    return(object$sampler.bart)
  env <- object$bart_env
  if (!is.null(env) && bart_pointer_is_live(env$ptr))
    return(env$ptr)
  require_kept_trees(object, "the bart component")
  restore <- object$state.bart
  ptr <- with_seed_kept(restoreBartSampler(restore$control, restore$model, rebuild_bart_data(object),
                                           restore$state, object$range.bart))
  if (!is.null(env)) env$ptr <- ptr
  ptr
}

# The threads a prediction or a recomputed block runs on, read when it runs
# rather than from the fit's saved control, so that a fit saved on one machine
# does not bring its count to another: the rule stan4bart()'s 'cores' default
# follows: getOption("mc.cores") when set, a stated count that reaches dbarts
# uncapped as dbarts' own predict honors one above the chains, and otherwise
# default_threads(chains).
prediction_threads <- function(n_chains) {
  cores <- getOption("mc.cores", default_threads(n_chains))
  if (length(cores) == 1L && is.na(cores)) return(1L)
  if (!is.numeric(cores) || length(cores) != 1L || cores < 1 || cores != round(cores))
    stop("option 'mc.cores' must be a positive integer", call. = FALSE)
  as.integer(cores)
}

# Replays every chain's kept trees over the design matrix X through the one
# sampler (predictBART, init.cpp): observations x draws x chains, in chain
# order, on the original response scale, on prediction_threads() threads.
predict_bart_chains <- function(object, X) {
  sampler <- getBartSampler(object)
  .Call(C_stan4bart_predictBART, sampler$getPointer(), X,
        prediction_threads(sampler$control@n.chains))
}

# The sampling run's draw x chain counts, read off whichever per-draw BART
# component the fit retained. store = "fits" keeps bart_train and it is the
# authoritative source; store = "trees" drops it but always keeps varcount (and
# the parametric draws), which carry the same two counts. keep_fits =
# FALSE keeps none of them, and its kept trees are counted by the control of
# the sampler holding them. Used wherever the readers previously indexed
# dim(object$bart_train)[2:3].
bart_sample_chain_dims <- function(object) {
  for (comp in list(object$bart_train, object$bart_varcount, object$parametric, object$kept_pars)) {
    d <- dim(comp)
    if (!is.null(d)) return(c(d[2L], d[3L]))
  }
  control <- object$state.bart$control
  if (!is.null(control)) return(c(control@n.samples, control@n.chains))
  stop("cannot determine the BART sample and chain counts: no per-draw BART ",
       "component was stored", call. = FALSE)
}

# TRUE when the stored BART block for `sample` is absent but the kept trees can
# reproduce it (store = "trees"): the reader must route through recompute. The
# design-matrix check keeps a fit with no test data (bart_test legitimately
# NULL) from being treated as recompute-able for sample = "test".
bart_needs_recompute <- function(object, sample) {
  stored <- if (sample == "train") object$bart_train else object$bart_test
  if (!is.null(stored) || is.null(object$state.bart)) return(FALSE)
  X <- if (sample == "train") object$bartData@x else object$bartData@x.test
  !is.null(X) && nrow(X) > 0L
}

# Reproduce the n x draws x chains bart_train / bart_test block a store = "trees"
# fit did not retain, by replaying the kept trees over the training / test
# design matrix through dbarts's predict path (predict_bart_chains above).
# Predictions arrive on the original response scale (the one restored sampler
# holds every chain's fit transform), shaped and named like the stored block. `rows`
# restricts to a row subset (row-block streaming for fitted()); NULL is the full
# matrix - the cost extract() documents.
recompute_bart_block <- function(object, sample, rows = NULL) {
  X <- if (sample == "train") object$bartData@x else object$bartData@x.test
  if (!is.null(rows)) X <- X[rows, , drop = FALSE]
  # Under categorical splits, bartData@x (unlike x.test, already built dense by
  # makeTestModelMatrix) is a dbartsMixedMatrix - dbarts's sparse/dense training
  # representation, not a plain matrix - and predictBART requires a real matrix.
  # as.matrix() is dbarts's own dense conversion, encoding factor columns the
  # same 0-indexed-double way x.test already does.
  if (inherits(X, "dbartsMixedMatrix")) X <- as.matrix(X)
  result <- predict_bart_chains(object, X)
  dimnames(result) <- list(observation = NULL, iterations = NULL,
                           chain = paste0("chain:", seq_len(dim(result)[3L])))
  result
}

# A per-row quantity the fit holds on the rows the model keeps, on the rows
# extract() reports for the training sample: the same under na.omit, and the
# frame's under na.exclude, where the dropped rows take 'fill'. A fit saved
# before the weights and offset were cut to the kept rows holds them on the
# frame's rows already.
pad_kept_rows <- function(object, x, fill) {
  dropped <- attr(object$frame, "na.action.all")
  if (length(x) == 0L || !inherits(dropped, "exclude") || length(x) == nrow(object$frame))
    return(x)
  result <- rep_len(fill, nrow(object$frame))
  result[-dropped] <- x
  result
}

# The posterior predictive draws at the rows of 'result', the draws of their
# expected value (a binary fit's of the probability of a 1), rows x samples x
# chains. 'weights' holds one weight a row, with the fit's meaning, or none: a
# precision, the row's noise drawn at sigma / sqrt(w), and on a binary fit a 0
# or 1. A row of weight 0 is drawn as at weight 1 and then set to NA, so the
# random stream, and with it every other row's draw, is the same whichever rows
# are held out. A row whose expected value is missing stays missing. A
# continuous fit draws its noise in one order, rows fastest, whatever the
# weights are: they scale the sd only, so weights of 1 draw as none do.
draw_ppd <- function(object, result, weights) {
  held <- if (length(weights) > 0L) which(weights == 0) else integer(0L)
  if (object$family$family == "binomial") {
    # storage.mode<- keeps the shape in place, where array() would copy
    draws <- result
    storage.mode(draws) <- "integer"
    drawn <- !is.na(result)
    draws[drawn] <- rbinom(sum(drawn), 1L, result[drawn])
  } else {
    sigma <- extract(object, "sigma", combine_chains = TRUE)
    scale <- rep(as.vector(sigma), each = dim(result)[1L])
    if (length(weights) > 0L) {
      # a held row's weight is read as 1: rnorm draws nothing at an infinite sd
      weights[held] <- 1
      scale <- scale / sqrt(weights)
    }
    noise <- rnorm(length(result), 0, scale)
    dim(noise) <- dim(result)
    draws <- result + noise
  }
  if (length(held) > 0L) draws[held, , ] <- NA
  draws
}

extract.stan4bartFit <-
  function(object,
           type = c("ev", "ppd", "fixef", "indiv.fixef", "ranef", "indiv.ranef",
                    "indiv.bart", "sigma", "Sigma", "k", "varcount", "parametric",
                    "trees", "callback"),
           sample = c("train", "test"),
           combine_chains = TRUE,
           sample_new_levels = TRUE,
           include_warmup = FALSE,
           ...)
{
  matchedCall <- match.call()
  type <- match_type(type, eval(formals(extract.stan4bartFit)$type))
  
  if (type == "trees") {
    require_kept_trees(object, "extracting trees")
    dotsList <- list(...)
    treeNums <- if ("treeNums" %in% names(dotsList)) as.integer(dotsList[["treeNums"]]) else NULL
    chainNums <- if ("chainNums" %in% names(dotsList)) as.integer(dotsList[["chainNums"]]) else NULL
    sampleNums <- if ("sampleNums" %in% names(dotsList)) as.integer(dotsList[["sampleNums"]]) else NULL
    # dbarts.h no longer carries a tree-extraction entry; the sampler object's
    # own method is the surface, and an omitted index selects everything, so
    # only the ones the caller named are passed on
    treeArgs <- list(current = FALSE)
    if (!is.null(treeNums)) treeArgs$treeNums <- treeNums
    if (!is.null(sampleNums)) treeArgs$sampleNums <- sampleNums
    if (!is.null(chainNums)) treeArgs$chainNums <- chainNums
    trees <- do.call(getBartSampler(object)$getTrees, treeArgs)
    # dbarts reports no chain column for a sampler of one chain; a fit always does
    if (is.null(trees$chain)) trees <- cbind(chain = rep.int(1L, nrow(trees)), trees)
    return(trees)
  } else {
    warn_unused_arguments(list(...), names(formals(extract.stan4bartFit)))
  }

  sample <- match.arg(sample)
  is_bernoulli <- object$family$family == "binomial"
  if (type == "sigma" && is_bernoulli)
    stop("cannot extract 'sigma': binary outcome model does not have a residual standard error parameter")
  if (type == "Sigma" && length(object$reTrms$cnms) == 0L)
    stop("cannot extract Sigma for model with no modeled parameters")
  refuse_replaced_part(object, type, "extract")
  refuse_unstored_draws(object, type, "extract")

  include_warmup_orig <- include_warmup
  if (is.character(include_warmup)) {
    if (length(include_warmup) != 1L || include_warmup != "only")
      stop("'include_warmup' must be logical or \"only\"")
    include_warmup <- TRUE
    only_warmup <- TRUE
  } else if (!is.logical(include_warmup) || length(include_warmup) != 1L || is.na(include_warmup)) {
    stop("'include_warmup' must be logical or \"only\"")
  } else {
    only_warmup <- FALSE
  }
  check_warmup_stored(object, include_warmup_orig)

  if (type == "callback") {
    if ((include_warmup && is.null(object$warmup$callback)) ||
        (!only_warmup && is.null(object$callback)))
      stop("cannot extract callback samples for model fit without callback function")
    if (any(sapply(matchedCall[c("sample", "sample_new_levels")], function(x) !is.null(x)))) {
      warning("'sample' and 'sample_new_levels' arguments ignored when extracting callback samples")
    }
    result <- get_samples(object$callback, include_warmup, only_warmup)
    return(if (combine_chains) combine_chains_f(result) else result)
  }
  
  if (type == "k" && is.null(object$k))
    stop("cannot extract 'k': model was not fit with leaf sensitivity as a modeled parameter")
  
  # keep_fits = FALSE keeps a few parametric draws alone, in kept_pars
  draws <- if (is.null(object$parametric)) "kept_pars" else "parametric"
  parameters <- as.character(dimnames(object[[draws]])[[1L]])
  fixef_parameters <- grep("^(beta|gamma)\\.", parameters)
  ranef_parameters <- startsWith(parameters, "b.")
  Sigma_parameters <- startsWith(parameters, "theta_L.")
  sigma_parameters <- parameters %in% "aux.1"
  
  if (type == "fixef") {
    if (!any(fixef_parameters))
      stop("cannot extract fixef for model with no unmodeled parameters")
    result <- get_samples(object[[draws]][fixef_parameters,,,drop = FALSE],
                           include_warmup, only_warmup)
    dimnames(result)[[1L]] <- colnames(object$X)
    names(dimnames(result))[1L] <- "predictor"
  } else if (type == "ranef") {
    if (!any(ranef_parameters))
      stop("cannot extract ranef for model with no modeled parameters")
    
    ranef <- get_samples(object$parametric[ranef_parameters,,,drop = FALSE],
                         include_warmup, only_warmup)
    
    # An array for each grouping factor, the predictors of all of its terms in
    # one, as lme4's ranef() has them. The effects are stored term by term, a
    # level's predictors together.
    reTrms <- object$reTrms
    predictor_rows <- function(j)
      matrix(seq.int(reTrms$Gp[j] + 1L, reTrms$Gp[j + 1L]), length(reTrms$cnms[[j]]))
    result <- Map(function(terms, group) {
      rows <- do.call(rbind, lapply(terms, predictor_rows))
      array(ranef[rows,,,drop = FALSE], c(dim(rows), dim(ranef)[-1L]),
            dimnames = list(
              predictor = unlist(reTrms$cnms[terms], use.names = FALSE),
              group = levels(group),
              iterations = NULL,
              chains = dimnames(ranef)[[3L]]))
    }, group_factor_terms(reTrms), reTrms$flist)
  } else if (type == "Sigma") {
    thetas <- get_samples(object[[draws]][Sigma_parameters,,,drop = FALSE],
                          include_warmup, only_warmup)
    numRanefPerGroupingFactor <- unname(lengths(object$reTrms$cnms))
    nms <- names(object$reTrms$cnms)
    Sigma <- apply(thetas, c(2L, 3L), function(theta) mkVarCorr(sc = 1, object$reTrms$cnms, numRanefPerGroupingFactor, theta, nms))
    result <- lapply(seq_along(Sigma[[1L]]), function(j) {
      raw <- sapply(Sigma, function(Sigma.i) Sigma.i[[j]])
      array(raw, c(NROW(Sigma[[1L]][[j]]), NCOL(Sigma[[1L]][[j]]), NROW(Sigma), NCOL(Sigma)),
            dimnames = list(rownames(Sigma[[1L]][[j]]), colnames(Sigma[[1L]][[j]]),
                            iterations = NULL, chains = dimnames(thetas)[[3L]]))
    })
    # one matrix for each term of the formula, with diag(x | g)'s variances on
    # its diagonal
    terms <- written_group_terms(object$reTrms)
    result <- lapply(unname(terms), function(parts) {
      if (length(parts) == 1L) return(result[[parts]])
      p <- length(parts)
      columns <- unlist(object$reTrms$cnms[parts], use.names = FALSE)
      variances <- array(0, c(p, p, dim(result[[1L]])[3:4]),
                         dimnames = c(list(columns, columns), dimnames(result[[1L]])[3:4]))
      for (k in seq_len(p)) variances[k, k, , ] <- result[[parts[k]]]
      variances
    })
    names(result) <- if (anyDuplicated(names(terms))) make.names(names(terms), unique = TRUE) else names(terms)
  } else if (type == "sigma") {
    # test that this exists is above
    result <- get_samples(object[[draws]][sigma_parameters,,,drop = FALSE],
                          include_warmup, only_warmup)
    result <- matrix(result, dim(result)[2L], dim(result)[3L], dimnames = dimnames(result)[2L:3L])
  } else if (type %in% c("varcount", "k", "parametric")) {
    if (type %in% "varcount")
      result <- get_samples(object$bart_varcount, include_warmup, only_warmup)
    else
      result <- get_samples(object[[type]], include_warmup, only_warmup)
  }
  # return parametric components early, as they don't require building model matrices
  if (type %in% c("fixef", "ranef", "sigma", "Sigma", "k", "varcount", "parametric")) {
    if (combine_chains) {
      if (is.list(result)) {
        result <- lapply(result, combine_chains_f)
      } else {
        result <- combine_chains_f(result)
      }
    }
    
    return(result)
  }
  
  if (type == "ppd" && sample == "test" && !is.null(object$test$weights_refusal))
    stop("type = \"ppd\" needs the weights of the test sample, and ", object$test$weights_refusal,
         "; or use predict() with 'weights'", call. = FALSE)

  # refuses a fit that stored no per-draw BART component
  bart_sample_chain_dims(object)
  # The parts the result is made of. A part the offset replaces is none of the
  # expected value's: the offset is added in its place.
  parts <- model_parts(object)
  
  offset <- NULL
  # The data for the fitted model will always be subsetted to only the
  # complet cases, across all three possible data frames/matrices.
  #
  # However, with na.action == na.exclude, it is reasonable to
  # return predictions for sub-components of the model when they
  # have additional data: each parametric component is reported on the
  # frame's rows, less those it has a missing value on itself. That holds
  # for a component with no missing value of its own as well, whose design
  # in the fit is cut to the rows the model keeps. A row another component
  # dropped is missing in a component all the same where it holds a level,
  # of a fixed factor or of a grouping factor, that no kept row holds: the
  # fit has nothing to give it.
  unseen_random <- FALSE
  
  if (sample == "train") {
    na.action.fixed  <- attr(object$frame, "na.action.fixed")
    na.action.bart   <- attr(object$frame, "na.action.bart")
    na.action.random <- attr(object$frame, "na.action.random")
    na.action.all    <- attr(object$frame, "na.action.all")
    n_all <- nrow(object$frame)
    excluded <- inherits(na.action.all, "exclude")
    # The model frame of a component on the rows it has no missing value on:
    # the frame's rows less 'dropped', its columns under the names the terms
    # give them, so that a transformed term or an offset() is found and not
    # evaluated again, and its factors on the levels those rows hold, as the
    # frame the fit built the component's design from had them.
    component_frame <- function(dropped) {
      frame <- object$frame
      if (length(dropped) > 0L) frame <- frame[-dropped,,drop = FALSE]
      for (name in names(frame)[vapply(frame, is.factor, NA)])
        if (!all(levels(frame[[name]]) %in% frame[[name]]))
          frame[[name]] <- frame[[name]][, drop = TRUE]
      frame
    }
        
    if (!is.null(object$offset) && length(object$offset) > 0L)
      offset <- pad_kept_rows(object, object$offset, NA_real_)
    
    if (parts[["fixef"]]) {
      if (!excluded) {
        X <- object$X
      } else {
        frame <- component_frame(na.action.fixed)
        X <- fixed_model_matrix(formula(object, type = "fixed"), frame, attr(object$X, "contrasts"))
        kept <- setdiff(seq_len(n_all), na.action.fixed) %not_in% na.action.all
        unseen_fixed <- Reduce(`|`, lapply(frame[names(attr(X, "contrasts"))], function(x)
          x %not_in% x[kept]), FALSE)
        # the fit's columns: no intercept, and none it dropped as dependent
        X <- X[, colnames(object$X), drop = FALSE]
        X[unseen_fixed, ] <- NA_real_
      }
    }
    if (parts[["ranef"]]) {
      if (!excluded) {
        reTrms <- object$reTrms
      } else {
        reTrms <- mkReTrms(findbars(RHSForm(read_formula(object))), component_frame(na.action.random))
        unseen_random <- Reduce(`|`, lapply(names(reTrms$flist), function(name)
          reTrms$flist[[name]] %not_in% levels(object$reTrms$flist[[name]])), FALSE)
      }
    }
    if (excluded) {
      n_obs_bart <- if (!is.null(object$bart_train)) dim(object$bart_train)[1L] else nrow(object$bartData@x)
      if (n_obs_bart != n_all - length(na.action.bart) && type == "indiv.bart")
        warning("cannot obtain training predictions for rows where BART component has no NAs but other components do; add to test data instead")
      # The bart training result will always be of size N - na.action.all, even if
      # the bart training frame can have more rows.
      na.action.bart <- na.action.all
    }
  } else {
    na.action.fixed  <- object$test$na.action.fixed
    na.action.bart   <- object$test$na.action.bart
    na.action.random <- object$test$na.action.random
    na.action.all <- object$test$na.action.all
    n_all <- nrow(object$test$frame)
    
    if (parts[["fixef"]]) X <- object$test$X
    if (parts[["ranef"]]) reTrms <- object$test$reTrms
    if (!is.null(object$test$offset) && length(object$test$offset) > 0L)
      offset <- object$test$offset
  }
  
  indiv.fixef <- indiv.ranef <- indiv.bart <- 0
  if (type %in% c("ev", "ppd", "indiv.fixef") && parts[["fixef"]]) {
    indiv.fixef <- fitted_fixed(object, X, include_warmup_orig)
    
    if (inherits(na.action.fixed, "exclude") && !is.null(dim(indiv.fixef))) {
      indiv.fixef.all <- array(NA_real_, c(n_all, dim(indiv.fixef)[-1L]), dimnames(indiv.fixef))
      indiv.fixef.all[-na.action.fixed,,] <- indiv.fixef
      indiv.fixef <- indiv.fixef.all
    }
  }
  if (type %in% c("ev", "ppd", "indiv.ranef") && parts[["ranef"]]) {
    # the training sample holds no level to sample an effect for
    indiv.ranef <- fitted_random(object, reTrms, include_warmup_orig,
                                 sample_new_levels && sample == "test")
    if (any(unseen_random)) indiv.ranef[unseen_random,,] <- NA_real_
    
    if (inherits(na.action.random, "exclude") && !is.null(dim(indiv.ranef))) {
      indiv.ranef.all <- array(NA_real_, c(n_all, dim(indiv.ranef)[-1L]), dimnames(indiv.ranef))
      indiv.ranef.all[-na.action.random,,] <- indiv.ranef
      indiv.ranef <- indiv.ranef.all
    }
  }
  
  if (type == "indiv.bart" || (type %in% c("ev", "ppd") && parts[["bart"]])) {
    if (bart_needs_recompute(object, sample)) {
      # store = "trees": replay the kept trees over the (training / test) design
      # to reproduce the block that was not stored. The trees carry only the
      # post-warmup draws, so warmup access is not recompute-able.
      if (isTRUE(include_warmup) || only_warmup)
        stop("cannot return warmup BART draws for a fit created with store = \"trees\"; ",
             "the kept trees reproduce only the post-warmup draws", call. = FALSE)
      indiv.bart <- recompute_bart_block(object, sample)
    } else {
      indiv.bart <- if (sample == "train")
        get_samples(object$bart_train, include_warmup, only_warmup)
      else
        get_samples(object$bart_test, include_warmup, only_warmup)
    }

    if (inherits(na.action.bart, "exclude") && !is.null(dim(indiv.bart))) {
      indiv.bart.all <- array(NA_real_, c(n_all, dim(indiv.bart)[-1L]), dimnames(indiv.bart))
      indiv.bart.all[-na.action.bart,,] <- indiv.bart
      indiv.bart <- indiv.bart.all
    }
  }
  
  if (type %in% c("ev", "ppd")) {
    # indiv.bart/indiv.fixef/indiv.ranef are full n x draws x chains arrays,
    # or 0 for a part the model lacks or the offset replaces. Once dim/
    # dimnames are attached, R's arithmetic can no longer reuse an operand's
    # buffer for the answer, so a chain of k "+"s costs k full-size
    # allocations. Stripping dim/dimnames before summing - same terms, same
    # left-to-right order - lets the unbound intermediate sums be reused in
    # place; dim/dimnames are reattached once, on the finished sum, instead of
    # on every partial one.
    # ... with one wrinkle: a term that is 0 carries no dim, so the shape is
    # read from the first that holds the full array. Only dim()/dimnames() are
    # read here, never the array itself: binding one would raise its reference
    # count and turn the dim-stripping below into the full-size copy this avoids.
    result_dim <- dim(indiv.bart)
    result_dimnames <- dimnames(indiv.bart)
    if (is.null(result_dim)) {
      result_dim <- dim(indiv.fixef)
      result_dimnames <- dimnames(indiv.fixef)
    }
    if (is.null(result_dim)) {
      result_dim <- dim(indiv.ranef)
      result_dimnames <- dimnames(indiv.ranef)
    }
    dim(indiv.bart) <- dim(indiv.fixef) <- dim(indiv.ranef) <- NULL

    result <- if (!is.null(offset))
      indiv.bart + indiv.fixef + indiv.ranef + offset
    else
      indiv.bart + indiv.fixef + indiv.ranef

    dim(result) <- result_dim
    dimnames(result) <- result_dimnames
    # a test row the fit dropped, as a treatment fit's counterfactual rows
    # follow the fit's own, is missing in every part
    if (sample == "test" && inherits(na.action.all, "exclude") && length(result_dim) == 3L)
      result[as.vector(na.action.all), , ] <- NA_real_
  } else {
    result <- switch(type,
                     indiv.fixef = indiv.fixef,
                     indiv.ranef = indiv.ranef,
                     indiv.bart  = indiv.bart,
                     varcount    = object$bart_varcount,
                     ranef       = object$ranef,
                     fixef       = object$fixef,
                     Sigma       = object$Sigma,
                     sigma       = object$sigma,
                     k           = object$k)
  }

  if (type %in% c("ev", "ppd") && is_bernoulli)
    result <- inverse_link(object$family)(result)
  if (type %in% "ppd") {
    weights <- if (sample == "test") {
      # the test frame holds every row, and under na.omit the sample only the
      # rows no component dropped
      test_weights <- object$test$frame[["(weights)"]]
      if (length(test_weights) > 0L && length(na.action.all) > 0L && !inherits(na.action.all, "exclude"))
        test_weights[-as.vector(na.action.all)]
      else {
        # a dropped row's draws are NA whatever its weight
        if (length(test_weights) > 0L && length(na.action.all) > 0L)
          test_weights[as.vector(na.action.all)] <- 1
        test_weights
      }
    } else {
      pad_kept_rows(object, object$weights, 1)
    }
    if (sample == "test" && length(object$weights) > 0L && !is_bernoulli_fit(object) &&
        is.null(object$test$frame[["(weights)"]]))
      warn_ppd_without_weights(object, object$test$weights_columns, "test")
    result <- draw_ppd(object, result, weights)
  }
    
  if (combine_chains) {
    if (is.list(result)) {
      result <- lapply(result, combine_chains_f)
    } else {
      result <- combine_chains_f(result)
    }
  }
  
  result
}



.message_env <- new.env(parent = emptyenv())

# Retained-bytes level at which fit assembly points a store = "fits" user at
# store = "trees". One gigabyte separates fits whose per-draw BART blocks
# dominate the object from small fits, where "fits" remains the recommended
# choice (the recompute crossover is far lower, but below this the absolute
# cost is too small to interrupt anyone over).
bart_store_nudge_bytes <- 2^30

nudge_if_bart_store_large <- function(bytes) {
  if (bytes > bart_store_nudge_bytes && !isTRUE(.message_env$bart_store)) {
    .message_env$bart_store <- TRUE
    message(sprintf(
      "fit retains %.1f GB of per-draw BART fits; store = \"trees\" drops them and recomputes on access - extract, fitted, and predict work unchanged (once per session)",
      bytes / 2^30))
  }
  invisible(NULL)
}

fitted.stan4bartFit <-
  function(object,
           type = c("ev", "ppd", "fixef", "indiv.fixef", "ranef", "indiv.ranef",
                    "indiv.bart", "sigma", "Sigma", "k", "varcount", "parametric",
                    "callback"),
           sample = c("train", "test"),
           sample_new_levels = TRUE,
           ...)
{
  warn_unused_arguments(list(...), names(formals(fitted.stan4bartFit)))

  type <- match_type(type, eval(formals(fitted.stan4bartFit)$type))
  sample <- match.arg(sample)
  refuse_replaced_part(object, type, "fitted")
  refuse_unstored_draws(object, type, "fitted")

  if (type == "ppd" && !isTRUE(.message_env$ppd_mean)) {
    .message_env$ppd_mean <- TRUE
    message("the \"ppd\" mean equals the \"ev\" mean",
            if (any(object$weights == 0)) ", except at the rows of weight 0, which are NA",
            "; fitted(type = \"ev\") computes it exactly and faster (once per session)")
  }

  # store = "trees": for the BART-bearing linear surfaces, stream the posterior
  # mean in row-blocks so peak memory stays block_n x draws x chains rather than
  # materializing the full recomputed block that extract() would (M2). ppd is a
  # sampled quantity and the parametric-only types never read the bart block, so
  # both fall through to the extract()-then-average path below.
  if (type %in% c("ev", "indiv.bart") && bart_needs_recompute(object, sample))
    return(fitted_bart_streamed(object, type, sample, sample_new_levels))

  samples <- extract(object, type, sample, combine_chains = TRUE, sample_new_levels = sample_new_levels)

  average_samples_f <- function(x) {
    if (is.array(x)) {
      d <- dim(x)
      l_d <- length(d)
      if (l_d == 2L) {
        # matches apply(x, 1L, mean) - row means over the combined
        # iterations:chains column margin
        rowMeans(x)
      } else {
        # matches apply(x, seq(1L, l_d - 1L), mean) - average over the last
        # (iterations:chains) margin only; reshape to a 2D matrix so a single
        # rowMeans pass replaces the per-margin apply loop, then restore shape
        dn <- dimnames(x)
        dim(x) <- c(prod(d[-l_d]), d[l_d])
        result <- rowMeans(x)
        dim(result) <- d[-l_d]
        if (!is.null(dn)) dimnames(result) <- dn[-l_d]
        result
      }
    } else if (is.matrix(x)) {
      rowMeans(x)
    } else {
      mean(x)
    }
  }
  
  if (is.list(samples)) {
    result <- lapply(samples, average_samples_f)
  } else {
    result <- average_samples_f(samples)
  }
  result
}

# Posterior-mean fitted surface for a store = "trees" fit, computed by streaming
# row-blocks so no full n x draws x chains block is ever held (M2). For each
# block the BART draws are recomputed from the kept trees and the parametric
# fixef/ranef surfaces are evaluated on the same rows (by subsetting their design
# matrices, which keeps them block-sized too); the block is transformed by the
# response family and reduced to one posterior mean per observation. Matches the
# store = "fits" fitted() to numerical tolerance. The rarer training-side cases
# extract() handles specially - an offset that replaces a part or na.exclude gaps -
# fall back to the materializing path (correct, just not memory-bounded).
fitted_bart_streamed <- function(object, type, sample, sample_new_levels) {
  is_bernoulli <- object$family$family == "binomial"

  # the rows any component dropped, for the training sample: under na.exclude
  # extract() reports them as missing
  na_bart <- if (sample == "train") attr(object$frame, "na.action.all") else object$test$na.action.all
  offset  <- if (sample == "train") object$offset else object$test$offset

  parts <- model_parts(object)
  X.fixef <- if (sample == "train") object$X else object$test$X
  reTrms  <- if (sample == "train") object$reTrms else object$test$reTrms
  # streaming needs the fixef/ranef designs for the requested sample; if a
  # parametric contribution ev requires is present but its design is not
  # available to evaluate per-block (or an offset replaces a component, or
  # na.exclude leaves gaps), fall back to the full-materialization path so no
  # contribution is silently dropped.
  cannot_stream <- (type == "ev" && ((parts[["fixef"]] && is.null(X.fixef)) ||
                                     (parts[["ranef"]] && is.null(reTrms))))
  if (cannot_stream ||
      (length(object$offset) > 0L && object$offset_type != "default") ||
      inherits(na_bart, "exclude")) {
    samples <- extract(object, type, sample, combine_chains = TRUE, sample_new_levels = sample_new_levels)
    return(if (!is.null(dim(samples))) apply(samples, seq_len(length(dim(samples)) - 1L), mean) else mean(samples))
  }

  X.bart <- if (sample == "train") object$bartData@x else object$bartData@x.test
  n_obs  <- nrow(X.bart)
  dims   <- bart_sample_chain_dims(object)
  M      <- dims[1L] * dims[2L]

  add_fixef <- type == "ev" && parts[["fixef"]] && !is.null(X.fixef)
  add_ranef <- type == "ev" && parts[["ranef"]]
  ev_offset <- if (type == "ev" && length(offset) > 0L) offset else NULL

  # bound peak at ~2e6 doubles (~16 MB) of recomputed draws per block
  block   <- max(1L, min(n_obs, as.integer(ceiling(2e6 / max(1L, M)))))
  result  <- numeric(n_obs)
  start   <- 1L
  while (start <= n_obs) {
    idx <- seq.int(start, min(start + block - 1L, n_obs))
    ev_b <- recompute_bart_block(object, sample, rows = idx)
    if (add_fixef)
      ev_b <- ev_b + fitted_fixed(object, X.fixef[idx, , drop = FALSE], FALSE)
    if (add_ranef) {
      reTrms_b <- reTrms
      reTrms_b$Zt <- reTrms$Zt[, idx, drop = FALSE]
      ev_b <- ev_b + fitted_random(object, reTrms_b, FALSE, sample_new_levels)
    }
    if (!is.null(ev_offset)) ev_b <- ev_b + ev_offset[idx]
    if (type == "ev" && is_bernoulli) ev_b <- inverse_link(object$family)(ev_b)
    result[idx] <- rowMeans(matrix(ev_b, length(idx), M))
    start <- start + block
  }
  result
}

fitted_fixed <- function(object, x, include_warmup)
{
  fixef <- extract(object, "fixef", include_warmup = include_warmup, combine_chains = TRUE)
  
  a <- colnames(x)
  b <- dimnames(fixef)$predictor
  if (any(a %not_in% b))
    stop("newdata missing old fixef names: '", paste0(a[a %not_in% b], collapse = "', '"), "'")
  if (any(b %not_in% a))
    stop("newdata has unrecognized fixef names: '", paste0(b[b %not_in% a], collapse = "', '"), "'")
  if (any(a != b)) {
    warning("newdata columns not in same order as training data")
    x <- x[,b,drop = FALSE]
  }
  
  # b_0 + b_1 * (x_1 - mean(x_1)) + ... = 
  # b_0 - b_1 * mean(x_1) - b_2 * mean(x_2) + 
  
  x_means <- object$X_means
  
  keep_cols <- names(x_means) != "(Intercept)"
  # If there is an intercept, center_x sweeps out the column means and bundles it into
  # that term. If there is not, x is used un-centered.
  #intercept_delta <- 
  #  if (!all(keep_cols))
  #    apply(fixef[keep_cols,,drop = FALSE] * x_means[keep_cols], 2L, sum)
  #  else
  #    0
  
  # stan4bart will always have an intercept, although it should never be present in the x matrix
  intercept_delta <- apply(fixef[keep_cols,,drop = FALSE] * x_means[keep_cols], 2L, sum)
  
  n_obs     <- nrow(x)
  # n_warmup  <- dim(object$warmup$bart_train)[2L]
  # n_samples <- dim(object$bart_train)[2L]
  n_chains  <- bart_sample_chain_dims(object)[2L]
  n_samples <- ncol(fixef) %/% n_chains
  
  array(t(t(x %*% fixef) - intercept_delta),
        c(n_obs, n_samples, n_chains),
          dimnames = list(observation = NULL, sample = NULL, chain = NULL))
}

# Each draw's lower-triangular factor L, L L' the covariance, of the effects of
# each grouping factor's terms, in the order extract(type = "ranef") has them:
# blocks of zeros between two terms. A predictors x predictors x draws x chains
# array per grouping factor, read from the stored factor itself: the covariance
# L L' cannot be factored again where a predictor's mean is far from zero for
# its spread, which leaves two effects correlated at -1 to rounding.
group_covariance_factors <- function(object, include_warmup)
{
  theta_rows <- grep("^theta_L\\.", dimnames(object$parametric)[[1L]])
  theta <- get_samples(object$parametric[theta_rows,,,drop = FALSE], !isFALSE(include_warmup),
                       identical(include_warmup, "only"))
  p <- lengths(object$reTrms$cnms, use.names = FALSE)
  term_end <- cumsum(p * (p + 1L) / 2L)
  lapply(group_factor_terms(object$reTrms), function(terms) {
    q <- sum(p[terms])
    result <- array(0, c(q, q, dim(theta)[-1L]))
    offset <- 0L
    for (j in terms) {
      lower <- lower.tri(diag(p[j]), diag = TRUE)
      at <- offset + seq_len(p[j])
      values <- theta[term_end[j] - sum(lower) + seq_len(sum(lower)),,,drop = FALSE]
      block <- matrix(0, p[j]^2L, prod(dim(theta)[-1L]))
      block[which(lower),] <- values
      result[at, at, , ] <- block
      offset <- offset + p[j]
    }
    result
  })
}

fitted_random <- function(object, reTrms, include_warmup, sample_new_levels)
{
  term_levels <- function(reTrms) lapply(reTrms$flist, levels)[attr(reTrms$flist, "assign")]
  # quick version if the new data have the same form as that fitted in the model
  if (identical(reTrms$cnms, object$reTrms$cnms) && identical(term_levels(reTrms), term_levels(object$reTrms))) {
    b_rows <- grep("^b\\.", dimnames(object$parametric)[[1L]])
    # the draws asked for: the sampling ones, the warmup ones, or both
    b_draws <- get_samples(object$parametric[b_rows,,,drop = FALSE], !isFALSE(include_warmup),
                           identical(include_warmup, "only"))
    b_mat <- matrix(b_draws, length(b_rows), prod(dim(b_draws)[-1L]))
    return(array(
      Matrix::crossprod(reTrms$Zt, b_mat), c(ncol(reTrms$Zt), dim(b_draws)[2L:3L]),
        dimnames = list(observation = NULL, iterations = NULL, chain = dimnames(object$parametric)$chain)
    ))
  }

  n_obs <- ncol(reTrms$Zt)
  
  ns.re <- names(re <- extract(object, "ranef", include_warmup = include_warmup, combine_chains = FALSE))
  n_samples <- dim(re[[1L]])[3L]
  n_chains  <- dim(re[[1L]])[4L]
  
  nRnms <- names(Rcnms <- reTrms$cnms)
  if (!all(nRnms %in% ns.re)) 
    stop("grouping factors specified in re.form that were not present in original model")
  
  new_levels <- lapply(reTrms$flist, function(x) levels(factor(x)))
  
  factors <- group_covariance_factors(object, include_warmup)
  re_x <- Map(function(r, n, L) levelfun(r, n, sample_new_levels, L), 
              re[names(new_levels)], new_levels, factors[names(new_levels)])
  get_re <- function(rname, cnms) {
    nms <- dimnames(re[[rname]])$predictor
    if (identical(cnms, "(Intercept)") && length(nms) == 1 && grepl("^s(.*)$", nms)) {
      cnms <- nms
    }
    miss_names <- setdiff(cnms, nms)
    if (length(miss_names) > 0) {
      stop("random effects specified in re.form that were not present in original model ",
           paste(miss_names, collapse = ", "))
    }
    re_x[[rname]][cnms,,,,drop = FALSE]
  }
  re_new <- Map(get_re, nRnms, Rcnms)
  
  n_groups_at_level.test <- sapply(re_new, function(x) dim(x)[1L])
  n_ranef_at_level.test  <- sapply(re_new, function(x) dim(x)[2L])
  
  # put the dimensions of the random effects at the end so that they can be combined on
  # a per-sample, per-chain basis with the other random effects
  # then permute back to original
  b <- aperm(array(unlist(lapply(re_new, function(x) aperm(x, c(3L, 4L, 1L, 2L)))),
             c(n_samples, n_chains, sum(n_groups_at_level.test * n_ranef_at_level.test))), c(3L, 1L, 2L))
  
  # b_rows <- grep("^b\\.", rownames(object$chain_results[[1L]]$sample$parametric$raw))
  # all(b[,,1] == object$chain_results[[1L]]$sample$parametric$raw[b_rows,])
  # all(b[,,2] == object$chain_results[[2L]]$sample$parametric$raw[b_rows,])
  
  b_mat <- matrix(b, dim(b)[1L], prod(dim(b)[-1L]))
  Zb <- Matrix::crossprod(reTrms$Zt, b_mat) # getting a memory error on this
  
  array(Zb, c(n_obs, n_samples, n_chains),
        dimnames = list(observation = NULL, iterations = NULL, chain = dimnames(re_new[[1L]])$chains))
}

# response residuals, as lm's and dbarts's own: the observed response less the
# posterior mean of its expected value, on the rows fitted() reports, which
# under na.exclude are the frame's with the dropped rows missing
residuals.stan4bartFit <- function(object, ...)
{
  warn_unused_arguments(list(...), names(formals(residuals.stan4bartFit)))
  pad_kept_rows(object, object$y, NA_real_) - fitted(object, type = "ev", sample = "train")
}

# The form of weights given to predict, whatever the type: numbers, one value
# or one per row. Numeric is asked first, so a character or factor value is
# told it must be numeric; 'logical_ok' also lets a logical one pass, read as 1
# and 0 as predict.lm reads its weights, which the weights of a fit or of test
# rows, numbers by the fit's own rule, do not. 'n' is NULL where the rows are
# not yet known: the length is then left to a later call. 'instead' is what the
# user can do.
refuse_weights_form <- function(weights, n, what, row, logical_ok = FALSE, instead = NULL) {
  instead <- if (!is.null(instead)) paste0("; ", instead)
  if (!is.numeric(weights) && !(logical_ok && is.logical(weights)))
    stop(what, if (logical_ok) paste0(" must be numeric or logical, not ",
                                      if (is.factor(weights)) "a factor" else paste0("a ", class(weights)[1L]))
              else " must be numeric", instead, call. = FALSE)
  if (!is.null(dim(weights)) || (!is.null(n) && !length(weights) %in% c(1L, n)))
    stop(what, " must be one number or one per ", row, if (!is.null(n)) paste0(" (", n, ")"),
         instead, call. = FALSE)
  invisible(NULL)
}

# The weights a predictive draw reads at 'n' rows: one number or one per row,
# held to the fit's rule for them. A missing weight is refused, naming its
# rows, since a draw has nothing to read there; 'what' names the weights in a
# refusal, 'row' what its rows are of and 'from' what to drop them from. Rows
# in 'exempt' are ones the fit dropped, which draw nothing: a weight missing
# there is let pass, and read as 1. 'logical_ok' is for weights the caller
# gave, which may be logical.
predictive_weights <- function(object, weights, n, what, row, from, exempt = integer(0L),
                               logical_ok = FALSE) {
  refuse_weights_form(weights, n, what, row, logical_ok)
  weights <- rep_len(as.double(weights), n)
  missing_rows <- setdiff(which(is.na(weights)), exempt)
  if (length(missing_rows) > 0L)
    stop(missing_test_rows_message("weight", missing_rows, from, row), call. = FALSE)
  weights[intersect(which(is.na(weights)), exempt)] <- 1
  refuse_weight_values(weights, object$family$family == "binomial", what)
  weights
}

# A binary fit's weights are 0 or 1, which keep a row or hold it out: its
# predictive draw reads no weight as a precision, so nothing is assumed.
is_bernoulli_fit <- function(object) object$family$family == "binomial"

# The warning that predictive draws are asked at rows of a weighted fit that
# have no weights, which are drawn at weight 1. 'columns' are the columns
# that the fit's weights need and the rows lack, none where the weights were a
# value; 'to' names where to add them. One that a column may look up has no
# value for each row to add.
warn_ppd_without_weights <- function(object, columns, to) {
  needs <- object$weights_requirements
  is_table <- length(needs$columns$weights) > 1L && any(columns %in% needs$outside)
  warning("predictive draws at rows with no weights assume weight 1",
          if (length(columns) > 0L)
            paste0("; add the column", if (length(columns) > 1L) "s", " ",
                   paste0("'", columns, "'", collapse = ", "), " to '", to, "'"),
          if (is_table) ", or, for a lookup table, give predict() 'weights'",
          call. = FALSE)
}

predict.stan4bartFit <-
  # 'offset' must stay behind the defaulted arguments: undefaulted and third,
  # it captures a positionally-supplied 'type', e.g. predict(fit, newdata, "ev").
  function(object, newdata,
           type = c("ev", "ppd", "indiv.fixef", "indiv.ranef", "indiv.bart"),
           combine_chains = TRUE,
           sample_new_levels = TRUE,
           offset,
           weights = NULL,
           na.action = dbarts::na.keepPredictors,
           ...)
{
  warn_unused_arguments(list(...), names(formals(predict.stan4bartFit)))
  
  type <- match_type(type, eval(formals(predict.stan4bartFit)$type))
  
  if (length(combine_chains) > 1 || !is.logical(combine_chains) || is.na(combine_chains))
    stop("'combine_chains' must be TRUE or FALSE")
  
  mc <- match.call()
  refuse_replaced_part(object, type, "predict")
  refuse_unstored_draws(object, type, "predict")

  weights <- row_values(weights)
  if (!is.null(mc[["offset"]])) offset <- row_values(offset)
  # the form of the weights is asked at every type, as dbarts asks it; their
  # values only where a draw reads them
  if (!is.null(weights))
    refuse_weights_form(weights, NULL, "'weights'", "row", TRUE)

  if (is.null(mc[["newdata"]]) || is.null(newdata)) {
    # the training rows are drawn at the offset the fit read; predict() does
    # not replace it as dbarts's does, so one given here would be ignored
    if (!is.null(mc[["offset"]]))
      stop("'offset' is read only with 'newdata'; without it predict() gives the draws at the training rows, ",
           "at the offset the fit was given", call. = FALSE)
    if (is.null(weights))
      return(extract(object, type = type, combine_chains = combine_chains))
    if (type != "ppd") {
      refuse_weights_form(weights, length(pad_kept_rows(object, object$y, NA_real_)),
                          "'weights'", "training row", TRUE)
      return(extract(object, type = type, combine_chains = combine_chains))
    }
    # the training rows drawn at the weights given, in place of the fit's; the
    # rows an na.exclude fit dropped draw nothing, so a weight missing there
    # is no refusal
    result <- extract(object, type = "ev", combine_chains = FALSE)
    dropped <- attr(object$frame, "na.action.all")
    weights <- predictive_weights(object, weights, dim(result)[1L], "'weights'",
                                  "training row", NULL,
                                  if (inherits(dropped, "exclude")) as.vector(dropped) else integer(0L),
                                  logical_ok = TRUE)
    result <- draw_ppd(object, result, weights)
    return(if (combine_chains) combine_chains_f(result) else result)
  }
  
  testFrames <- switch(type,
                       indiv.fixef = "fixed",
                       indiv.ranef = "random",
                       indiv.bart  = "bart",
                       "all")
  frame <- new_model_frame(object, newdata, testFrames)
  if (type %not_in% c("ev", "ppd") && !is.null(mc[["offset"]]) && !is.null(offset))
    warning("arguments not used: 'offset' (type = \"", type,
            "\" does not add it; only \"ev\" and \"ppd\" do)", call. = FALSE)
  # A draw reads the weights given, or with none the fit's weights read from
  # the new data's columns; new data without them draw at weight 1.
  n_rows <- nrow(frame)
  if (!is.null(weights))
    refuse_weights_form(weights, n_rows, "'weights'", "newdata row", TRUE)
  weights_named <- "'weights'"
  weights_from <- "'newdata' and 'weights'"
  if (type != "ppd") {
    weights <- NULL
  } else if (is.null(weights)) {
    weights_named <- paste0("the weights read from 'newdata' (", deparse1(object$call$weights), ")")
    weights_from <- "'newdata', or state the weights in 'weights'"
    weights <- weights_on_rows(object, newdata, n_rows, weights_named, "newdata row",
                               "state the weights in 'weights'")
    if (is.null(weights) && length(object$weights) > 0L && !is_bernoulli_fit(object))
      warn_ppd_without_weights(object, lacking_weights_columns(object, newdata), "newdata")
  }
  # The fit's offset at the new rows, as predict.lm forms it: its offset() terms
  # and its offset argument evaluated there, plus the offset given. An argument
  # with no value there, as a plain vector, which is the training rows' own, is
  # refused unless an offset is given, which stands in for it.
  given <- NULL
  if (type %in% c("ev", "ppd")) {
    argument <- offset_argument_value(object, newdata, n_rows)
    if (!is.null(argument) && !is.numeric(argument) && is.null(mc[["offset"]]))
      refuse_offset_elsewhere(object, "newdata", "give predict an 'offset' to use in its place",
                              same_rows = ", or leave 'newdata' out if they are the training rows")
    given <- if (!is.null(mc[["offset"]])) offset
    if (!is.null(given)) {
      if (!is.numeric(given) && !(is.logical(given) && all(is.na(given))))
        stop("'offset' must be numeric", call. = FALSE)
      if (!length(given) %in% c(1L, n_rows))
        stop("'offset' must be one number or one per row of 'newdata' (", n_rows, ")", call. = FALSE)
      given <- as.double(given)
    }
    if (is.numeric(argument))
      given <- if (is.null(given)) argument else argument + given
  }

  index <- NULL
  if (!is.null(na.action) && !keeps_predictors(na.action)) {
    na.action <- dbarts_internal("resolvePredictNaAction")(na.action)
    # What na.pass has no prediction for. Another function can leave out a row
    # that cannot be read, as one with a new level.
    lacking <- NULL
    if (identical(na.action, stats::na.pass)) {
      lacking <- unrouted_rows(object, frame, testFrames)
      if (type %in% c("ev", "ppd") && !is.null(model.offset(frame)))
        lacking <- lacking | is.na(model.offset(frame))
    }
    taken <- taken_new_rows(frame, na.action, given, weights, lacking)
    given <- taken$offset
    weights <- taken$weights
    frame <- taken$frame
    index <- taken$index
    if (nrow(frame) == 0L) {
      # a row of the fit stands in, so that the result has its draws, and is cut
      own <- model.frame(object, type = "all")
      frame <- own[setdiff(seq_len(nrow(own)), attr(object$frame, "na.action.all"))[1L], , drop = FALSE]
      if (is.null(index)) index <- integer(0L)
      given <- if (is.null(given)) NULL else 0
      weights <- if (is.null(weights)) NULL else 1
      restore_seed <- dbarts_internal("protectRandomSeed")()
      on.exit(restore_seed(), add = TRUE)
    }
  }
  n_rows <- nrow(frame)
  if (!is.null(weights))
    weights <- predictive_weights(object, weights, n_rows, weights_named, "newdata row", weights_from,
                                  logical_ok = TRUE)
  testData <- dbarts_internal("withPredictAdvice")(getTestDataFrames(object, frame, type = testFrames, from_frame = TRUE))

  # the parts the prediction is made of, the offset added in place of one it
  # replaces
  parts <- model_parts(object)
  is_bernoulli <- object$family$family == "binomial"
  
  indiv.fixef <- indiv.ranef <- indiv.bart <- 0
  if (type %in% c("ev", "ppd", "indiv.fixef")) {
    if (!is.null(testData$X) && parts[["fixef"]]) {
      indiv.fixef <- fitted_fixed(object, testData$X, FALSE)
    } else {
      if (type == "indiv.fixef")
        stop("predict called with type 'indiv.fixef', but model does not include fixed effect terms")
      indiv.fixef <- 0
    }
  }
  if (type == "indiv.bart" || (type %in% c("ev", "ppd") && parts[["bart"]])) {
    require_kept_trees(object, "predicting the bart component")
    # predictions arrive on the original response scale: the restored sampler
    # holds every chain's fit transform
    indiv.bart <- predict_bart_chains(object, testData$X.bart)
    dimnames(indiv.bart) <-  list(observation = NULL, sample = NULL, chain = NULL)
  }
  if (type %in% c("ev", "ppd", "indiv.ranef")) {
    
    if (!is.null(testData$reTrms) && parts[["ranef"]]) {
      indiv.ranef <- fitted_random(object, testData$reTrms, FALSE, sample_new_levels)
    } else {
      if (type == "indiv.ranef")
        stop("predict called with type 'indiv.ranef', but model does not include random effect terms")
      indiv.ranef <- 0
    }
  }
  
  
  if (type %in% c("ev", "ppd")) {
    offset <- row_values(model.offset(testData$frame))
    if (!is.null(given))
      offset <- if (is.null(offset)) given else offset + given
    if (is.null(offset)) offset <- 0
    if (anyNA(offset)) {
      # a missing offset would leave its row's draws missing, silently
      rows <- which(is.na(rep_len(offset, n_rows)))
      stop(missing_test_rows_message("offset", rows, "'newdata' and 'offset'", "newdata row"), call. = FALSE)
    }
  }
  
  result <- switch(type,
                   ev          = indiv.bart + indiv.fixef + indiv.ranef + offset,
                   ppd         = indiv.bart + indiv.fixef + indiv.ranef + offset,
                   indiv.fixef = indiv.fixef,
                   indiv.ranef = indiv.ranef,
                   indiv.bart  = indiv.bart)
  
  if (type %in% c("ev", "ppd") && is_bernoulli)
    result <- inverse_link(object$family)(result)
  if (type %in% "ppd")
    result <- draw_ppd(object, result, weights)
  if (!is.null(index)) result <- result[index, , , drop = FALSE]
  
  dimnames(result)[[3L]] <- paste0("chain:", seq_len(dim(result)[3L]))

  if (combine_chains) {
    if (is.list(result)) {
      result <- lapply(result, combine_chains_f)
  } else {
      result <- combine_chains_f(result)
    }
  }

  result
}

# Sampling-phase mean-leapfrog-steps-per-transition value above which the
# fit is said to have taken many steps per draw. Derived from a warmup-grid
# measurement (six reference tiers, warmup in {20,50,100,200,400,1000}, two
# builds): every tier's sampling phase came in at <= 24 once warmup reached
# the documented floor of 100, while cells below that floor ranged from
# comparably tuned (tiers that never needed much warmup) up past 50. 30 sits
# with margin above the well-tuned ceiling and below the clearly mis-tuned
# band, so it does not fire on any reference tier run at or past the floor.
mean_leapfrog_warn_threshold <- 30

# Says that a fit took many steps per draw, if any chain's sampling-phase mean
# leapfrog count exceeds the threshold above. Nothing is said of a fit with no
# adaptation record (warmup = 0, or an object predating the diagnostic), nor
# under a shrinkage prior but laplace: the others can take more where they
# mix well, laplace as few as a normal prior.
warn_if_leapfrog_high <- function(object) {
  mean_leapfrog <- object$adaptation$mean_leapfrog
  if (is.null(mean_leapfrog) || !any(is.finite(mean_leapfrog)) ||
      isTRUE(object$prior$dist %in% setdiff(shrinkage_dists, "laplace")))
    return(invisible(NULL))

  worst <- max(mean_leapfrog, na.rm = TRUE)
  if (worst > mean_leapfrog_warn_threshold) {
    message(sprintf(
      "The parametric sampler took many steps per draw (mean %.1f). The posterior may be hard to sample; check the R-hat values in summary().",
      worst))
  }
  invisible(NULL)
}

# a fit saved by 0.0-13 holds the formula as written under 'formula'
written_formula <- function(x)
  if (is.null(x$formula_written)) x$formula else x$formula_written

# the line that says which part of the model a fit's offset replaced, or none
format_replaced <- function(object) {
  if (length(object$offset) == 0L || object$offset_type == "default") return(character())
  part <- switch(object$offset_type, fixef = "fixed effects", ranef = "random effects",
                 bart = "BART part", parametric = "fixed and random effects")
  paste0("offset:  in place of the ", part, " (offset_type = \"", object$offset_type, "\")")
}

print.stan4bartFit <- function(x, ...)
{
  cat("stan4bart model fit\n")
  cat("formula: ", paste(deparse(written_formula(x)), collapse = " "), "\n", sep = "")
  cat("family:  ", family_label(x$family), "\n", sep = "")
  writeLines(format_replaced(x))
  if (!is.null(x$parametric)) {
    dims <- dim(x$parametric)
    cat(dims[3L], " chains, ", dims[2L], " samples per chain\n", sep = "")
  }
  writeLines(format_priors(x))

  warn_if_leapfrog_high(x)

  invisible(x)
}

summary.stan4bartFit <- function(object, ...)
{
  warn_if_leapfrog_high(object)

  result <- list(call = object$call, formula = written_formula(object),
                 family = family_label(object$family), replaced = format_replaced(object),
                 prior = object[["prior"]], prior_aux = object[["prior_aux"]],
                 prior_covariance = object[["prior_covariance"]],
                 dim = if (!is.null(object$parametric)) dim(object$parametric)[2L:3L] else NULL,
                 adaptation = object$adaptation[intersect(
                   c("step_size", "mean_leapfrog", "mean_leapfrog_warmup"),
                   names(object$adaptation))],
                 range.bart = object$range.bart, range.route = object$range.route,
                 range.fallback = object$range.fallback,
                 mixing = object$mixing)
  class(result) <- "summary.stan4bartFit"
  result
}

print.summary.stan4bartFit <- function(x, ...)
{
  cat("stan4bart model fit\n")
  cat("formula: ", paste(deparse(x$formula), collapse = " "), "\n", sep = "")
  cat("family:  ", x$family, "\n", sep = "")
  writeLines(x$replaced)
  if (!is.null(x$dim))
    cat(x$dim[2L], " chains, ", x$dim[1L], " samples per chain\n", sep = "")
  writeLines(format_priors(x))
  if (!is.null(x$range.bart))
    cat("BART response range: ", paste(format_range(x$range.bart), collapse = " to "), " (",
        x$range.route,
        if (!is.null(x$range.fallback)) paste0("; the response's own: ", x$range.fallback),
        ")\n", sep = "")
  if (length(x$mixing) > 0L)
    cat(format_mixing(x$mixing), sep = "\n")
  if (!is.null(x$adaptation$mean_leapfrog)) {
    cat("\nmean leapfrog steps per transition, by chain:\n")
    cat("  warmup:   ", paste(round(x$adaptation$mean_leapfrog_warmup, 1), collapse = ", "), "\n", sep = "")
    cat("  sampling: ", paste(round(x$adaptation$mean_leapfrog, 1), collapse = ", "), "\n", sep = "")
  }

  invisible(x)
}

