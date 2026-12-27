stan4bart <- 
  function(formula,
           data = NULL,
           family = NULL,
           subset,
           weights,
           na.action = dbarts::na.keepPredictors,
           offset,
           contrasts = NULL,
           test = NULL,
           treatment = NULL,
           offset_test = NULL,
           verbose = FALSE,
           iter = 2000L,
           warmup = iter %/% 2L,
           skip = 1L,
           chains = 4L,
           cores = getOption("mc.cores", dbarts::defaultNumThreads(chains)),
           refresh = max(iter %/% 10L, 1L),
           offset_type = c("default", "fixef", "ranef", "bart", "parametric"),
           seed = NULL,
           keep_fits = TRUE,
           save_warmup = FALSE,
           store = c("fits", "trees"),
           callback = NULL,
           n.callback.values = NULL,
           stan_args = NULL,
           bart_args = NULL,
           bart_range = c("mixed", "lm", "response"),
           prior = normal(0, 2.5, autoscale = TRUE),
           prior_aux = exponential(),
           prior_covariance = decov(1, 1, 1, 1),
           QR = FALSE,
           adapt_delta = 0.8,
           max_energy_error = 1,
           init_r = 2)
{
  call <- match.call(expand.dots = TRUE)
  # the default is NA where the cores cannot be counted, which runs one thread
  if (missing(cores) && length(cores) == 1L && is.na(cores)) cores <- 1L
  # NULL is no seed; NA, which 0.0-13 took for none, is read so for one release
  if (is.numeric(seed) && length(seed) == 1L && is.nan(seed))
    stop("'seed' must be a number or NULL on 'stan4bart'; NaN is neither", call. = FALSE)
  if (length(seed) == 1L && is.na(seed)) {
    warn_seed_na()
    seed <- NULL
  }
  store <- match.arg(store)
  bart_range <- resolve_bart_range(bart_range)
  callback <- resolve_callback(callback, n.callback.values)
  mc <- match.call(expand.dots = FALSE)
  # The prior arguments and stan_args are read as written, where a prior
  # constructor resolves with nothing attached, and evaluated where they were
  # written: one a wrapper forwarded through its dots is walked back to the
  # call that wrote it. The promises themselves are never forced.
  caller <- parent.frame()
  given <- c(prior = !missing(prior), prior_aux = !missing(prior_aux),
             prior_covariance = !missing(prior_covariance), stan_args = !missing(stan_args))
  promised <- list(prior = substitute(prior), prior_aux = substitute(prior_aux),
                   prior_covariance = substitute(prior_covariance),
                   stan_args = substitute(stan_args))
  parametric_exprs <- list()
  for (name in names(given)[given]) {
    found <- recover_forwarded_argument(mc[[name]], caller)
    # a reference the walk could not resolve is read as the promise's expression
    if (is_dots_reference(found$expr)) found$expr <- promised[[name]]
    parametric_exprs[[name]] <- found
  }
  # these four take no constructor: plain values, so a local the wrapper's
  # caller named is found wherever the promise was made
  parametric_values <- c(
    if (!missing(QR)) list(QR = QR),
    if (!missing(adapt_delta)) list(adapt_delta = adapt_delta),
    if (!missing(max_energy_error)) list(max_energy_error = max_energy_error),
    if (!missing(init_r)) list(init_r = init_r))
  parametric <- resolve_parametric_args(parametric_exprs, parametric_values)
  # the family, read as written in the same way; NULL follows the response
  family_asked <- if (!missing(family)) {
    found <- recover_forwarded_argument(mc[["family"]], caller)
    if (is_dots_reference(found$expr)) found$expr <- substitute(family)
    resolve_family(found$expr, found$env)
  }
  if (!is.null(data)) {
    data <- as.data.frame(data)
    data <- drop_redundant_dims(data)
  }
  gl_call <- mc
  gl_call[[1L]] <- quoteInNamespace(glFormula)
  # lme4's check of the predictors' scales is replaced by warn_units_as_written()
  gl_call$control <- make_glmerControl(ignore_x_scale = TRUE)
  gl_call$data <- data
  gl_call$na.action <- na.action
  # a formula given as a string is read as if written where the call is
  if (is.character(formula)) {
    formula <- stats::as.formula(formula, env = caller)
    gl_call$formula <- formula
  }
  # dbarts::bart() is bart(); print() keeps the formula as written
  formula_written <- formula
  formula <- read_bart_calls(formula)
  if (!identical(formula, formula_written))
    gl_call$formula <- formula
  # An offset, weights or subset handed on through a wrapper's dots is taken as
  # lm takes it: evaluated where it was written, and passed on as its value.
  offset_given <- mc[["offset"]]
  dots_labels <- list()
  for (name in c("offset", "weights", "subset")) {
    if (!is_dots_reference(mc[[name]])) next
    written <- recover_forwarded_argument(mc[[name]], caller)$expr
    value <- switch(name, offset = offset, weights = weights, subset = subset)
    if (name == "offset") offset_given <- value
    if (!is_dots_reference(written))
      dots_labels[[name]] <- paste(deparse(written, width.cutoff = 500L), collapse = "")
    gl_call[[name]] <- value
  }
  if (has_bart_settings(formula))
    stop("bart() in a formula takes only the predictors, as in bart(x1 + x2); give settings for ",
         "the trees, such as k, in 'bart_args', as in bart_args = list(k = 2)", call. = FALSE)
  # a response of two columns, successes and failures, is a count
  if (identical(family_asked$family, "binomial"))
    gl_call$response_refusal <- not_binary_response
  
  if (identical(na.action, stats::na.pass) || identical(na.action, "na.pass"))
    stop("na.action of 'na.pass' not allowed")
  
  # The treatment as it names a column. Through a wrapper's dots, a column's
  # name or a value that names one; NULL there is no treatment.
  treatment_written <- mc$treatment
  if (is_dots_reference(treatment_written)) {
    treatment_written <- recover_forwarded_argument(treatment_written, caller)$expr
    if (!(is.symbol(treatment_written) &&
          as.character(treatment_written) %in% c(names(data), all.vars(formula)))) {
      value <- tryCatch(list(treatment), error = function(e) NULL)
      if (!is.null(value) && is.null(value[[1L]])) {
        mc$treatment <- treatment_written <- NULL
      } else if (is.character(value[[1L]]) && length(value[[1L]]) == 1L) {
        treatment_written <- value[[1L]]
      }
    }
  }

  for (name in setdiff(names(formals(stan4bart)), names(formals(glFormula)))) {
    if (name %in% names(gl_call)) gl_call[[name]] <- NULL
  }
  if (is.symbol(treatment_written) || is.character(treatment_written) && length(treatment_written) == 1L)
    gl_call$counterfactual <- as.character(treatment_written)
  
  glmod <- eval(gl_call, parent.frame())
  
  bartData <- glmod$bartData
  if (!has_outcome_variable(formula))
    stop("bart model requires a response variable")
  
  # one column, which glFormula has checked
  y <- model.response(glmod$fr)
  if (is.matrix(y)) y <- as.vector(y)
  # a factor's codes are not a gaussian response, as dbarts refuses them
  if (is.factor(y) && identical(family_asked$family, "gaussian"))
    stop("family gaussian cannot fit a factor response; use binomial for a factor of two levels",
         call. = FALSE)
  # two character values do not say which is the success
  if (is.character(y) && !identical(family_asked$family, "gaussian")) {
    values <- unique(y[!is.na(y)])
    if (length(values) == 2L) {
      shown <- paste0(deparse(formula[[2L]], backtick = TRUE), collapse = "")
      if (!inherits(formula, "formula") || nchar(shown) > 60L) shown <- "y"
      stop(character_response_refusal(values, shown), call. = FALSE)
    }
  }
  # a two-level factor is coded as glm codes it, its first level 0
  if (is.factor(y) && nlevels(y) == 2L) y <- y != levels(y)[1L]
  # binomial reads numbers, a logical or a factor, as glm does
  if (identical(family_asked$family, "binomial") && !is.numeric(y) && !is.logical(y))
    stop(not_binary_response, call. = FALSE)
  y <- as.double(y)
  # The rows the model keeps: the frame's, less those dropped for a missing
  # value in any component. The response, the designs and the forest's data
  # hold these rows, so the weights and the offset are cut to them as well.
  rows_kept <- setdiff(seq_len(nrow(glmod$fr)), attr(glmod$fr, "na.action.all"))
  y <- y[rows_kept]
  if (length(y) == 0L)
    stop("response required to fit bart model")
  if (!is.null(family_asked)) {
    if (family_asked$family == "binomial" && !all(y == 0 | y == 1))
      stop(not_binary_response, call. = FALSE)
    family <- family_asked
  } else {
    u.y <- unique(y)
    family <- if (length(u.y) == 2L && all(sort(u.y) == c(0, 1))) binomial(link = "probit") else gaussian()
  }
  
  is_bernoulli <- family$family == "binomial"
  if (is_bernoulli && !identical(bart_range, "mixed"))
    warning("'bart_range' is not used for a binary response", call. = FALSE)

  # Doubles from here on, whatever type they were given in: the initial fit,
  # the parametric sampler and the forest then read the same numbers.
  offset <- as.double(model.offset(glmod$fr)[rows_kept] %ORifNULL% double(0))
  weights <- as.double(validate_weights(as.vector(model.weights(glmod$fr))[rows_kept]))
  # a binary fit's weights keep a row or hold it out, under either link:
  # dbarts' logistic model would read other values as counts
  if (is_bernoulli) refuse_weight_values(weights, TRUE, "the weights")
  offset_type <- match.arg(offset_type)
  
  # The default is recorded by name: a function carries its package's source,
  # which a fit saved from an installation that keeps source would hold whole.
  na_recorded <- if (keeps_predictors(na.action)) "na.keepPredictors" else na.action
  result <- nlist(y, weights, offset, offset_type = offset_type,
                  frame = glmod$fr, formula = glmod$formula, na.action = na_recorded,
                  call = mc, family, bartData)
  # print() shows the formula as it was written, its '.' with it, where
  # formula() has it written out, as lm's does
  result$formula_written <- stats::as.formula(formula_written)
  # What test and new rows need for the variables of the formula, for the
  # weights and for the offset argument, with the fit's values of what these
  # find outside the data, whatever has become of it since.
  frame_terms <- attr(glmod$fr, "terms")
  variables <- as.list(attr(frame_terms, "predvars"))[-1L]
  names(variables) <- column_names(attr(frame_terms, "variables"))
  # where the fit found what its arguments name
  written_env <- glmod$env
  result$requirements <- row_requirements(variables[-attr(frame_terms, "response")], data, written_env)
  # Test and new rows are read for weights only where they hold every column
  # these need.
  # d$w and d@w read a vector from an object, not a column of the data
  if (length(weights) > 0L && !is_dots_reference(mc[["weights"]]) &&
      !any(c("$", "@") %in% all.names(mc$weights))) {
    requirements <- row_requirements(list(weights = mc$weights), data, written_env)
    if (length(requirements$held) == 0L && length(requirements$columns$weights) > 0L) {
      result$weights_columns <- requirements$columns$weights
      result$weights_expr <- mc$weights
      result$weights_requirements <- requirements
    }
  }
  if (!is.null(offset_given)) {
    result$offset_expr <- offset_given
    result$offset_requirements <- row_requirements(list(offset = offset_given), data, written_env)
    result$offset_label <- if (is.language(offset_given))
      paste(deparse(offset_given, width.cutoff = 500L), collapse = "") else dots_labels$offset
  }
  if (!is.null(glmod$X)) {
    result$X <- glmod$X
    result$X_means <- apply(glmod$X, 2L, mean)
  }
  if (!is.null(glmod$reTrms)) {
    result$reTrms <- glmod$reTrms
  }
  class(result) <- "stan4bartFit"
  
  if (!is.null(mc$test) && !is.null(mc$treatment))
    stop("only one of 'treatment' or 'test' can be specified")
  
  if (!is.null(mc$treatment)) {
    trtCall <- quote(getTreatmentData(result, treatment))
    trtCall[[1L]] <- quoteInNamespace(getTreatmentData)
    trtCall[[2L]] <- result
    trtCall[[3L]] <- treatment_written
    
    trtResult <- eval(trtCall, parent.frame())
    result$treatment <- trtResult$treatment
    test <- trtResult$fr.test
  }
  
  if (!is.null(test)) {
    is_treatment <- !is.null(mc$treatment)
    fit_dropped <- if (is_treatment) attr(result$frame, "na.action.all")
    testDataFrames <- getTestDataFrames(result, test, na.action, weights, fit_dropped = fit_dropped,
                                        from_frame = is_treatment, rows = "test")
    
    n_test <- nrow(testDataFrames$frame)
    # Test rows missing a weight or an offset. Under na.omit and na.exclude
    # such a row drops from the test sample, as the same row drops from the
    # training sample; under the default it is refused. A counterfactual row
    # is the fit's own, so a missing offset_test there is refused in any case:
    # dropping only the counterfactual row would misalign it with its observed
    # row.
    # a treatment fit's offset on the counterfactual rows, read on the data
    # with the treatment flipped
    counterfactual_offset <- if (is_treatment) {
      if (is_users_na_action(na.action))
        returned_offset(result, glmod$counterfactual_offsets)
      else
        flipped_offset(result, data, glmod$env)
    }
    drops_kind <- if (identical(na.action, stats::na.omit) || identical(na.action, "na.omit")) "omit"
                  else if (identical(na.action, stats::na.exclude) || identical(na.action, "na.exclude")) "exclude"
    drop_missing <- !is.null(drops_kind) && !is_treatment
    missing_offset_rows <- integer(0L)
    if (!is.null(offset_test)) {
      offset_test <- row_values(offset_test)
      if (!is.numeric(offset_test) || !length(offset_test) %in% c(1L, n_test))
        stop("'offset_test' must be one number or one per test row (", n_test, ")", call. = FALSE)
      offset_test <- rep_len(as.double(offset_test), n_test)
      # a missing offset leaves its row's draws NA, so it is refused, unless
      # the row is dropped for a missing predictor anyway
      missing_offset_rows <- setdiff(which(is.na(offset_test)), as.vector(testDataFrames$na.action.all))
      if (length(missing_offset_rows) > 0L && !drop_missing)
        stop(missing_test_rows_message("offset", missing_offset_rows,
               paste0("'", if (is_treatment) "data" else "test", "' and 'offset_test'")), call. = FALSE)
      # it adds to the formula's offset() terms on the test rows, and takes the
      # place of what the offset argument would give there
      terms_offset <- if (is_treatment) counterfactual_offset$terms else term_offset(testDataFrames$frame)
      if (!is.null(terms_offset))
        offset_test <- offset_test + terms_offset
    } else if (is_treatment) {
      # the counterfactual rows are the fit's own with the treatment flipped,
      # so their offset is the fit's read on the flipped data: what names the
      # treatment changes with it
      offset_test <- Reduce(`+`, Filter(Negate(is.null), counterfactual_offset))
    } else {
      # offset() terms and the offset argument are evaluated on the test rows,
      # as bart() reads them on new rows
      offset_test <- model.offset(testDataFrames$frame)
      argument <- offset_argument_value(result, test, n_test)
      if (!is.null(argument) && !is.numeric(argument))
        refuse_offset_elsewhere(result, argument, "test", "give 'offset_test' for them",
                                same_rows = ", the same values if they are the training rows")
      if (!is.null(argument))
        offset_test <- if (is.null(offset_test)) argument else offset_test + argument
      if (!is.null(offset_test)) {
        # the parametric frames drop a row whose offset term is missing, so a
        # row counts as missing its offset only where its other parametric
        # values are present, as in training
        frame <- testDataFrames$frame
        own <- intersect(unique(c(column_names(part_variables(terms(result), "fixed")),
                                  column_names(part_variables(terms(result), "random")))),
                         names(frame))
        own <- own[!startsWith(own, "offset(")]
        incomplete <- !stats::complete.cases(frame[, own, drop = FALSE])
        missing_offset_rows <- which(is.na(offset_test) & !incomplete)
        if (length(missing_offset_rows) > 0L && !drop_missing)
          stop(missing_test_rows_message("offset", missing_offset_rows, "'test'"), call. = FALSE)
      }
    }
    missing_weight_rows <- integer(0L)
    test_weights <- NULL
    # the columns of the data a test row lacks the weights of, for the warning
    # that predictive draws at such rows assume weight 1
    test_weights_columns <- NULL
    if (!is.null(weights) && length(weights) > 0L) {
      if (is_treatment) {
        # the counterfactual rows are the fit's own with the treatment flipped,
        # so their weights are the fit's: the weights expression cannot be
        # evaluated again against a frame that holds only the formula's variables
        test_weights <- result$frame[["(weights)"]]
      }
      # only weights that need columns are read on the test rows: a vector says
      # nothing of them, and the test rows draw at weight 1, as predict's new
      # rows do
      else if (length(result$weights_columns) > 0L) {
        # read by the fit's expression as predict reads it at the same rows
        weights_env <- requirements_env(result$weights_requirements, written_env)
        # a column that the expression needs has to be in the test frame: a
        # variable of that name elsewhere is not the column, so the test rows
        # would read weights the fit never meant for them
        test_names <- if (is.data.frame(test)) names(test) else colnames(test)
        absent <- setdiff(result$weights_columns, test_names)
        try_result <- if (length(absent) > 0L) {
          simpleError("absent")
        } else {
          tryCatch(test_weights <- row_values(eval(result$weights_expr, test, weights_env)),
                   error = function(e) e)
        }
        # rows that are the first to read a variable with a value for each
        # training row
        if (inherits(try_result, "dbartsNoValueError"))
          stop("the test weights (", deparse1(mc$weights), ") could not be evaluated: ",
               conditionMessage(try_result), call. = FALSE)
        if (inherits(try_result, "error")) {
          # no warning here: the test rows draw at weight 1, which extract()
          # and fitted() say when predictive draws are asked at them
          test_weights <- NULL
          test_weights_columns <- if (length(absent) > 0L) absent else result$weights_columns
        } else {
          # a column of missing values alone is logical: its weights are
          # missing, as predict reads such an offset, not of another type
          if (is.logical(test_weights) && all(is.na(test_weights)))
            test_weights <- as.double(test_weights)
          refuse_weights_form(test_weights, n_test,
                              paste0("the test weights (", deparse1(mc$weights), ")"), "test row")
          # a missing weight leaves its row's predictive draws NaN, so it is
          # refused, unless the row is dropped for a missing predictor anyway
          missing_weight_rows <- setdiff(which(is.na(test_weights)),
                                         as.vector(testDataFrames$na.action.all))
          if (length(missing_weight_rows) > 0L && !drop_missing)
            stop(missing_test_rows_message("weight", missing_weight_rows, "'test'"), call. = FALSE)
          refuse_weight_values(test_weights, is_bernoulli, "the test weights")
        }
      }
    }
    
    dropped_more <- sort(unique(c(missing_offset_rows, missing_weight_rows)))
    if (length(dropped_more) > 0L) {
      # the rows join the ones the test frames dropped, under the same action
      class(dropped_more) <- drops_kind
      testDataFrames <- getTestDataFrames(result, test, na.action, weights, fit_dropped = dropped_more,
                                          from_frame = is_treatment, rows = "test")
    }
    result$test <- testDataFrames
    if (!is.null(test_weights_columns))
      result$test$weights_columns <- test_weights_columns
    
    if (!is.null(offset_test) && length(offset_test) > 0L) {
      # under na.omit the sample holds only the rows no part dropped
      if (inherits(testDataFrames$na.action.all, "omit"))
        offset_test <- offset_test[-as.vector(testDataFrames$na.action.all)]
      result$test$offset <- offset_test
    }
    if (!is.null(test_weights))
      result$test$frame[["(weights)"]] <- test_weights
    
    result$bartData@x.test <- testDataFrames$X.bart
    
    result$test$X.bart <- NULL
  }
  
  if (iter == 0L)
    return(result)
  
  bart_offset_init <- NULL
  sigma_init <- 1.0
  range_bart <- NULL
  
  refuse_prior_lengths(parametric$prior, NCOL(result$X))
  refuse_covariance_prior_lengths(parametric$prior_covariance, result$reTrms)
  # what is sampled is the model without the parts the offset replaces
  model <- sampled_model(result)
  warn_replaced_priors(result, parametric)
  if (offset_replaces(result, "fixef")) parametric["prior"] <- list(NULL)
  warn_units_as_written(model$X, model$reTrms, parametric)
  if (!is_bernoulli && offset_replaces(result, "bart")) warn_offset_without_level(y, offset, weights)
  # The initial fit is built from what is parsed above, never by evaluating
  # the call again, and reads the group terms' columns as their prior does.
  # rstanarm's decov() has no 'autoscale' and reads every column as it is
  if (is.null(parametric$prior_covariance$autoscale)) parametric$prior_covariance$autoscale <- FALSE
  group_readings <- group_term_readings(model$reTrms, parametric$prior_covariance$autoscale)
  start <- model
  start$reTrms <- standard_reTrms(model$reTrms, readings = group_readings)
  if (!is_bernoulli) {
    # one range for the forest, fixed here and shared by every chain, with the
    # values the first sweep starts from
    route <- bart_range_route(start, bart_range, verbose)
    bart_offset_init <- route$own
    sigma_init <- route$sigma
    range_bart <- route$range
    result$range.bart <- range_bart
    result$range.route <- model$range.route <- route$route
    result$range.fallback <- route$fallback
    result$range.info <- route$info
  } else {
    bart_offset_init <- binary_start(start, verbose)
  }
   
  # bart_args as written, so calls like bart_args = list(k = chi(2, Inf)) work
  bart_written <- evaluate_bart_args(mc[["bart_args"]], caller)
  bart_args <- as_bart_args(bart_written$value)

  # store = "trees" recomputes the BART fits on demand from the kept trees
  # instead of retaining the n x draws x chains bart_train/bart_test blocks, so
  # it needs keepTrees on. Force it, but refuse a contradictory explicit
  # keepTrees = FALSE rather than silently overriding the user.
  if (store == "trees") {
    if (!is.null(bart_args[["keepTrees"]]) && !isTRUE(bart_args[["keepTrees"]]))
      stop("store = \"trees\" recomputes the BART fits from the kept trees and so ",
           "requires keepTrees; drop keepTrees = FALSE from bart_args", call. = FALSE)
    bart_args[["keepTrees"]] <- TRUE
  }

  callbackEnv <- NULL
  if (!is.null(callback$r))
    callbackEnv <- list2env(result, parent = baseenv())
  
  
  chain_results <- stan4bart_fit(model,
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
                                 parametric,
                                 bart_args,
                                 bart_written$env,
                                 group_readings)
  
  samples <- package_samples(chain_results, colnames(bartData@x), store)
  for (name in names(samples)) 
    result[[name]] <- samples[[name]]
  
  if (!is.null(result$parametric)) {
    parameter_names <- dimnames(result$parametric)[[1L]]
    diagnostic_names <- parameter_names[endsWith(parameter_names, "__")]
    
    upar_names <- parameter_names[grepl("^(?:gamma|z_beta|global|local|caux|one_over_lambda|z_b|z_T|rho|zeta|tau|aux_unscaled)\\.", parameter_names, perl = TRUE)]
    tpar_names <- setdiff(parameter_names, c(diagnostic_names, upar_names))
    
    result$par_names <- list(diagnostic = diagnostic_names, upar = upar_names, tpar = tpar_names)
    
    if (as.integer(verbose) >= 0L)
      check_sampler_diagnostics(result, parametric, length(upar_names))
  }

  # the priors with the scales the fit used
  priors <- attr(chain_results, "priors")
  result[names(priors)] <- priors

  mixing <- fit_mixing(result)
  if (length(mixing) > 0L) result$mixing <- mixing
  
  result
}

check_sampler_diagnostics <- function(object, parametric, n_upars)
{
  # NUTS diagnostics (divergent transitions, max-treedepth transitions, low
  # E-BFMI) have no WALNUTS analog: the vendored ChainHandler concept
  # (inst/include/walnutpie/concepts.hpp) surfaces only position/lp/step_size/
  # diag_inv_mass, so divergent__/treedepth__/energy__ are written as
  # constant-zero Stan-layout placeholders by WalnutsSampler::run
  # (src/walnuts_sampler.cpp) purely so result$parametric keeps its Stan-era
  # row names; they carry no signal to check. object$diagnostics (the field this
  # function historically read) was never actually populated even under
  # Stan, so every check below was already unreachable dead code. Dropped
  # (docs/design/walnuts.md); kept as a documented no-op call site
  # rather than removed, in case WALNUTS grows real diagnostics upstream.
  invisible(NULL)
}

package_samples <- function(chain_results, bart_var_names, store = "fits") {
  result <- list()
  warmup <- list()
  n_chains  <- length(chain_results)
  # must have a bart component, so we use that to determine the number of samples
   
  n_warmup <- NA_integer_
  n_obs <- NA_integer_
  n_samples <- NA_integer_
  n_obs_test <- NA_integer_
  n_callback <- NA_integer_
  # Currently, if one of warmup or sample exists, the other must as well. In addition
  # if bart$test exists so much bart$train. However, we assume neither in case
  # future options allow saving one selectively.
  
  if (!is.null(chain_results[[1L]]$warmup)) {
    # each draw's in-sample error is kept whether or not its fits are
    n_warmup <- length(chain_results[[1L]]$warmup$fit_rmse)
    if (!is.null(chain_results[[1L]]$warmup$bart$train)) {
      n_warmup <- dim(chain_results[[1L]]$warmup$bart$train)[2L]
    }
    if (!is.null(chain_results[[1L]]$warmup$callback)) {
      callback_dims <- dim(chain_results[[1L]]$warmup$callback)
      n_warmup <- callback_dims[length(callback_dims)]
    }
  }
  if (!is.null(chain_results[[1L]]$sample)) {
    if (!is.null(chain_results[[1L]]$sample$bart$train)) {
      n_obs <- dim(chain_results[[1L]]$sample$bart$train)[1L]
      n_samples <- dim(chain_results[[1L]]$sample$bart$train)[2L]
    }
    if (!is.null(chain_results[[1L]]$sample$bart$test)) {
      n_obs_test <- dim(chain_results[[1L]]$sample$bart$test)[1L]
      n_samples <- dim(chain_results[[1L]]$sample$bart$test)[2L]
    }
    if (!is.null(chain_results[[1L]]$sample$callback)) {
      callback_dims <- dim(chain_results[[1L]]$sample$callback)
      n_callback <- callback_dims[seq_len(length(callback_dims) - 1L)]
      n_samples <- callback_dims[length(callback_dims)]
    }
    if (!is.null(dim(chain_results[[1L]]$sample$bart$varcount))) {
      n_bart_vars <- dim(chain_results[[1L]]$sample$bart$varcount)[1L]
      n_samples <- dim(chain_results[[1L]]$sample$bart$varcount)[2L]
    }
  }
  
  chain_names <- paste0("chain:", seq_len(n_chains))
  
  # grab the bart bits. store = "trees" drops the n x draws x chains
  # bart_train/bart_test accumulation (and its warmup analog) from the fit
  # object; the kept trees reproduce it on demand (getBartSampler ->
  # predictBART, generics.R). The draw/chain counts still come off the per-chain
  # blocks, which the C sampler returns regardless, so the rest of the assembly
  # is unchanged; varcount and the parametric draws are always kept.
  if (!is.null(chain_results[[1L]]$sample$bart$train)) {
    n_obs <- dim(chain_results[[1L]]$sample$bart$train)[1L]
    n_samples <- dim(chain_results[[1L]]$sample$bart$train)[2L]
    if (store == "fits") {
      result$bart_train <- array(sapply(seq_len(n_chains), function(i_chains)
                                   chain_results[[i_chains]]$sample$bart$train),
                                 dim = c(n_obs, n_samples, n_chains),
                                 dimnames = list(observation = NULL, iterations = NULL, chain = chain_names))
      if (!is.na(n_warmup) && n_warmup > 0L) {
         warmup$bart_train <- array(sapply(seq_len(n_chains), function(i_chains)
                                     chain_results[[i_chains]]$warmup$bart$train),
                                   dim = c(n_obs, n_warmup, n_chains),
                                   dimnames = list(observation = NULL, iterations = NULL, chain = chain_names))
      }
    }
  }
  if (!is.null(chain_results[[1L]]$sample$bart$test)) {
    n_obs_test <- dim(chain_results[[1L]]$sample$bart$test)[1L]
    n_samples <- dim(chain_results[[1L]]$sample$bart$test)[2L]
    if (store == "fits") {
      result$bart_test <- array(sapply(seq_len(n_chains), function(i_chains)
                                  chain_results[[i_chains]]$sample$bart$test),
                                dim = c(n_obs_test, n_samples, n_chains),
                                dimnames = list(observation = NULL, iterations = NULL, chain = chain_names))
      if (!is.na(n_warmup) && n_warmup > 0L) {
        warmup$bart_test <- array(sapply(seq_len(n_chains), function(i_chains)
                                    chain_results[[i_chains]]$warmup$bart$test),
                                  dim = c(n_obs_test, n_warmup, n_chains),
                                  dimnames = list(observation = NULL, iterations = NULL, chain = chain_names))
      }
    }
  }
  if (store == "fits") {
    nudge_if_bart_store_large(8 * (length(result$bart_train) + length(result$bart_test) +
                                   length(warmup$bart_train) + length(warmup$bart_test)))
  }
  if (!is.null(chain_results[[1L]]$sample$bart$varcount)) {
    n_bart_vars <- dim(chain_results[[1L]]$sample$bart$varcount)[1L]
    n_samples <- dim(chain_results[[1L]]$sample$bart$varcount)[2L]
    result$bart_varcount <- array(sapply(seq_len(n_chains), function(i_chains)
                                    chain_results[[i_chains]]$sample$bart$varcount),
                                  dim = c(n_bart_vars, n_samples, n_chains),
                                  dimnames = list(predictor = bart_var_names, iterations = NULL, chain = chain_names))
    if (!is.na(n_warmup) && n_warmup > 0L) {
      warmup$bart_varcount <- array(sapply(seq_len(n_chains), function(i_chains)
                                      chain_results[[i_chains]]$warmup$bart$varcount),
                                    dim = c(n_bart_vars, n_warmup, n_chains),
                                    dimnames = list(predictor = bart_var_names, iterations = NULL, chain = chain_names))
    }
  }
  
  if (!is.null(chain_results[[1L]]$sample$bart$k)) {
    n_samples <- length(chain_results[[1L]]$sample$bart$k)
    result$k <- matrix(sapply(seq_len(n_chains), function(i_chains)
                              chain_results[[i_chains]]$sample$bart$k),
                       n_samples, n_chains,
                       dimnames = list(iterations = NULL, chain = chain_names))
    if (!is.na(n_warmup) && n_warmup > 0L) {
      warmup$k <- matrix(sapply(seq_len(n_chains), function(i_chains)
                           chain_results[[i_chains]]$warmup$bart$k),
                         n_warmup, n_chains,
                         dimnames = list(iterations = NULL, chain = chain_names))
    }
  }

  # each draw's in-sample root mean squared error, taken in the sampling loop
  # whether or not the draws are kept
  if (!is.null(chain_results[[1L]]$sample$fit_rmse)) {
    n_samples_rmse <- length(chain_results[[1L]]$sample$fit_rmse)
    result$fit_rmse <- matrix(sapply(seq_len(n_chains), function(i_chains)
                                chain_results[[i_chains]]$sample$fit_rmse),
                              n_samples_rmse, n_chains,
                              dimnames = list(iterations = NULL, chain = chain_names))
    if (!is.na(n_warmup) && n_warmup > 0L) {
      warmup$fit_rmse <- matrix(sapply(seq_len(n_chains), function(i_chains)
                                  chain_results[[i_chains]]$warmup$fit_rmse),
                                n_warmup, n_chains,
                                dimnames = list(iterations = NULL, chain = chain_names))
    }
  }

  # treat the parametric draws as a big array with no processing, until someone asks
  if (!is.null(chain_results[[1L]]$sample$parametric)) {
    parameter_names <- dimnames(chain_results[[1L]]$sample$parametric)[[1L]]
    n_samples <- dim(chain_results[[1L]]$sample$parametric)[2L]
    n_parameters <- length(parameter_names)
  
    result$parametric <- array(sapply(seq_len(n_chains), function(i_chains)
                                 chain_results[[i_chains]]$sample$parametric),
                               dim = c(n_parameters, n_samples, n_chains),
                               dimnames = list(parameters = parameter_names, iterations = NULL, chain = chain_names))
    if (!is.na(n_warmup) && n_warmup > 0L) {
      warmup$parametric <- array(sapply(seq_len(n_chains), function(i_chains)
                                   chain_results[[i_chains]]$warmup$parametric),
                                 dim = c(n_parameters, n_warmup, n_chains),
                                 dimnames = list(parameters = parameter_names, iterations = NULL, chain = chain_names))
    }
  }

  # keep_fits = FALSE keeps of the parametric draws sigma, the fixed
  # coefficients and the covariance factor alone, in the layout of all of them
  if (!is.null(chain_results[[1L]]$sample$kept_pars)) {
    kept_names <- dimnames(chain_results[[1L]]$sample$kept_pars)[[1L]]
    bind_kept <- function(phase, n_draws)
      array(sapply(seq_len(n_chains), function(i_chains) chain_results[[i_chains]][[phase]]$kept_pars),
            dim = c(length(kept_names), n_draws, n_chains),
            dimnames = list(parameters = kept_names, iterations = NULL, chain = chain_names))
    result$kept_pars <- bind_kept("sample", dim(chain_results[[1L]]$sample$kept_pars)[2L])
    if (!is.na(n_warmup) && n_warmup > 0L)
      warmup$kept_pars <- bind_kept("warmup", n_warmup)
  }

  if (!is.null(chain_results[[1L]]$sample$callback)) {
    if (!is.null(dimnames(chain_results[[1L]]$sample$callback))) {
      callback_dimnames <- dimnames(chain_results[[1L]]$sample$callback)[seq_len(length(callback_dims) - 1L)]
    } else {
      callback_dimnames <- list(callback = NULL)
    }
    callback_dimnames <- append(callback_dimnames, list(iterations = NULL))
    callback_dimnames[["chain"]] <- chain_names
    
    result$callback <- array(sapply(seq_len(n_chains), function(i_chains)
                              chain_results[[i_chains]]$sample$callback),
                             dim = c(n_callback, n_samples, n_chains),
                             dimnames = callback_dimnames)

    if (!is.na(n_warmup) && n_warmup > 0L) {
      warmup$callback <- array(sapply(seq_len(n_chains), function(i_chains)
                                chain_results[[i_chains]]$warmup$callback),
                               dim = c(n_callback, n_warmup, n_chains),
                               dimnames = callback_dimnames)
    }
  }
  
  if (!is.na(n_warmup) && n_warmup > 0L)
    result$warmup <- warmup

  # Adaptation summaries, captured per chain at the adaptation freeze: the
  # frozen step size and diagonal inverse mass, a warmup-end snapshot, and a
  # thinned trace of the monitored scalars (parametric rows + BART sigma).
  # These replace full warmup storage as the sampler-tuning attribution
  # record when save_warmup = FALSE. The single non-"warmup"-prefixed
  # $adaptation slot avoids `$warmup` partial-matching. See
  # docs/design/walnuts.md (storage policy).
  if (!is.null(chain_results[[1L]]$adaptation)) {
    step_size <- vapply(chain_results, function(cr) cr$adaptation$step_size, numeric(1L))
    # one parameter makes sapply() return a vector, which has no dimnames
    inv_mass  <- do.call(cbind, lapply(chain_results, function(cr) cr$adaptation$inv_mass))
    dimnames(inv_mass) <- list(parameter = NULL, chain = chain_names)
    adaptation <- list(step_size = setNames(step_size, chain_names), inv_mass = inv_mass)

    # Mean leapfrog (eval) steps per transition, per chain, for each phase - the
    # leapfrog-count diagnostic (docs/plans/walnuts-warmup.md C0). $mean_leapfrog
    # is the sampling phase (the runtime-relevant one, high when the frozen
    # tuning is poor); $mean_leapfrog_warmup is the warmup phase.
    if (!is.null(chain_results[[1L]]$adaptation$mean_leapfrog)) {
      adaptation$mean_leapfrog <- setNames(
        vapply(chain_results, function(cr) cr$adaptation$mean_leapfrog, numeric(1L)), chain_names)
      adaptation$mean_leapfrog_warmup <- setNames(
        vapply(chain_results, function(cr) cr$adaptation$mean_leapfrog_warmup, numeric(1L)), chain_names)
    }

    if (!is.null(chain_results[[1L]]$snapshot)) {
      snapshot <- do.call(cbind, lapply(chain_results, function(cr) cr$snapshot))
      dimnames(snapshot) <- list(parameters = names(chain_results[[1L]]$snapshot),
                                 chain = chain_names)
      adaptation$snapshot <- snapshot
    }

    if (!is.null(chain_results[[1L]]$trace)) {
      tr_parametric <- chain_results[[1L]]$trace$parametric
      n_tr <- ncol(tr_parametric)
      adaptation$trace <- list(parametric = array(
        sapply(seq_len(n_chains), function(i_chains) chain_results[[i_chains]]$trace$parametric),
        dim = c(nrow(tr_parametric), n_tr, n_chains),
        dimnames = list(parameters = rownames(tr_parametric), iterations = NULL, chain = chain_names)))
      if (!is.null(chain_results[[1L]]$trace$sigma)) {
        adaptation$trace$sigma <- matrix(
          sapply(seq_len(n_chains), function(i_chains) chain_results[[i_chains]]$trace$sigma),
          n_tr, n_chains, dimnames = list(iterations = NULL, chain = chain_names))
      }
    }
    result$adaptation <- adaptation
  }

  if (!is.null(attr(chain_results, "sampler.bart"))) {
    result$sampler.bart <- attr(chain_results, "sampler.bart")
    # Retained for lazy pointer rebuild after reload; bart_env is a reference
    # cell that caches the rebuilt pointer so a reloaded fit rebuilds at most
    # once per session (getBartSampler(), generics.R).
    result$state.bart <- attr(chain_results, "state.bart")
    result$bart_env <- new.env(parent = emptyenv())
  }

  result
}

getTreatmentData <- function(object, treatment) {
  mc <- match.call()
  if (!is.null(mc$treatment)) {
    treatment <- if (is.symbol(mc$treatment)) as.character(mc$treatment)
                 else tryCatch(treatment, error = function(e) NULL)
    if (!is.character(treatment) || length(treatment) != 1L || is.na(treatment))
      stop("'treatment' argument must be a character or symbol naming a column of 'data', ",
           "not an expression such as tr == 1 or factor(tr)", call. = FALSE)
  }
  
  if (treatment %not_in% colnames(object$frame))
      stop("treatment must be the name of a column in data that the model formula uses: '",
           treatment, "' is not a variable of the formula, so the fit's frame does not hold it")
  uq <- sort(unique(object$frame[[treatment]]))
  if (length(uq) != 2L || !all(uq == c(0, 1)))
    stop("treatment must in { 0, 1 }^n")
  fr.test <- object$frame
  if (is.logical(fr.test[[treatment]])) {
    fr.test[[treatment]] <- !fr.test[[treatment]]
  } else {
    fr.test[[treatment]] <- 1 - fr.test[[treatment]]
  }
  
  nlist(fr.test, treatment)
}

# "the weight of test row 3 is missing; ..." or "the weights of the test rows
# 2, 5 are missing; ...", naming up to five rows; 'row' names what a row is
# of, and 'from', where there is one, what to drop the rows from.
missing_test_rows_message <- function(what, rows, from, row = "test row") {
  one <- length(rows) == 1L
  paste0("the ", what, if (!one) "s", " of ", if (!one) "the ", row, if (!one) "s", " ",
         paste0(rows[seq_len(min(5L, length(rows)))], collapse = ", "),
         if (length(rows) > 5L) paste0(" and ", length(rows) - 5L, " more"),
         if (one) " is missing; fill it" else " are missing; fill them",
         if (!is.null(from)) paste0(if (one) " or drop that row from " else " or drop those rows from ", from))
}

# Refuses weights a predictive draw cannot read with the fit's meaning: they
# are numbers, a precision, so non-negative and finite, and on a binary fit 0
# or 1, which keep a row or hold it out. A missing weight is left to the
# caller, which knows whether its row is drawn at all.
refuse_weight_values <- function(weights, is_bernoulli, what) {
  if (!is.numeric(weights))
    stop(what, " must be numeric", call. = FALSE)
  observed <- weights[!is.na(weights)]
  if (any(observed < 0) || !all(is.finite(observed)))
    stop(what, " must be non-negative and finite", call. = FALSE)
  if (is_bernoulli && !all(observed == 0 | observed == 1))
    stop(what, " of a binary fit must be 0 or 1, which keep a row or hold it out", call. = FALSE)
  invisible(NULL)
}

# Stops where the fit's offset argument has no value on the rows of the
# argument named 'rows', 'value' being what offset_argument_value gave: what it
# is, why not, and what to give, in dbarts' words for its own fits. 'same_rows'
# ends the message where the offset belongs to the training rows, saying how
# those are asked for.
refuse_offset_elsewhere <- function(object, value, rows, ..., same_rows) {
  label <- object$offset_label
  unread <- inherits(value, "condition")
  of_training <- length(object$offset_requirements$held) + length(object$offset_requirements$outside) > 0L
  stop(errorCondition(paste0(
    "the fit's 'offset' was given as ",
    if (is.null(label)) "a numeric vector"
    else paste0("'", if (nchar(label) > 60L) paste0(substr(label, 1L, 57L), "...") else label, "'"),
    if (of_training) ", which has one value for each training row and none for the rows of '"
    else ", which cannot be evaluated on the rows of '",
    rows, if (unread) paste0("': ", conditionMessage(value), ", or ") else "'; ", ...,
    if (of_training || unread) same_rows),
    class = "stan4bartOffsetRowsError"))
}

# The fit's offset argument evaluated on new rows, as they and then the fit have
# its variables. NULL where the fit had no offset argument, FALSE where it has no
# value there (it belongs to the training rows, as many as the new ones or not; a
# column is missing; or the value is not one number or one per row), the error
# that names it where these rows are the first to read a variable with a value
# for each training row, else one number per row.
offset_argument_value <- function(object, data, n) {
  if (is.null(object$offset_expr))
    return(NULL)
  if (is.matrix(data))
    data <- as.data.frame(data)
  requirements <- object$offset_requirements
  if (length(requirements$held) > 0L || !all(requirements$columns$offset %in% names(data)))
    return(FALSE)
  env <- environment(object$formula)
  if (is.null(env))
    env <- baseenv()
  env <- requirements_env(requirements, env)
  value <- tryCatch(row_values(eval(object$offset_expr, data, env)),
                    dbartsNoValueError = identity, error = function(e) NULL)
  if (inherits(value, "dbartsNoValueError"))
    return(value)
  if (!is.numeric(value) && !is.logical(value) || !is.null(dim(value)) || !length(value) %in% c(1L, n))
    return(FALSE)
  rep_len(as.double(value), n)
}

# The offset of a treatment fit's counterfactual rows: the fit's own with the
# treatment flipped. The formula's offset() terms, and the offset argument where
# it is an expression, are read again on the data with the treatment flipped
# and cut to the frame's rows, the rows the fit's subset keeps, as test = reads
# them, whether or not they name the treatment in so many words; an offset given
# as a vector is the fit's. list(terms, argument), each NULL where the fit has none.
flipped_offset <- function(object, data, env) {
  frame <- object$frame
  treatment <- object$treatment
  tt <- attr(frame, "terms")
  positions <- attr(tt, "offset")
  argument <- object$offset_expr
  scope <- rows <- NULL
  read <- function(expr) {
    label <- paste(deparse(expr, width.cutoff = 500L), collapse = "")
    if (is.null(scope)) {
      flip <- function(x) if (is.logical(x)) !x else 1 - x
      scope <<- as.list(data)
      scope[[treatment]] <<- flip(if (treatment %in% names(scope)) scope[[treatment]]
                                  else get(treatment, envir = env))
      rows <<- if (is.null(data)) suppressWarnings(as.integer(rownames(frame)))
               else match(rownames(frame), rownames(data))
    }
    value <- tryCatch(row_values(eval(expr, scope, env)), error = function(e) e)
    if (inherits(value, "error"))
      stop("the offset ", label,
           " could not be read on the counterfactual rows: ", conditionMessage(value), call. = FALSE)
    if (!is.numeric(value) && !is.logical(value) || !is.null(dim(value)))
      stop("the offset ", label,
           " is not a number for each counterfactual row", call. = FALSE)
    n <- nrow(frame)
    value <- if (length(value) == 1L) rep_len(value, n)
             else if (!anyNA(rows) && length(value) >= max(rows, 0L)) value[rows]
             else if (length(value) == n) value
             else stop("the offset ", label,
                       " is not a number for each counterfactual row", call. = FALSE)
    as.double(value)
  }
  variables <- as.list(attr(tt, "variables"))[-1L]
  terms <- if (length(positions) > 0L)
    Reduce(`+`, lapply(positions, function(i)
      read(variables[[i]])))
  argument <- if (!is.null(argument)) {
    if (is.language(argument)) read(argument) else frame[["(offset)"]]
  }
  list(terms = terms, argument = argument)
}

# The same where a na.action of the user's made the fit's rows: the fit's own
# values, those written with the treatment as computed at the other one from
# what the function returned ('flipped', by column).
returned_offset <- function(object, flipped) {
  frame <- object$frame
  value <- function(name) flipped[[name]] %ORifNULL% as.double(row_values(frame[[name]]))
  positions <- attr(attr(frame, "terms"), "offset")
  list(terms = if (length(positions) > 0L) Reduce(`+`, lapply(names(frame)[positions], value)),
       argument = if (!is.null(object$offset_expr)) value("(offset)"))
}

# The sum of a model frame's offset() terms, NULL where it has none; the
# frame's own offset column, which the offset argument fills, is left out.
term_offset <- function(frame) {
  positions <- attr(attr(frame, "terms"), "offset")
  if (length(positions) == 0L)
    return(NULL)
  Reduce(`+`, lapply(positions, function(i) as.double(row_values(frame[[i]]))))
}

# The callback as the fit takes it, checked before the model is built: NULL;
# an R function, as 'r', called with the draw, a list of the fields of the
# compiled callback's stan4bart_draw, or, where it takes exactly three
# arguments as in 0.0-13, with the training fits, the test fits and the
# parametric values, with a deprecation warning ('three'); or the external
# pointer to a compiled callback, as 'compiled', with the count of values it
# writes at each draw.
resolve_callback <- function(callback, count)
{
  if (is.null(callback)) {
    if (!is.null(count))
      stop("'n.callback.values' is given with no callback", call. = FALSE)
    return(NULL)
  }
  if (typeof(callback) == "externalptr") {
    if (is.null(count))
      stop("a compiled callback requires 'n.callback.values', the count of values it writes at ",
           "each draw", call. = FALSE)
    if (!is.numeric(count) || length(count) != 1L || is.na(count) || count < 1 ||
        count > .Machine$integer.max || count != round(count))
      stop("'n.callback.values' must be one positive whole number", call. = FALSE)
    .Call(C_stan4bart_checkCallback, callback)
    return(list(compiled = callback, length = as.integer(count)))
  }
  if (!is.function(callback))
    stop("callback must be a function or an external pointer to a compiled callback",
         call. = FALSE)
  if (!is.null(count))
    stop("'n.callback.values' goes with a compiled callback alone; the results of a callback ",
         "written in R take the length of its first", call. = FALSE)
  arguments <- formals(args(callback))
  if (length(arguments) == 3L) {
    warning("a callback of three arguments is deprecated; write it as function(draw) and ",
            "read draw$yhatTrain, draw$yhatTest and draw$parameters. Three arguments will be ",
            "refused from stan4bart 0.0-15.", call. = FALSE)
    return(list(r = callback, three = TRUE))
  }
  required <- vapply(arguments, function(x) identical(x, quote(expr = )), NA)
  required <- required[names(arguments) != "..."]
  if (length(arguments) == 0L || sum(required) > 1L)
    stop("callback must take one argument, the draw", call. = FALSE)
  list(r = callback, three = FALSE)
}

# 0.0-13 took seed = NA for no seed; NA is a missing value, so the fit reads it as
# NULL for one release after saying so, once per session.
seed_na_warned <- new.env(parent = emptyenv())
warn_seed_na <- function() {
  if (isTRUE(seed_na_warned$done)) return(invisible(NULL))
  seed_na_warned$done <- TRUE
  warning("'seed = NA' is now 'seed = NULL' on 'stan4bart'; the NA was read as NULL. ",
          "NA is a missing value, and reading it as absent is removed in stan4bart 0.0-15.",
          call. = FALSE)
}
