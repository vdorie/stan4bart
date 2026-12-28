getTestDataFrames <- function(object, newdata, na.action = na.pass, weights = NULL,
                              type = c("all", "random", "fixed", "bart"), fit_dropped = NULL,
                              from_frame = FALSE, rows = "newdata")
{
  type <- match.arg(type)
  
  # The fit's own frame holds a transformed variable, log(z) or offset(o), as
  # a column of that name and not the variable it is made from, so its terms
  # and formula read those columns as they stand. New data hold the variables,
  # which are read there and then as the fit found them; one that holds the
  # training rows' values, rates$v, can only be a column of its own name.
  formula_env <- environment(formula(object))
  if (is.null(formula_env)) formula_env <- baseenv()
  if (from_frame) {
    read_columns <- function(x) frame_columns_as_names(x, object, names(object$frame))
  } else {
    refuse_missing_columns(object$requirements,
                           column_names(if (type == "all") attr(terms(object), "variables")
                                        else part_variables(terms(object), type)),
                           newdata, rows)
    formula_env <- requirements_env(object$requirements, formula_env)
    read_columns <- function(x) {
      x <- frame_columns_as_names(x, object, object$requirements$held)
      environment(x) <- formula_env
      x
    }
  }
  
  # As for the fit, na.keepPredictors keeps a row missing only a value the
  # forest reads, and the other parts drop any incomplete row as na.exclude
  # does. A test frame has no response, so the forest's frame loses no row.
  na.action.parametric <- if (keeps_predictors(na.action)) stats::na.exclude else na.action
  # Counterfactual rows are the fit's own, which a na.action of the user's has
  # already made: it is not called again, and they leave out what the fit did.
  if (from_frame && is_users_na_action(na.action)) {
    na.action.parametric <- if (inherits(fit_dropped, "exclude")) stats::na.exclude else stats::na.omit
    na.action <- stats::na.pass
  }
  
  # Create a single frame that has data for the whole formula
  # in the formula's own environment, where an offset or a transformation finds
  # the variables the user's formula named, as the fit read them
  if (is.null(object$formula_written) && length(object$reTrms) > 0L)
    refuse_old_covariance_terms(object$formula)
  # The terms give which variables the right-hand side has, so that a response
  # the formula also subtracts there, as in y ~ . - y, is not one of them.
  # The fit's terms carry what a data-dependent transformation, as poly(x, 3)
  # or bs(x), found in its rows. An offset() term is evaluated on the new rows,
  # as predict.lm evaluates it.
  mf_call <- quote(stats::model.frame(formula = rows_terms, data = newdata, na.action = "na.pass"))
  rows_terms <- delete.response(read_columns(terms(object)))
  if (!from_frame) for (i in attr(rows_terms, "offset"))
    attr(rows_terms, "predvars")[[i + 1L]] <- attr(rows_terms, "variables")[[i + 1L]]
  # one part needs the variables of the others for nothing
  result <- list(frame = if (type == "all") eval(mf_call) else as.data.frame(newdata))
  
  # A na.action of the user's is called once, on the whole frame of these rows,
  # and each part is then read on every row and takes what it returned.
  taken <- NULL
  if (type == "all" && !from_frame && is_users_na_action(na.action)) {
    taken <- call_users_na_action(na.action, result$frame)
    if (is.unsorted(dbarts_internal("knownRows")(taken$at %ORifNULL% NA)))
      stop("'na.action' must return rows of 'test' in their order; it may drop rows or change values",
           call. = FALSE)
    result$frame <- with_taken_rows(result$frame, taken, cut = FALSE)
    na.action <- na.action.parametric <- stats::na.pass
  }

  # A row the fit dropped is dropped here whatever it holds: its factor values,
  # which may be a level no row the fit kept holds, are not read.
  if (length(fit_dropped) > 0L && is.data.frame(newdata))
    for (name in names(newdata))
      if (is.factor(newdata[[name]]) || is.character(newdata[[name]]))
        newdata[[name]][as.vector(fit_dropped)] <- NA
  
  # define the sub-model frames as applicable
  if (type %in% c("all", "fixed") && !is.null(object$X)) {
    orig.fixed.levs <- get.orig.levs(object, type = "fixed")
    # the fixed design was built on the rows the fit kept: a level held only by
    # a row dropped for a missing value, in any part, has no column, in the
    # design or in the coefficients
    if (!is.null(orig.fixed.levs)) {
      fixed.frame <- model.frame(object, type = "fixed")
      kept <- setdiff(seq_len(nrow(fixed.frame)), attr(object$frame, "na.action.all"))
      for (n in names(orig.fixed.levs))
        orig.fixed.levs[[n]] <- orig.fixed.levs[[n]][orig.fixed.levs[[n]] %in% as.character(fixed.frame[[n]][kept])]
    }

    terms.fixed <- delete.response(read_columns(terms(object, type = "fixed")))
    
    mf.fixed <- suppressWarnings(
      model.frame(terms.fixed, newdata,
                  na.action = na.action.parametric, xlev = orig.fixed.levs)
    )
    if (!is.null(taken)) {
      mf.fixed <- with_taken_rows(mf.fixed, taken, by_name = TRUE)
      result$na.action.fixed <- attr(mf.fixed, "na.action")
    }
        
    if (!identical(na.action.parametric, na.pass))
      result$na.action.fixed <- attr(mf.fixed, "na.action")
  }
  
  if (type %in% c("all", "bart")) {
    orig.bart.levs <- attr(terms(object), "levels.bart")

    terms <- delete.response(read_columns(terms(object, type = "bart")))
    
    mf.bart <- suppressWarnings(
      model.frame(terms, newdata,
                  na.action = na.action, xlev = orig.bart.levs)
    )
    if (!is.null(taken)) {
      mf.bart <- with_taken_rows(mf.bart, taken, by_name = TRUE)
      result$na.action.bart <- attr(mf.bart, "na.action")
    }
    
    if (!identical(na.action, na.pass))
      result$na.action.bart <- attr(mf.bart, "na.action")
    
    # the forest sees none of the rows the fit dropped, as its training
    # sample does, whatever those rows hold: a dropped row's missing value
    # need not be one the fit's forest had
    if (length(fit_dropped) > 0L) {
      own <- result$na.action.bart %ORifNULL% integer(0L)
      rows <- setdiff(seq_len(nrow(result$frame)), as.vector(own))
      mf.bart <- mf.bart[rows %not_in% fit_dropped, , drop = FALSE]
      dropped <- sort(unique(c(as.vector(own), as.vector(fit_dropped))))
      class(dropped) <- class(fit_dropped)
      result$na.action.bart <- dropped
    }
  }
  
  if (type %in% c("all", "random") && !is.null(object$reTrms) && length(object$reTrms) > 0L) {
    terms.random <- read_columns(terms(object, type = "random"))
    form.random <- formula(object, type = "random")
    
    tt <- delete.response(terms.random)
    
    frame.random <- model.frame(object, type = "random")
    orig.random.levs <- get.orig.levs(object, newdata = newdata, type = "random")
    sparse <- !is.null(orig.random.levs) && max(lengths(orig.random.levs)) > 100
    orig.random.cntr <- get.orig.levs(object, FUN = contrasts, sparse = sparse, type = "random")
    
    re.form <- reOnly(read_formula(object))
    
    newdata.random <- newdata
    
    pv <- attr(tt, "predvars")
    if (length(pv) > 1L) for (i in seq.int(2L, length(pv))) {
      missvars <- setdiff(all.vars(pv[[i]]), c(all.vars(re.form), names(newdata)))
      for (mv in missvars)
        newdata.random[[mv]] <- NA
    }
    
    mf.random <- suppressWarnings(model.frame(tt, newdata.random, na.action = na.action.parametric, 
                                              xlev = orig.random.levs))
    if (!is.null(taken)) {
      mf.random <- with_taken_rows(mf.random, taken, by_name = TRUE)
      result$na.action.random <- attr(mf.random, "na.action")
    }
    termvars <- unique(unlist(lapply(findbars(form.random), function(x) all.vars(bar_of(x)[[2L]]))))
    for (fn in Reduce(intersect, list(names(orig.random.cntr), termvars, names(mf.random)))) {
      if (!is.factor(mf.random[[fn]])) 
        mf.random[[fn]] <- factor(mf.random[[fn]])
      contrasts(mf.random[[fn]]) <- orig.random.cntr[[fn]]
    }
    if (!identical(na.action.parametric, na.pass))
      result$na.action.random <- attr(mf.random, "na.action") 
  }
  
  na.action.all <- c(result$na.action.fixed, result$na.action.random, result$na.action.bart)
  # counterfactual rows follow the fit's own: a row the fit dropped is dropped
  # here as well, whatever its predictors hold
  na_class <- class(Find(Negate(is.null), list(
    result$na.action.fixed, result$na.action.bart, result$na.action.random,
    fit_dropped)))
  na.action.all <- c(na.action.all, as.vector(fit_dropped))
  if (length(na.action.all) > 0L) {
    na.action.all <- sort(na.action.all[!duplicated(na.action.all)])
    # "omit" or "exclude", as the components that dropped a row record it
    class(na.action.all) <- na_class
    
    result$na.action.all <- na.action.all
    
    all_rows <- seq_len(nrow(result$frame)) %not_in% result$na.action.all
  }
  
  # If na is omit, subset the model frames down to just their shared 
  # complete cases.
  if (exists("mf.fixed")) {
    if (inherits(na.action.all, "omit")) {
      fixed_rows <- seq_len(nrow(result$frame)) %not_in% (result$na.action.fixed %ORifNULL% integer(0L))
      mf.fixed <- mf.fixed[all_rows[fixed_rows],,drop = FALSE]
    }
    
    X.col.dropped <- attr(object$X, "col.dropped")
    X <- fixed_model_matrix(terms.fixed, mf.fixed, attr(object$X, "contrasts"))
    # the training design's columns, which hold neither the intercept nor the
    # offset, are what the dropped indices count
    keepcols <- colnames(X) %not_in% c("(Intercept)", "`(offset)`")
    X <- X[,keepcols,drop=FALSE]
    if (is.numeric(X.col.dropped) && length(X.col.dropped) > 0)
      X <- X[, -X.col.dropped, drop = FALSE]
    result$X <- X
  }

  if (exists("mf.bart")) {
    if (inherits(na.action.all, "omit")) {
      bart_rows <- seq_len(nrow(result$frame)) %not_in% (result$na.action.bart %ORifNULL% integer(0L))
      mf.bart <- mf.bart[all_rows[bart_rows],,drop = FALSE]
    }
    
    result$X.bart <- dbarts::makeTestModelMatrix(object$bartData, mf.bart)
  }
  
  
  if (exists("mf.random")) {
    if (inherits(na.action.all, "omit")) {
      random_rows <- seq_len(nrow(result$frame)) %not_in% (result$na.action.random %ORifNULL% integer(0L))
      mf.random <- mf.random[all_rows[random_rows],,drop = FALSE]
    }
    
    ReTrms.test <- mkReTrms(findbars(re.form[[2]]), mf.random)
    
    if (inherits(result$na.action.random, "omit")) {
      attr(ReTrms.test$Zt, "na.action") <- result$na.action.all
    } else {
      attr(ReTrms.test$Zt, "na.action") <- attr(mf.random, "na.action")
    }
    
    result$reTrms <- list(Zt      = ReTrms.test$Zt,
                          Lambdat = ReTrms.test$Lambdat,
                          flist   = ReTrms.test$flist,
                          cnms    = ReTrms.test$cnms)
  }
  
  result
}



# A formula or terms object with each variable that is one of 'columns', as the
# fit's frame has log(z) or offset(o), written as the symbol of that column. A terms
# object is read by position: its predvars are what a frame evaluates, and a
# variable's predvar can differ from its name (poly(x, 2) carries its
# coefficients), where the frame holds the fitted basis under the name.
frame_columns_as_names <- function(x, object, columns)
{
  variables <- as.list(attr(terms(object), "variables"))[-1L]
  labels <- column_names(attr(terms(object), "variables"))
  held <- vapply(variables, is.call, TRUE) & labels %in% columns
  if (inherits(x, "terms")) {
    own <- as.list(attr(x, "variables"))[-1L]
    own_labels <- column_names(attr(x, "variables"))
    predvars <- as.list(attr(x, "predvars"))
    for (i in which(vapply(own, is.call, TRUE) & own_labels %in% columns))
      predvars[[i + 1L]] <- as.name(own_labels[i])
    attr(x, "predvars") <- as.call(predvars)
    return(x)
  }
  sub_frame_columns(x, variables[held], labels[held])
}
