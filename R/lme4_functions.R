# Part of the lme4 package for estimating generalized linear
# mixed effect models. Copyright (C) 2003-2021 Douglas Bates,
# Martin Maechler, Ben Bolker, and Steven Walker.
# 
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 2 of the License, or
# (at your option) any later version.
# 
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
# 
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.


# Part of the reformulas package for specifying formulas for lme4 
# models.

# Whether an 'na.action' is dbarts' own, given as the function or its name.
keeps_predictors <- function(na.action)
  identical(na.action, dbarts::na.keepPredictors) || identical(na.action, "na.keepPredictors")

# The formula with each '.' written out as the columns of 'data' that no
# variable of the response names, which is what lm reads it as. Every later
# read is of a frame, and a frame holds a transformed response, log(y), as a
# column of its own that a '.' would take for a predictor.
write_out_dot <- function(formula, data)
{
  if ("." %not_in% all.names(formula) || length(formula) != 3L)
    return(formula)
  columns <- setdiff(names(data), all.vars(formula[[2L]]))
  if (length(columns) == 0L)
    return(formula)
  columns <- Reduce(function(sum, column) call("+", sum, column), lapply(columns, as.name))
  formula[[3L]] <- do.call(substitute, list(formula[[3L]], list(. = call("(", columns))))
  formula
}

# 'response_refusal' is the message for a response of more than one column.
# 'offset_replaced' is whether the counterfactual rows of a treatment fit have an
# offset given in place of the argument's.
glFormula <- function(formula, data = NULL, subset, weights, 
    na.action, offset, contrasts = NULL,
    start, mustart, etastart, 
    control = glmerControl(), verbose = FALSE,
    response_refusal = "response variable must be a vector", counterfactual = NULL,
    offset_replaced = FALSE, ...)
{
    control <- control$checkControl
    mf <- mc <- match.call()
    
    ignoreArgs <- c("start", "verbose", "devFunOnly", "optimizer", 
        "control", "nAGQ")
    l... <- list(...)
    l... <- l...[names(l...) %not_in% ignoreArgs]
    do.call(checkArgs, c(list("glmer"), l...))
    cstr <- "check.formula.LHS"
    checkCtrlLevels(cstr, control[[cstr]])
    denv <- checkFormulaData(formula, data,
                             checkLHS = control$check.formula.LHS == "stop")
    mc$formula <- formula <- read_group_terms(write_out_dot(as.formula(formula, env = denv), data))
    
    # Every variable of the formula, the weights and the offset are worked out
    # once, here, on all the rows of the data, and 'subset' once after them, as
    # model.frame() does. The frames of the parts take their columns from this one.
    fr.form <- subbart(subbars(formula))
    # where the caller's 'weights' and 'offset' are found by those names, in an
    # environment of its own so that the user's is left alone
    frame_env <- new.env(parent = environment(formula))
    environment(fr.form) <- frame_env
    for (i in c("weights", "offset")) {
      if (!eval(bquote(missing(x = .(i))))) 
        assign(i, get(i, parent.frame()), frame_env)
    }
    m <- match(c("data", "weights", "offset", "mustart", "etastart"), names(mf), 0L)
    mf <- mf[c(1L, m)]
    mf[[1L]] <- quote(stats::model.frame)
    mf$formula <- fr.form
    mf$na.action <- quote(stats::na.pass)
    # a one-column matrix or a Matrix package value is read as its vector
    for (i in intersect(c("weights", "offset"), names(mf)))
      mf[[i]] <- as.call(list(quoteInNamespace("row_values", TRUE), mf[[i]]))
    whole <- eval(mf, parent.frame())
    n_given <- nrow(whole)
    # what an offset written with a treatment reads goes beside the frame, for a
    # na.action of the user's
    cf_offsets <- cf_variables <- list()
    own_action <- is_users_na_action(na.action)
    if (own_action && !is.null(counterfactual) && counterfactual %in% all.vars(fr.form)) {
      variables <- as.list(attr(attr(whole, "terms"), "variables"))
      cf_offsets <- treatment_offsets(attr(whole, "terms"), if ("offset" %in% names(mc)) mc$offset,
                                      treatment_scopes(NULL, counterfactual, data, frame_env, seq_len(n_given),
                                                       n_given, FALSE))
      if (length(cf_offsets) > 0L) {
        cf_variables <- offset_variables(cf_offsets, counterfactual, data, frame_env, n_given)
        # the function is given the treatment as well where the formula has it in
        # its offset alone, or in a term that computes with it
        if (!any(vapply(variables, identical, NA, as.name(counterfactual))))
          cf_variables[[counterfactual]] <- as.name(counterfactual)
      }
    }
    cf_values <- lapply(cf_variables, eval, data, frame_env)
    # the place among the data's rows of each row that 'subset' keeps
    rows <- seq_len(n_given)
    subset <- eval(mc[["subset"]], data, frame_env)
    if (!is.null(subset)) {
      whole[["(row)"]] <- rows
      whole <- whole[subset, , drop = FALSE]
      rows <- whole[["(row)"]]
      whole[["(row)"]] <- NULL
      cf_values <- lapply(cf_values, take_rows, rows)
    }
    fr <- part_frame(fr.form, data, whole, stats::na.pass)
    if (NCOL(model.response(fr)) != 1L) stop(response_refusal, call. = FALSE)

    # Under na.keepPredictors a row missing only a value the forest reads is
    # kept, and the forest's frame drops only a missing response. The other
    # parts need their values, so their frames drop any incomplete row as
    # na.exclude does, which pads the fit's results back to the data's rows.
    # A missing weight or offset has no such home: it is refused on a row the
    # fit keeps, and a row dropped for another value drops with it.
    # A na.action of the user's is called once, on the whole frame, and each
    # part is read from what it returned.
    keep_predictors <- keeps_predictors(na.action)
    na_parametric <- if (keep_predictors) stats::na.exclude else na.action
    na_bart <- na.action
    cf_flipped <- NULL
    if (own_action) {
      na_parametric <- na_bart <- stats::na.pass
      given <- fr[names(fr) %not_in% names(cf_offsets)]
      attr(given, "terms") <- attr(fr, "terms")
      for (name in setdiff(names(cf_values), names(given))) given[[name]] <- cf_values[[name]]
      taken <- call_users_na_action(na.action, given)
      if (length(cf_offsets) > 0L) {
        scopes <- returned_scopes(counterfactual, taken$columns, frame_env)
        cf_offsets <- lapply(cf_offsets, sub_frame_columns, cf_variables, names(cf_variables))
        taken$columns[names(cf_offsets)] <- lapply(cf_offsets, function(expr) {
          value <- as.double(row_values(eval(expr, scopes$observed, frame_env)))
          if (!length(value) %in% c(1L, scopes$n))
            stop("the offset ", deparse1(expr), " has ", length(value), " values for the ", scopes$n,
                 " rows that 'na.action' returned; make what it reads columns of 'data'", call. = FALSE)
          rep_len(value, scopes$n)
        })
        cf_flipped <- offsets_at_other(cf_offsets[names(cf_offsets) != "(offset)" | !offset_replaced], scopes)
      }
      taken$columns <- taken$columns[names(taken$columns) %in% names(fr)]
      at <- held_at(taken, nrow(fr))
      fr <- with_taken_rows(fr, taken, cut = FALSE)
      whole <- with_taken_rows(whole, taken)
      # on the frame's rows
      if (is.null(taken$at)) rows <- NULL else rows[at] <- rows[taken$at]
      if (!is.null(at) && !is.null(cf_flipped))
        cf_flipped <- lapply(cf_flipped, function(x) x[match(seq_len(nrow(fr)), at)])
    }
    fr <- factorize(fr.form, fr, char.only = TRUE)
    attr(fr, "formula") <- formula
    attr(fr, "offset") <- mf$offset
    if (!missing(start) && is.list(start)) {
      attr(fr, "start") <- start$fixef
    }

    # the columns of a frame that some term reads, the response aside
    getVariableNames <- function(terms) {
      # "variables" holds everything, even what a . - XX construction removes,
      # which no term then reads
      factors <- attr(terms, "factors")
      if (NROW(factors) == 0L) return(character(0L))
      used <- rowSums(factors) > 0L
      used[attr(terms, "response")] <- FALSE
      column_names(attr(terms, "variables"))[used]
    }

    fixedform <- bartform <- ranform <- formula
    RHSForm(fixedform) <- nobart(nobars(RHSForm(formula)))
    RHSForm(bartform) <- allbart(nobars(RHSForm(formula)))
    RHSForm(ranform) <- subbars(RHSForm(reOnly(formula)))
    fixedfr <- part_frame(fixedform, data, whole, na_parametric)
    bartfr <- part_frame(bartform, data, whole, na_bart, drop.unused.levels = FALSE)
    ranfr <- part_frame(ranform, data, whole, na_parametric)
    if (own_action) refuse_missing_values(fixedfr, ranfr)
    bartterms <- attr(bartfr, "terms")
    ranterms <- attr(ranfr, "terms")
    parts <- list(fixed = fixedfr, bart = bartfr, random = ranfr)
    for (part in names(parts)) {
      own <- attr(parts[[part]], "terms")
      attr(attr(fr, "terms"), paste0("variables.", part)) <- attr(own, "variables")
      attr(attr(fr, "terms"), paste0("predvars.", part)) <- attr(own, "predvars")
      attr(attr(fr, "terms"), paste0("varnames.", part)) <- getVariableNames(own)
      attr(fr, paste0("na.action.", part)) <- attr(parts[[part]], "na.action")
    }
    attr(attr(fr, "terms"), "levels.bart") <-
      sapply(attr(attr(fr, "terms"), "varnames.bart"), function(n) levels(bartfr[[n]]), simplify = FALSE)
    # the fit's frame keeps the formula's own environment, and none of the
    # values held beside it
    environment(attr(fr, "terms")) <- environment(formula)
    
    # The total frame holds every row, and each component's frame is cut to
    # the rows the model keeps: those no component dropped for a missing
    # value. A component that dropped none of its own is cut as well, by the
    # rows the others dropped, so the response and every design sit on the
    # same rows.
    na.action.all <- c(attr(fixedfr, "na.action"), attr(bartfr, "na.action"), attr(ranfr, "na.action"))
    if (keep_predictors && (anyNA(model.weights(fr)) || anyNA(model.offset(fr)))) {
      # a row's own values, other than its weight and offset, as the fixed and
      # random parts read them
      own <- unique(c(names(fixedfr), names(ranfr)))
      own <- own[!(own %in% c("(weights)", "(offset)") | startsWith(own, "offset("))]
      incomplete <- !stats::complete.cases(whole[own])
      for (channel in c("weights", "offset")) {
        value <- if (channel == "weights") model.weights(fr) else model.offset(fr)
        if (any(is.na(value) & !incomplete))
          stop("'", channel, "' cannot be NA; use na.action = na.omit to drop those rows",
               call. = FALSE)
      }
    }
    
    if (length(na.action.all) > 0L) {
      na.action.all <- sort(na.action.all[!duplicated(na.action.all)])
      # "omit" or "exclude", as the components that dropped a row record it
      class(na.action.all) <- class(Find(Negate(is.null), list(
        attr(fr, "na.action.fixed"), attr(fr, "na.action.bart"), attr(fr, "na.action.random"))))
      
      attr(fr, "na.action.all") <- na.action.all
      
      all_rows <- seq_len(nrow(fr)) %not_in% na.action.all
      # a component frame's rows are the total frame's less its own dropped
      # ones; of those it keeps the rows no component dropped
      cut_to_kept <- function(frame)
        frame[all_rows[seq_len(nrow(fr)) %not_in% attr(frame, "na.action")], , drop = FALSE]
      
      fixedfr <- cut_to_kept(fixedfr)
      bartfr <- cut_to_kept(bartfr)
      ranfr <- cut_to_kept(ranfr)
      # the fixed design is built on the rows kept: a level held only by a row
      # that another part dropped has no column, whichever part dropped it
      # (a factor with every level in use is left as it is, contrasts and all)
      for (name in names(fixedfr)) {
        column <- fixedfr[[name]]
        if (is.factor(column) && !is.matrix(column) && length(unique(column[!is.na(column)])) < nlevels(column)) {
          if (!is.null(attr(column, "contrasts")))
            warning(gettextf("contrasts dropped from factor %s due to missing levels", name), call. = FALSE)
          fixedfr[[name]] <- droplevels(column)
        }
      }
    }
    
    # a treatment of one value is refused ahead of the model matrix, which stops
    # for a factor in words of its own
    z <- if (!is.null(counterfactual)) fr[[counterfactual]][seq_len(nrow(fr)) %not_in% na.action.all]
    if (length(unique(z[!is.na(z)])) == 1L) refuse_treatment_values(z, counterfactual)

    if (length(attr(ranterms, "term.labels")) > 0L) {
      reTrms <- mkReTrms(findbars(RHSForm(formula)), ranfr)
      
      wmsgNlev <- checkNlevels(reTrms$flist, n = nrow(ranfr), control, allow.n = TRUE)
      wmsgZdims <- checkZdims(reTrms$Ztlist, n = nrow(ranfr), control, allow.n = TRUE)
      wmsgZrank <- checkZrank(reTrms$Zt, n = nrow(ranfr), control, nonSmall = 1e+06, 
          allow.n = TRUE)
    } else {
      reTrms = list()
    }
    
    # dbartsData evaluates its formula against the frame it is given, and the
    # model frame holds a transformed variable, log(v), as a column named
    # "log(v)" with no column v. Each such variable is written as the symbol
    # of its column, so the formula reads the column instead of recomputing
    # it from a variable the frame lacks. An offset() term keeps its call.
    bartvars <- as.list(attr(bartterms, "variables"))[-1L]
    bartvarnames <- names(bartfr)[seq_along(bartvars)]
    is_transform <- vapply(bartvars, function(v)
      is.call(v) && !identical(v[[1L]], as.name("offset")), logical(1L))
    if (any(is_transform))
      bartform <- sub_frame_columns(bartform, bartvars[is_transform], bartvarnames[is_transform])

    # dbartsData can't handle columns in the model frame not in the formula terms, so we
    # pull out  "(offset)" if it exists
    bartprednames <- column_names(attr(bartterms, "variables"))
    if (any(names(bartfr) %not_in% bartprednames)) {
      keepcols <- names(bartfr) %in% bartprednames
      bartfr <- bartfr[,keepcols, drop = FALSE]
      attr(bartfr, "terms") <- bartterms
      attr(attr(bartfr, "terms"), "dataClasses") <- attr(bartterms, "dataClasses")[keepcols]
      bartterms <- attr(bartfr, "terms")
      attr(attr(fr, "terms"), "varnames.bart") <- getVariableNames(bartterms)
    }
    
    # Factors in the bart() part get dbarts's categorical splits: one column
    # per factor, with the tree prior choosing level subsets to split on,
    # rather than one indicator column per level. This applies only to the
    # bart() component; fixed effects keep model.matrix contrasts and random
    # effects keep the lme4 grouping-factor machinery untouched. dbartsData
    # refuses a design with no term in its own words, so the check is made
    # before it.
    if (length(attr(bartterms, "term.labels")) == 0L)
      stop("no bart component detected in formula; consider using rstanarm package instead")
    # a bart() part whose every column holds one value on the rows in the
    # likelihood, or on every row kept where fewer than two are in, has no split
    # between two of them and would act as one more intercept
    rows_in <- rows_in_likelihood(model.weights(fr)[seq_len(nrow(fr)) %not_in% na.action.all], nrow(bartfr))
    if (length(rows_in) < 2L) rows_in <- seq_len(nrow(bartfr))
    constant_cols <- constant_bart_columns(
      bartfr[rows_in, setdiff(seq_along(bartfr), attr(bartterms, "response")), drop = FALSE])
    if (!is.null(constant_cols))
      stop("no bart component detected in formula: every bart() predictor holds one value on the rows ",
           if (length(rows_in) < nrow(bartfr)) "of positive weight (" else "kept (",
           paste0("'", constant_cols, "'", collapse = ", "),
           "); consider using rstanarm package instead")
    bartData <- dbarts::dbartsData(bartform, bartfr, factors = "categorical", keep.data = FALSE)

    X <- fixed_model_matrix(fixedform, fixedfr, contrasts, announce = TRUE)
    # drop intercept, offset; the contrasts each factor was coded by stay on
    # the design, for a design built later on other rows
    keepcols <- colnames(X) %not_in% c("(Intercept)", "`(offset)`")
    X <- structure(X[,keepcols,drop=FALSE], assign = attr(X, "assign")[keepcols],
                   contrasts = attr(X, "contrasts"))
    if (is.null(rankX.chk <- control[["check.rankX"]])) 
      rankX.chk <- eval(formals(lmerControl)[["check.rankX"]])[[1]]
    X <- drop_level_dependent_cols(X, kind = rankX.chk, tol = 1e-07)
    if (is.null(scaleX.chk <- control[["check.scaleX"]])) 
      scaleX.chk <- eval(formals(lmerControl)[["check.scaleX"]])[[1]]
    X <- checkScaleX(X, kind = scaleX.chk)
    
    terms <- attr(fr, "terms")
    
    varnames.random <- attr(terms, "varnames.random")
    varnames.fixed  <- attr(terms, "varnames.fixed")
    varnames.bart   <- attr(terms, "varnames.bart")
    
    varnames.mixed <- varnames.bart %in% varnames.random | varnames.bart %in% varnames.fixed
    if (any(varnames.mixed) && as.integer(verbose) > -1L) {
      warning("variable(s) '", paste0(varnames.bart[varnames.mixed], collapse = "', '"),
              "' that appear in both parametric and nonparametric are not identifiable; ",
              "model will fit but some results may be uninterpretable")
    }
    
    if (length(varnames.random) == 0L && length(varnames.fixed) == 0L)
      stop("no parametric component detected in formula; consider using dbarts package instead")
    
    result <- list(fr = fr, X = X, bartData = bartData, reTrms = reTrms, formula = formula, 
                   terms = terms, env = frame_env, counterfactual_offsets = cf_flipped,
                   rows = rows, n_given = n_given)
    if (length(reTrms) > 0L)
      result$wmsgs <- c(Nlev = wmsgNlev, Zdims = wmsgZdims, Zrank = wmsgZrank)
    
    result
}

# The model frame of the formula 'part', whose variables are all in 'whole', a
# frame of the variables, weights and offset on the rows that are fit: what
# model.frame() gives on the data, with none of them worked out again.
part_frame <- function(part, data, whole, na.action, drop.unused.levels = TRUE)
{
  tt <- terms(part, data = data)
  variables <- attr(attr(whole, "terms"), "variables")
  at <- match(column_names(attr(tt, "variables")), column_names(variables))
  attr(tt, "predvars") <- as.call(c(quote(list), lapply(names(whole)[at], as.name)))
  beside <- names(whole)[-seq_along(variables[-1L])]
  read <- as.call(c(quote(stats::model.frame), quote(tt), quote(whole),
                    stats::setNames(lapply(beside, as.name), gsub("[()]", "", beside))))
  read$drop.unused.levels <- drop.unused.levels
  read$na.action <- na.action
  frame <- eval(read)
  attr(attr(frame, "terms"), "predvars") <- attr(attr(whole, "terms"), "predvars")[c(1L, at + 1L)]
  # the rows that a na.action of the user's left out of 'whole'
  if (is.null(attr(frame, "na.action"))) attr(frame, "na.action") <- attr(whole, "na.action")
  frame
}

# The names of the columns of a bart() model frame when every one holds a
# single value, else NULL; an offset is no predictor, and a matrix-valued
# term counts per column.
constant_bart_columns <- function(frame) {
  labels <- character(0L)
  constant <- logical(0L)
  for (j in seq_along(frame)) {
    name <- names(frame)[j]
    if (grepl("^offset\\(", name)) next
    column <- frame[[j]]
    if (is.matrix(column)) {
      sub <- if (is.null(colnames(column))) seq_len(ncol(column)) else colnames(column)
      labels <- c(labels, paste0(name, sub))
      constant <- c(constant, vapply(seq_len(ncol(column)), function(k)
        length(unique(column[, k])) <= 1L, logical(1L)))
    } else {
      labels <- c(labels, name)
      constant <- c(constant, length(unique(column)) <= 1L)
    }
  }
  if (length(constant) > 0L && all(constant)) labels else NULL
}

getMerControls <- function() {
  merControl <-
    function(optimizer="nloptwrap",
             restart_edge=TRUE,
             boundary.tol=1e-5,
             calc.derivs=NULL,
             use.last.params=FALSE,
             sparseX=FALSE,
             standardize.X=FALSE,
             autoscale=NULL,
             check.nobs.vs.rankZ="ignore",
             check.nobs.vs.nlev="stop",
             check.nlev.gtreq.5="ignore",
             check.nlev.gtr.1="stop",
             check.nobs.vs.nRE="stop",
             check.rankX = c("message+drop.cols",
                             "silent.drop.cols", "warn+drop.cols",
                             "stop.deficient", "ignore"),
             check.scaleX = c("warning","stop","silent.rescale",
                              "message+rescale","warn+rescale","ignore"),
             check.formula.LHS = "stop",
             check.conv.nobsmax = 1e4,
             check.conv.nparmax = 10,
             check.conv.grad     = .makeCC("warning", tol = 2e-3, relTol = NULL),
             check.conv.singular = .makeCC(action = "message", tol = getSingTol()),
             check.conv.hess     = .makeCC(action = "warning", tol = 1e-6),
             optCtrl = list(),
             mod.type="lmer"
             ) {

        stopifnot(is.list(optCtrl))
        if (mod.type=="glmer" && length(optimizer)==1) {
            optimizer <- replicate(2,optimizer)
        }
        c.opts <- paste0(mod.type,"Control")
        merOpts <- getOption(c.opts)
        if (!is.null(merOpts)) {
            nn <- names(merOpts)
            nn.ok <- .get.checkingOpts(names(merOpts))
            if (length(nn.ignored <- setdiff(nn,nn.ok))>0) {
                warning("some options in ",shQuote(sprintf("getOption('%s')",c.opts)),
                        " ignored : ",paste(nn.ignored,collapse=", "))
            }
            for (arg in nn.ok) {
                if (do.call(missing,list(arg)))
                    assign(arg,merOpts[[arg]])
            }
        }
        check.rankX <- match.arg(check.rankX)
        check.scaleX <- match.arg(check.scaleX)
        me <- sys.function()
        chk.cconv(check.conv.grad,     me)
        chk.cconv(check.conv.singular, me)
        chk.cconv(check.conv.hess    , me)

        if (mod.type=="glmer" && use.last.params && calc.derivs) {
            warning("using ",shQuote("use.last.params"),"=TRUE and ",
                    shQuote("calc.derivs"),"=TRUE with ",shQuote("glmer"),
                    " will not give backward-compatible results")
        }

        ret <- namedList(optimizer,
                         restart_edge,
                         boundary.tol,
                         calc.derivs,
                         use.last.params,
                         checkControl =
                             namedList(autoscale,
                                       check.nobs.vs.rankZ,
                                       check.nobs.vs.nlev,
                                       check.nlev.gtreq.5,
                                       check.nlev.gtr.1,
                                       check.nobs.vs.nRE,
                                       check.rankX,
                                       check.scaleX,
                                       check.formula.LHS),
                         checkConv=
                             namedList(check.conv.nobsmax,
                                       check.conv.nparmax,
                                       check.conv.grad,
                                       check.conv.singular,
                                       check.conv.hess),
                         optCtrl=optCtrl)
        if (mod.type=="glmer") {
            ret <- c(ret, namedList(tolPwrss,
                                    compDev,
                                    nAGQ0initStep))
            ret$checkControl <- c(ret$checkControl,
                                 namedList(check.response.not.const))
        }
        class(ret) <- c(c.opts, "merControl")
        ret
    }

  lmerControl <- merControl
  glmerControl <- merControl
  formals(glmerControl)[["check.conv.nparmax"]] <- 20
  formals(glmerControl)[["optimizer"]] <- c("bobyqa","Nelder_Mead")
  formals(glmerControl)[["mod.type"]] <- "glmer"
  formals(glmerControl)[["restart_edge"]] <- FALSE
  formals(glmerControl) <- c(formals(glmerControl),
                             list(tolPwrss=1e-7,
                                  compDev = TRUE,
                                  nAGQ0initStep = TRUE,
                                  check.response.not.const="stop")
                             )
  list(lmer = lmerControl, glmer = glmerControl)
}
merControls <- getMerControls()
rm(getMerControls)

glmerControl <- merControls$glmer

tolPwrss <- NULL
compDev <- NULL
nAGQ0initStep <- NULL
check.response.not.const <- NULL

lmerControl <- merControls$lmer
rm(merControls)

checkArgs <- function (type, ...) 
{
  l... <- list(...)
  if (isTRUE(l...[["sparseX"]])) warning("sparseX = TRUE has no effect at present",call.=FALSE)
  if(length(l... <- list(...))) {
    if (!is.null(l...[["family"]])) {
      warning("calling lmer with family() is deprecated: please use glmer() instead",call.=FALSE)
      type <- "glmer"
    }
    if (!is.null(l...[["method"]])) {
      msg <- paste("Argument", sQuote("method"), "is deprecated.")
      if (type == "lmer")
        msg <- paste(msg, "Use the REML argument to specify ML or REML estimation.")
      else if (type == "glmer")
        msg <- paste(msg, "Use the nAGQ argument to specify Laplace (nAGQ=1) or adaptive",
                     "Gauss-Hermite quadrature (nAGQ>1).  PQL is no longer available.")
      warning(msg,call.=FALSE)
      l... <- l...[names(l...) != "method"]
    }
    if(length(l...)) {
      warning("extra argument(s) ",
              paste(sQuote(names(l...)), collapse=", "),
              " disregarded",call.=FALSE)
    }
  }
}

checkCtrlLevels <- function (cstr, val, smallOK=FALSE)
{
  bvals <- c("message","warning","stop","ignore")
  if (smallOK) bvals <- outer(bvals, c("","Small"), paste0)
  if (!is.null(val) && !val %in% bvals)
    stop("invalid control level ",sQuote(val)," in ",cstr,": valid options are {",
         paste(sapply(bvals,sQuote),collapse=","),"}")
  invisible(NULL)
}

checkFormulaData <- function (formula, data, checkLHS = TRUE, checkData = TRUE, debug = FALSE) 
{
    wd <- tryCatch(force(data), error = identity)
    if (bad.data <- inherits(wd,"error")) {
        bad.data.msg <- wd$message
    }
    if (bad.data || debug) {
        varex <- function(v, env) exists(v, envir=env, inherits=FALSE)
        allvars <- all.vars(as.formula(formula))
        allvarex <- function(env, vvec=allvars) all(vapply(vvec, varex, NA, env))
    }
    if (bad.data) {
        if (allvarex(environment(formula))) {
            stop("bad 'data', but variables found in environment of formula: ",
                 "try specifying 'formula' as a formula rather ",
                 "than a string in the original model",call.=FALSE)
        } else {
            stop("bad 'data': ", bad.data.msg, call. = FALSE)
        }
    } else {
        denv <-
            if (is.null(data)) {
                if (!is.null(ee <- environment(formula))) {
                    ee
            } else {
                parent.frame(2L)
            }
        } else
            list2env(data)
    }
    if (debug) {
        cat("Debugging parent frames in checkFormulaData:\n")
        glEnv <- 1L
        while (!identical(parent.frame(glEnv),.GlobalEnv)) {
            glEnv <- glEnv+1L
        }
        for (i in 1:glEnv) {
            OK <- allvarex(parent.frame(i))
            cat("vars exist in parent frame ", i)
            if (i == glEnv) cat(" (global)")
            cat(" ",OK, "\n")
        }
        cat("vars exist in env of formula ", allvarex(denv), "\n")
    }

    stopifnot(!checkLHS || length(as.formula(formula,env=denv)) == 3)
    return(denv)

}

mkReTrms <- function (bars, fr, drop.unused.levels=TRUE,
                     reorder.terms=TRUE,
                     reorder.vars=FALSE,
                     calc.lambdat = TRUE,
                     sparse = NULL)
{
  if (!length(bars))
    stop("No random effects terms specified in formula",call.=FALSE)
  stopifnot(is.list(bars), vapply(bars, is.language, NA),
            inherits(fr, "data.frame"))
  names(bars) <- barnames(bars)
  term.names <- vapply(bars, deparse1, "")
  blist <- lapply(bars, mkBlist, fr, drop.unused.levels,
                  reorder.vars = reorder.vars, sparse = sparse)
  nl <- vapply(blist, `[[`, 0L, "nl")
  
  ord <- seq_along(nl)
  if (reorder.terms) {
      if (any(diff(nl) > 0)) {
          ord <- rev(order(nl))
          blist      <- blist     [ord]
          nl         <- nl        [ord]
          term.names <- term.names[ord]
      }
  }
  # diag(x | g) is the model of a term for each of its columns
  diagonal <- vapply(bars[ord], is_diag_term, NA, USE.NAMES = FALSE)
  columns <- ifelse(diagonal, lengths(lapply(blist, `[[`, "cnms")), 1L)
  term <- rep(seq_along(blist), columns)
  blist <- unlist(Map(split_block, blist, columns), recursive = FALSE)
  nl <- rep(nl, columns)
  term.names <- rep(term.names, columns)
  names(blist) <- names(nl) <- barnames(bars[ord])[term]
  Ztlist <- lapply(blist, `[[`, "sm")
  Zt <- do.call(rbind, Ztlist)
  names(Ztlist) <- term.names
  q <- nrow(Zt)

  cnms <- lapply(blist, `[[`, "cnms")
  nc <- lengths(cnms)

  if (calc.lambdat)
      nth <- as.integer((nc * (nc+1))/2)
      nb <- nc * nl

  if (sum(nb) != q) {
      stop(sprintf("total number of RE (%d) not equal to nrow(Zt) (%d)",
                   sum(nb),q))
  }
  boff <- cumsum(c(0L, nb))
  if (calc.lambdat) thoff <- cumsum(c(0L, nth))

  if (calc.lambdat) {
      mk_b <-function(i) {
          mm <- matrix(seq_len(nb[i]), ncol = nc[i],
                       byrow = TRUE)
          dd <- diag(nc[i])
          ltri <- lower.tri(dd, diag = TRUE)
          ii <- row(dd)[ltri]
          jj <- col(dd)[ltri]

          data.frame(i = as.vector(mm[, ii]) + boff[i],
                     j = as.vector(mm[, jj]) + boff[i],
                     x = as.double(rep.int(seq_along(ii),
                                           rep.int(nl[i], length(ii))) +
                                   thoff[i]))
      }
      Lambdat <- t(do.call(Matrix::sparseMatrix,
                           do.call(rbind,
                                   lapply(seq_along(blist), mk_b))))
      Lind <- as.integer(Lambdat@x)
  } else {
      Lambdat <- Lind <- NULL
  }
  thet <- NULL
  if (calc.lambdat)  thet <- numeric(sum(nth))
  ll <- list(Zt = drop0(Zt), theta = thet, Lind = Lind,
             Gp = unname(c(0L, cumsum(nb))))

  ll$lower <- -Inf * (thet + 1)
  if (calc.lambdat) {
      ll$lower[unique(diag(Lambdat))] <- 0
      Lambdat@x[] <- ll$theta[ll$Lind]
  }      
  ll$theta[] <- is.finite(ll$lower)
  ll$Lambdat <- Lambdat

  fl <- lapply(blist, `[[`, "ff")

  fnms <- names(fl)
  if (length(fnms) > length(ufn <- unique(fnms))) {
    fl <- fl[match(ufn, fnms)]
    asgn <- match(fnms, ufn)
  } else asgn <- seq_along(fl)
  names(fl) <- ufn

  attr(fl, "assign") <- asgn
  ll$flist <- fl
  ll$cnms <- cnms
  ll$numeric <- lapply(blist, `[[`, "numeric")
  ll$Ztlist <- Ztlist
  ll$nl <- nl
  ll$ord <- ord
  # which term of the formula each of these belongs to, and whether as one of
  # diag()'s columns
  ll$term <- term
  ll$diagonal <- diagonal[term]
  ll
}

# A block of mkBlist() as 'n' blocks, one for each of its columns, or as it is
# for an n of 1.
split_block <- function(block, n)
{
  if (n == 1L) return(list(block))
  lapply(seq_len(n), function(j) {
    block$sm <- block$sm[seq.int(j, by = n, length.out = block$nl), , drop = FALSE]
    block$cnms <- block$cnms[j]
    block$numeric <- block$numeric[j]
    block
  })
}

makeOp <- function(x, y, op=NULL)
{
  if (is.null(op) || missing(y)) {
    if (is.null(op)) {
      substitute(OP(X),list(X=x,OP=y))
    } else {
      substitute(OP(X),list(X=x,OP=op))
    }
  } else substitute(OP(X,Y), list(X=x,OP=op,Y=y))
}

expandDoubleVert <- function(term) {
  frml <- formula(substitute(~x,list(x=term[[2]])))
  tt <- terms(frml)
  newtrms <- lapply(attr(tt, "term.labels"),
                    function(t) {
                        sumTerms(list(0, toLang(t)))
                    })
  if(attr(tt, "intercept") != 0) {
    newtrms <- c(1, newtrms)
  }
  if (length(newtrms) == 0L) refuse_empty_term(term)
  res <- lapply(newtrms,
         function(t) {
             makeOp(
                 makeOp(t, term[[3]], quote(`|`)),
                 quote(`(`)
             )
         })
  return(res)
}

sumTerms <- function(termList) {
    Reduce(function(x,y) makeOp(x,y,op=quote(`+`)),termList)
}

anySpecial <- function(term, specials=findReTrmClasses(), fast = FALSE)
{
  if (fast) return(any(specials %in% all.names(term)))
  has_s <- FALSE
  as2 <- function(expr) {
    if (length(expr) == 1) return(NULL)
    for (ss in specials) {
      if (identical(expr[[1]], as.name(ss))) {
        assign("has_s", TRUE, environment(as2))
        break
      }
    }
    if (has_s) return(NULL)
    lapply(expr[-1], as2)
  }
  as2(term)
  return(has_s)
}

inForm <- function(form, value) {
    if (any(sapply(form,identical,value))) return(TRUE)
    if (all(sapply(form,length)==1)) return(FALSE)
    return(any(vapply(form,inForm,value,FUN.VALUE=logical(1))))
}


esfun <- function(x) {
  if (length(x)==1 || !anySpecial(x, "|")) return(x)
  if (length(x)==2) {
    return(lapply(esfun(x[[2]]),  makeOp, y=x[[1]]))
  }
  if (length(x)==3) {
    if (x[[1]]==quote(`|`)) {
      return(lapply(expandGrpVar(x[[3]]),
                    makeOp, x=x[[2]], op=quote(`|`)))
    } else {
      return(x)
    }
  }
}

.valid_covstruct <- c(
  diag = 0,
  us   = 1,
  cs   = 2,
  ar1  = 3,
  ou   = 4,
  exp = 5,
  gau = 6,
  mat = 7,
  toep = 8,
  rr = 9,
  homdiag = 10
)

findReTrmClasses <- function() {
    c(names(.valid_covstruct), "s")
}

toLang <- function(x) parse(text=x)[[1]]

expandGrpVar <- function(f) {
  form <- as.formula(makeOp(f,quote(`~`)))
  mm <- terms(form)
  tl <- attr(mm,"term.labels")
  switch_order <- function(x) paste(rev(unlist(strsplit(x, ":"))), collapse = ":")
  if (inForm(f, quote(`/`))) {
    tl <- unname(vapply(tl, switch_order, character(1)))
    tl <- rev(tl)
  }
  res <- lapply(tl, toLang)
  return(res)
}


expandAllGrpVar <- function(bb) {
  if (!is.list(bb))
    expandAllGrpVar(list(bb))
  else {
    for (i in seq_along(bb)) {
      return(unlist(lapply(bb,esfun)))
    }
  }
}

findbars_x <- function(term,
                debug=FALSE,
                specials=character(0),
                default.special="us",
                target = '|',
                expand_doublevert_method = c("diag_special", "split"))
{
  expand_doublevert_method <- match.arg(expand_doublevert_method)

  if (length(term) == 3 && identical(term[[1]], quote(`~`))) {
    term <- RHSForm(term, as.form = TRUE)
  }
  ds <- if (is.null(default.special)) {
    NULL
  } else {
    eval(substitute(as.name(foo),list(foo=default.special)))
  }
  
  fbx <- function(term) {
    if (is.name(term) || !is.language(term) || !holds_terms(term)) return(NULL)
    if (is_diag_term(term) || list(term[[1]]) %in% lapply(specials,as.name)) {
      if (debug) cat("special: ",deparse(term),"\n")
      return(term)
    }
    if (term[[1L]] == as.name(target)) {
      if (debug) {
        tt <- if (target == '|') "bar" else sprintf('"%s"', target)
        cat(sprintf("%s term: %s\n", tt, deparse(term)))
      }
      if (is.null(ds)) return(term)
      return(makeOp(term, ds))
    }
    if (term[[1L]] == as.name("||")) {
      if (expand_doublevert_method == "diag_special") {
          return(makeOp(makeOp(term[[2]], term[[3]],
                               op = quote(`|`)),
                        as.name("diag")))
      }
      return(lapply(expandDoubleVert(term), fbx))
    }
    if (term[[1L]] == as.name("(")) {
      if (debug) cat("paren term:",deparse(term),"\n")
      return(fbx(term[[2]]))
    }
    stopifnot(is.call(term))
    if (length(term) == 2) {
        ## unary operator, decompose argument
        if (debug) cat("unary operator:",deparse(term[[2]]),"\n")
        return(fbx(term[[2]]))
    }
    ## binary operator, decompose both arguments
    f2 <- fbx(term[[2]])
    f3 <- fbx(term[[3]])

    if (debug) { cat("binary operator:",deparse(term[[2]]),",",
                     deparse(term[[3]]),"\n")
                     cat("term 2: ", deparse(f2), "\n")
                     cat("term 3: ", deparse(f3), "\n")
    }
    c(f2, f3)
  }

  fbx_term <- fbx(term)
  if (debug) cat("fbx(term): ", deparse(fbx_term))
  expandAllGrpVar(fbx_term)
}

findbars <- function (term) 
{
  findbars_x(term,
             default.special=NULL,
             expand_doublevert_method = "split")
}

RHSForm <- function (form, as.form = FALSE) 
{
  if (!as.form) return(form[[length(form)]])
  if (length(form)==2) return(form)
  form[[2]] <- NULL
  if (length(vars <- attr(form,"variables"))>0) {
    attr(form,"variables") <- vars[-2]
  }
  if (is.null(attr(form,"response"))) {
    attr(form,"response") <- 0
  }
  if (length(facs <- attr(form,"factors"))>0) {
    attr(form,"factors") <- facs[-1,]
  }
  return(form)
}

makeFac <- function(x,char.only=FALSE) {
    if (!is.factor(x) && (!char.only || is.character(x))) factor(x) else x
}

factorize <- function (x, frloc, char.only = FALSE) 
{
  for (i in all.vars(RHSForm(x))) {
    if (!is.null(curf <- frloc[[i]]))
      frloc[[i]] <- makeFac(curf,char.only)
  }
  return(frloc)
}

checkNlevels <- function (flist, n, ctrl, allow.n = FALSE) 
{
  stopifnot(is.list(ctrl), is.numeric(n))
  nlevelVec <- vapply(flist, function(x) nlevels(factor(x, exclude=NA)), 1)

  cstr <- "check.nlev.gtr.1"
  checkCtrlLevels(cstr, cc <- ctrl[[cstr]])
  if (doCheck(cc) && any(nlevelVec < 2)) {
      wstr <- "grouping factors must have > 1 sampled level"
      switch(cc,
             "warning" = warning(wstr,call.=FALSE),
             "stop"    =    stop(wstr,call.=FALSE),
             stop(gettextf("unknown check level for '%s'", cstr), domain=NA))
  } else wstr <- character()

  cstr <- "check.nobs.vs.nlev"
  checkCtrlLevels(cstr, cc <- ctrl[[cstr]])
  if (doCheck(cc) && any(if(allow.n) nlevelVec > n else nlevelVec >= n)) {
      w <- if (allow.n) which(nlevelVec>n) else which(nlevelVec>=n)
      bad_facs <- names(nlevelVec)[w]
      wst2 <- gettextf(
          "number of levels of each grouping factor must be %s number of observations",
          if(allow.n) "<=" else "<")
      wst2 <- paste0(wst2," (problems: ",paste(bad_facs,collapse=", "),")")
      switch(cc,
             "warning" = warning(wst2, call.=FALSE),
             "stop"    =    stop(wst2, call.=FALSE)
             )
  } else wst2 <- character()

  cstr <- "check.nlev.gtreq.5"
  checkCtrlLevels(cstr, cc <- ctrl[[cstr]])
  if (doCheck(cc) && any(nlevelVec < 5)) {
      wst3 <- "grouping factors with < 5 sampled levels may give unreliable estimates"
      switch(cc,
             "warning" = warning(wst3, call.=FALSE),
             "stop"    = stop   (wst3, call.=FALSE),
             stop(gettextf("unknown check level for '%s'", cstr), domain=NA))
  } else wst3 <- character()
  c(wstr, wst2, wst3)
}

checkZdims <- function (Ztlist, n, ctrl, allow.n = FALSE) 
{
  stopifnot(is.list(Ztlist), is.numeric(n))
  cstr <- "check.nobs.vs.nRE"
  checkCtrlLevels(cstr, cc <- ctrl[[cstr]])
  term.names <- names(Ztlist)
  rows <- vapply(Ztlist, nrow, 1L)
  cols <- vapply(Ztlist, ncol, 1L)
  stopifnot(all(cols == n))
  if (doCheck(cc)) {
      unique(unlist(lapply(seq_along(Ztlist), function(i) {
          ww <- wmsg(cols[i], rows[i], allow.n, "number of observations",
                     "number of random effects",
                     sprintf(" for term (%s)", term.names[i]))
          if(ww$unident) {
              switch(cc,
                     "warning" = warning(ww$wstr, call.=FALSE),
                     "stop"    = stop   (ww$wstr, call.=FALSE),
                     stop(gettextf("unknown check level for '%s'", cstr), domain=NA))
              ww$wstr
          } else character()
      })))
  } else character()
}

checkZrank <- function(Zt, n, ctrl, nonSmall = 1e6, allow.n=FALSE)
{
  stopifnot(is.list(ctrl), is.numeric(n), is.numeric(nonSmall))
  cstr <- "check.nobs.vs.rankZ"
  if (doCheck(cc <- ctrl[[cstr]])) {
    checkCtrlLevels(cstr, cc, smallOK=TRUE)
    d <- dim(Zt)
    doTr <- d[1L] < d[2L]
    if(!(grepl("Small",cc) && prod(d) > nonSmall)) {
      rankZ <- rankMatrix(if(doTr) t(Zt) else Zt, method="qr")
      ww <- wmsg(n, rankZ, allow.n, "number of observations", "rank(Z)")
      if(is.na(rankZ)) {
        cc <- "stop"
        ww <-
            list(unident = TRUE,
                 wstr = sub("^.*;",
                            "rank(Z) is NA: invalid random effect factors?",
                            ww$wstr))
      }
      if (ww$unident) {
        switch(cc,
               "warningSmall" =, "warning" = warning(ww$wstr,call.=FALSE),
               "stopSmall" =, "stop" = stop(ww$wstr,call.=FALSE),
               stop(gettextf("unknown check level for '%s'", cstr),
                    domain=NA))
        ww$wstr
      } else character()
    } else character()
  } else character()
}
 
# replaces each occurrence of vars[[i]] in term by the symbol names[[i]]; a
# match ends the descent, so log(v) becomes one symbol, not log of one
sub_frame_columns <- function(term, vars, names)
{
  for (i in seq_along(vars))
    if (identical(term, vars[[i]])) return(as.name(names[[i]]))
  if (is.call(term) && length(term) > 1L)
    for (j in seq.int(2L, length(term)))
      if (!identical(term[[j]], quote(expr = ))) term[[j]] <- sub_frame_columns(term[[j]], vars, names)
  term
}

subbart <- function(term)
{
  if (is.name(term) || !is.language(term) || is_function_code(term) || is_one_term(term))
    return(term)
  
  if (length(term) == 2) {
    if (term[[1]] == as.name("bart"))
      term[[1]] <- as.name("(")
    term[[2]] <- subbart(term[[2]])
    return(term)
  }
  
  for (j in seq_along(term)[-1L])
    if (!identical(term[[j]], quote(expr = ))) term[[j]] <- subbart(term[[j]])
  term
}

sub_specials <- function (term,
                          specials = c("|", "||", "s"),
                        keep_args = c(2L, 2L, NA_integer_)) {
  if (is.name(term) || !is.language(term) || !holds_terms(term))
    return(term)
  term <- bar_of(term)
  for (i in seq_along(specials)) {
    if (is.call(term) && term[[1]] == as.name(specials[i])) {
      if (is.na(keep_args[i])) {
        if (!is.null(names(term))) {
          term <- term[names(term)==""]
        }
      } else {
        term <- term[1:(1+keep_args[i])]
      }
      term[[1]] <- as.name("+")
    }
  }
  for (j in 2:length(term)) {
    term[[j]] <- sub_specials(term[[j]],
                              specials = specials,
                              keep_args = keep_args)
  }
  term
}

subbars <- function (term) 
  sub_specials(term, specials = c("|", "||"), keep_args = c(2L, 2L))

chkRank.drop.cols <- function(X, kind, tol = 1e-7, method = "qr")
{
  stopifnot(is.matrix(X))
  kinds <- eval(formals(lmerControl)[["check.rankX"]])
  if (!kind %in% kinds) stop(gettextf("undefined option for 'kind': %s", kind))

  if(kind == "ignore") return(X)
  p <- ncol(X)
  if (kind == "stop.deficient") {
    if ((rX <- Matrix::rankMatrix(X, tol=tol, method=method)) < p)
      stop(gettextf(sub("\n +", "\n",
            "the fixed-effects model matrix is column rank deficient (rank(X) = %d < %d = p);
             the fixed effects will be jointly unidentifiable"),
                    rX, p), call. = FALSE)
  } else {
    qr.X <- qr(X, tol = tol, LAPACK = FALSE)
    rnkX <- qr.X$rank
    if (rnkX == p)
        return(X)

    msg <- sprintf(ngettext(p - rnkX,
            "fixed-effect model matrix is rank deficient so dropping %d column / coefficient",
            "fixed-effect model matrix is rank deficient so dropping %d columns / coefficients"),
                   p - rnkX)
    if (kind != "silent.drop.cols")
      (if(kind == "warn+drop.cols") warning else message)(msg, domain = NA)
    contr <- attr(X, "contrasts")
    asgn <- attr(X, "assign")

    keep <- qr.X$pivot[seq_len(rnkX)]
    dropped.names <- colnames(X[,-keep,drop=FALSE])
    X <- X[, keep, drop = FALSE]
    if (Matrix::rankMatrix(X, tol=tol, method=method) < ncol(X))
        stop(gettextf("Dropping columns failed to produce full column rank design matrix"),
             call. = FALSE)

    if(!is.null(contr)) attr(X, "contrasts") <- contr
    if(!is.null(asgn))  attr(X, "assign")    <- asgn[keep]
    attr(X, "msgRankdrop") <- msg
    attr(X, "col.dropped") <- setNames(qr.X$pivot[(rnkX+1L):p],
                                       dropped.names)
  }
  X
}
# lme4's rank check on a fixed-effect design that holds no intercept column.
# The BART component carries the overall level and every fixed-effect column
# is centered, so a column the level makes redundant (one cell of 'f:h', a
# constant) is dropped as from a design with an intercept: the check runs with
# an intercept column in front, which the pivoted QR keeps, and that column is
# removed after, so the dropped indices count the columns of X.
drop_level_dependent_cols <- function(X, kind, tol = 1e-7)
{
  X1 <- chkRank.drop.cols(
    structure(cbind("(Intercept)" = 1, X), assign = c(0L, attr(X, "assign")),
              contrasts = attr(X, "contrasts")),
    kind = kind, tol = tol)
  result <- structure(X1[, -1L, drop = FALSE], assign = attr(X1, "assign")[-1L],
                      contrasts = attr(X1, "contrasts"))
  if (!is.null(dropped <- attr(X1, "col.dropped"))) {
    attr(result, "msgRankdrop") <- attr(X1, "msgRankdrop")
    attr(result, "col.dropped") <- dropped - 1L
  }
  result
}
checkScaleX <- function(X,  kind="warning", tol=1e3) {
  kinds <- eval(formals(lmerControl)[["check.scaleX"]])
  if (!kind %in% kinds) stop(gettextf("unknown check-scale option: %s",kind))
  if (is.null(kind) || kind == "ignore") return(X)

  cont.cols <- apply(X,2,function(z) !all(z %in% c(0,1)))
  col.sd <- apply(X[,cont.cols, drop=FALSE], 2L, sd)
  sdcomp <- outer(col.sd,col.sd,"/")
  logcomp <- abs(log(sdcomp[lower.tri(sdcomp)]))
  logsd <- abs(log(col.sd))
  if (any(c(logcomp,logsd) > log(tol))) {
    wmsg <- "Some predictor variables are on very different scales:"
    if (kind %in% c("warning","stop")) {
        msg2 <- "\nYou may also use (g)lmerControl(autoscale = TRUE) to improve numerical stability."
        wmsg <- paste(wmsg, "consider rescaling.", msg2)
        switch(kind,
               "warning" = warning(wmsg, call.=FALSE),
               "stop" = stop(wmsg, call.=FALSE))
    } else {
        wmsg <- paste(wmsg, "auto-rescaled (results NOT adjusted)")
        X[,cont.cols] <- sweep(X[,cont.cols,drop=FALSE],2,col.sd,"/")
        attr(X,"scaled:scale") <- setNames(col.sd,colnames(X)[cont.cols])
        if (kind == "warn+rescale") warning(wmsg, call.=FALSE)
    }
  } else
      wmsg <- character()
  structure(X, msgScaleX = wmsg)
}

if (getRversion() < "4.0.0") {
    deparse1 <- function (expr, collapse = " ", width.cutoff = 500L, ...) {
        paste(deparse(expr, width.cutoff, ...), collapse = collapse)
    }
}


barnames <- function (bars) 
  vapply(bars, function(x) deparse1(bar_of(x)[[3]]), "")

mkBlist <- function(x,frloc, drop.unused.levels=TRUE,
                    reorder.vars=FALSE, sparse = NULL)
{
  written <- x
  x <- bar_of(x)
  frloc <- factorize(x,frloc)
  # the frame has a grouping factor that is computed, as interaction(a, b), as a
  # column of that name
  variables <- attr(attr(frloc, "terms"), "variables")
  ff0 <- sub_frame_columns(x[[3]], as.list(variables)[-1L], column_names(variables))
  frloc <- factorize(call("~", ff0), frloc)
  ff0 <- replaceTerm(ff0, quote(`:`), quote(`%i%`))
  ff <- try(eval(substitute(makeFac(fac),
                            list(fac = ff0)),
                 frloc), silent = TRUE)
  if (inherits(ff, "try-error")) {
    stop("couldn't evaluate grouping factor ",
         deparse1(x[[3]])," within model frame:",
         "error =",
         c(ff),
         " Try adding grouping factor to data ",
         "frame explicitly if possible",call.=FALSE)
  }
  if (all(is.na(ff)))
    stop("Invalid grouping factor specification, ",
         deparse1(x[[3]]),call.=FALSE)
  if (drop.unused.levels) ff <- factor(ff, exclude=NA)
  nl <- length(levels(ff))
  has.sparse.contrasts <- function(x) {
    cc <- attr(x, "contrasts")
    !is.null(cc) && inherits(cc, "sparseMatrix")
  }
  any.sparse.contrasts <- any(vapply(frloc, has.sparse.contrasts, FUN.VALUE = logical(1)))
  mMatrix <- if (!isTRUE(sparse) && !any.sparse.contrasts) model.matrix else Matrix::sparse.model.matrix
  mm <- mMatrix(eval(substitute( ~ foo, list(foo = x[[2]]))), frloc)
  if (ncol(mm) == 0L) refuse_empty_term(written)
  if (reorder.vars) {
    mm <- mm[colSort(colnames(mm)),]
  }
  sm <- fac2sparse(ff, to = "d",
                   drop.unused.levels = drop.unused.levels)
  sm <- KhatriRao(sm, t(mm))
  dimnames(sm) <- list(
      rep(levels(ff),each=ncol(mm)),
      rownames(mm))
  list(ff = ff, sm = sm, nl = nl, cnms = colnames(mm), numeric = numeric_columns(mm, x[[2]]))
}

# Which columns of 'mm', the model matrix of ~ expr, hold a number of the data,
# alone or in an interaction. The others are the intercept and the coding of
# factors, which logical and character variables are here too.
numeric_columns <- function(mm, expr) {
  tt <- terms(eval(substitute(~ foo, list(foo = expr))))
  used <- attr(tt, "factors") > 0L
  if (length(used) == 0L) return(logical(ncol(mm)))
  is_number <- column_names(attr(tt, "variables")) %not_in% names(attr(mm, "contrasts"))
  # the intercept belongs to term 0
  c(FALSE, colSums(used[is_number, , drop = FALSE]) > 0)[attr(mm, "assign") + 1L]
}

`%i%` <- function(f1, f2, fix.order = TRUE) {
  if (!is.factor(f1) || !is.factor(f2)) stop("both inputs must be factors")
  f12 <- paste(f1, f2, sep = ":")
  u <- which(!duplicated(f12))
  if (!fix.order) return(factor(f12, levels = f12[u]))
  levs_rank <- length(levels(f2))*as.numeric(f1[u])+as.numeric(f2[u])
  return(factor(f12, levels = (f12[u])[order(levs_rank)]))
}

replaceTerm <- function(term,target,repl) {
  if (identical(term,target)) return(repl)
  if (!inForm(term,target)) return(term)
  if (length(term) == 2) {
    return(substitute(OP(x),list(OP=replaceTerm(term[[1]],target,repl),
                                 x=replaceTerm(term[[2]],target,repl))))
  }
  return(substitute(OP(x,y),list(OP=replaceTerm(term[[1]],target,repl),
                                 x=replaceTerm(term[[2]],target,repl),
                                 y=replaceTerm(term[[3]],target,repl))))
}

doCheck <- function (x) 
{
  is.character(x) && !any(x == "ignore")
}

# Whether a call's arguments are terms of a formula, in which a bar makes a
# group term: a formula operator, bart(), which is read for its terms, or diag()
# of a bar.
# Inside any other function's arguments, as in I(u | v), a bar is R's "or".
holds_terms <- function(term)
  is.call(term) && is.symbol(term[[1L]]) &&
    (as.character(term[[1L]]) %in% c("~", "+", "-", "*", ":", "/", "^", "%in%", "(", "|", "||", "bart") ||
       is_diag_term(term))

# Whether a call is a term of its own, as x[i], m[, 1] or ifelse(a, b, c), whose
# arguments are no terms of the formula: one that is no formula operator. One
# that holds a bart() is only in a fit saved by 0.0-13, which read it wherever
# it stood, and is read so still.
is_one_term <- function(term)
  is.call(term) && !holds_terms(term) && "bart" %not_in% called_names(term)

without_parens <- function(term) {
  while (is.call(term) && identical(term[[1L]], quote(`(`))) term <- term[[2L]]
  term
}

# A call of one of lme4's covariance functions around a bar, with or without a
# package in front, as a list of the function's 'name', the 'bar' and the 'rest'
# of its arguments; NULL for anything else. A call of one of these names without
# a bar is R's or the user's own.
covariance_call <- function(term) {
  if (!is.call(term)) return(NULL)
  head <- term[[1L]]
  if (is.call(head) && length(head) == 3L && as.character(head[[1L]]) %in% c("::", ":::")) head <- head[[3L]]
  name <- as.character(head)
  if (!is.symbol(head) || name %not_in% c("diag", "us", "cs", "ar1")) return(NULL)
  arguments <- lapply(as.list(term)[-1L], without_parens)
  bar <- which(vapply(arguments, isBar, NA))
  if (length(bar) == 0L) return(NULL)
  list(name = name, bar = arguments[[bar[1L]]], rest = as.list(term)[-1L][-bar[1L]])
}

# Whether a term is diag() of a bar, the one covariance function that
# read_group_terms() leaves in a formula.
is_diag_term <- function(term)
  is.call(term) && length(term) == 2L && identical(term[[1L]], quote(diag)) && isBar(term[[2L]])

# The bar of a group term.
bar_of <- function(term) if (is_diag_term(term)) term[[2L]] else term

# The call of a covariance function that an I() is written around, which has no
# effect there; any other term as it is.
out_of_I <- function(term) {
  if (!is.call(term) || !identical(term[[1L]], quote(I)) || length(term) != 2L) return(term)
  inner <- without_parens(term[[2L]])
  if (is.null(covariance_call(inner))) term else inner
}

# A formula with its group terms in the forms the readers below know: a bar, for
# us(x | g) and (x | g); a double bar; and diag(x | g). I() around a covariance
# function has no effect, and a double bar inside one is a double bar alone, as
# lme4 has both. What stan4bart has no model for stops.
read_group_terms <- function(formula)
{
  read <- function(term) {
    if (!is.call(term)) return(term)
    term <- out_of_I(term)
    covariance <- covariance_call(term)
    if (!is.null(covariance)) return(read_covariance(covariance, term))
    if (holds_terms(term))
      for (i in seq_along(term)[-1L]) if (is.call(term[[i]])) term[[i]] <- read(term[[i]])
    term
  }
  read_covariance <- function(covariance, term) {
    written <- paste0("'", deparse1(term), "'")
    if (covariance$name %in% c("cs", "ar1"))
      stop("stan4bart has no counterpart of lme4's ", covariance$name, "(), as in ", written,
           "; it reads (x | g), (x || g), us(x | g) and diag(x | g)", call. = FALSE)
    rest <- covariance$rest
    if (covariance$name == "diag" && identical(names(rest), "hom")) {
      if (isTRUE(rest$hom))
        stop("stan4bart has no counterpart of 'hom = TRUE', one variance for all columns, as in ", written,
             "; diag(x | g) gives each column its own", call. = FALSE)
      if (isFALSE(rest$hom)) rest <- list()
    }
    if (length(rest) > 0L)
      stop(covariance$name, "() takes one group term, as in ", covariance$name, "(x | g), and no other argument",
           if (covariance$name == "diag") " than hom = FALSE", "; the formula has ", written, call. = FALSE)
    if (covariance$name == "us" || identical(covariance$bar[[1L]], quote(`||`))) call("(", covariance$bar)
    else call("diag", covariance$bar)
  }
  formula[[length(formula)]] <- read(formula[[length(formula)]])
  formula
}

# Stops on a fit saved by 0.0-13 whose formula has one of lme4's covariance
# functions, which that version read as (x | g) whatever the function's name.
refuse_old_covariance_terms <- function(formula) {
  if (!identical(read_group_terms(formula), formula) || any(vapply(findbars(formula), is_diag_term, NA)))
    stop("this fit has one of lme4's covariance functions in its formula, which the version of stan4bart that made it ",
         "read as (x | g); fit the model again", call. = FALSE)
}

# Stops on a group term without a column. No draw of it could be made.
refuse_empty_term <- function(term)
  stop("group term '", if (is_diag_term(term)) deparse1(term) else paste0("(", deparse1(term), ")"),
       "' has no predictor; write (1 | ", deparse1(bar_of(term)[[3L]]), ") for an intercept in each group", call. = FALSE)

nobars_ <- function (term) 
{
  if (!anyBars(term) || !holds_terms(term)) return(term)
  if (isBar(term)) return(NULL)
  if (isAnyArgBar(term)) return(NULL)
  if (length(term) == 2) {
      nb <- nobars_(term[[2]])
      if(is.null(nb)) return(NULL)
      term[[2]] <- nb
      return(term)
  }
  nb2 <- nobars_(term[[2]])
  nb3 <- nobars_(term[[3]])
  if (is.null(nb2)) return(nb3)
  if (is.null(nb3)) return(nb2)
  term[[2]] <- nb2
  term[[3]] <- nb3
  term
}


nobars <- function (term) 
{
  e <- environment(term)
  nb <- nobars_(term)
  if (inherits(term,"formula") && length(term)==3 && is.symbol(nb)) {
    nb <- reformulate("1", response=deparse(nb))
  }
  if (is.null(nb)) {
    nb <- if (inherits(term,"formula")) ~1 else 1
  }
  environment(nb) <- e
  nb
}

anyBars <- function (term) 
{
  any(c("|", "||") %in% all.names(term))
}

isBar <- function(term)
{
  if (is.call(term)) {
    if ((term[[1]] == as.name("|")) || (term[[1]] == as.name("||"))) {
      return(TRUE)
    }
  }
  FALSE
}

nobart_ <- function(term) 
{
  if (is_function_code(term) || is_one_term(term)) return(term)
  if (length(term) == 1L) return(term)
  
  if (length(term) == 2L) {
    if (term[[1]] == as.name("bart")) return(NULL)
    nb <- nobart_(term[[2]])
    if (is.null(nb)) return(NULL)
    term[[2]] <- nb
    return(term)
  }
  
  nb2 <- nobart_(term[[2]])
  nb3 <- nobart_(term[[3]])
  # what is subtracted after a bart() part stays subtracted without it
  if (is.null(nb2))
    return(if (!is.null(nb3) && term[[1L]] == as.name("-")) call("-", nb3) else nb3)
  if (is.null(nb3)) return(nb2)
  
  term[[2]] <- nb2
  term[[3]] <- nb3
  term
}

nobart <- function(term)
{
  nb <- nobart_(term)
  if (inherits(term, "formula") && length(term) == 3 && is.symbol(nb)) {
    nb <- reformulate("1", response = deparse(nb))
  }
  if (is.null(nb)) {
    nb <- if (inherits(term, "formula")) 
      ~1
    else 1
  }
  nb
}

allbart_ <- function(term, inbart)
{
  if (is_function_code(term) || is_one_term(term)) return(if (inbart) term)
  if (length(term) == 1L)
    return(if (inbart) term)
  
  if (length(term) == 2L) {
    if (term[[1]] == as.name("bart")) return(allbart_(term[[2L]], TRUE))
    ab <- allbart_(term[[2]], inbart)
    if (is.null(ab)) return(NULL)
    term[[2L]] <- ab
    return(term)
  }
  
  # should be a + b, or some other binary operator
  ab2 <- allbart_(term[[2L]], inbart)
  ab3 <- allbart_(term[[3L]], inbart)
  if (is.null(ab2)) return(ab3)
  if (is.null(ab3)) return(ab2)
  
  term[[2L]] <- ab2
  term[[3L]] <- ab3
  term
}

allbart <- function(term)
{
  ab <- allbart_(term, FALSE)
  if (inherits(term, "formula") && length(term) == 3 && is.symbol(ab)) {
    ab <- reformulate("1", response = deparse(ab))
  }
  if (is.null(ab)) {
    ab <- if (inherits(term, "formula")) 
      ~1
    else 1
  }
  ab
}

`RHSForm<-` <- function (formula, value) 
{
    formula[[length(formula)]] <- value
    formula
}

reOnly <- function (f, response = FALSE) 
{
  found_bars <- findbars(f)
  if (is.null(found_bars)) return(~0)
  
  # the text is parsed again, so statements in braces stay on their own lines
  reformulate(paste0("(", vapply(findbars(f), deparse1, "", collapse = "\n"), ")"),
      response = if (response && length(f) == 3L)
      f[[2]])
}

mkVarCorr <- function (sc, cnms, nc, theta, nms) 
{
  ncseq <- seq_along(nc)
  thl <- split(theta, rep.int(ncseq, (nc * (nc + 1))/2))
  if(!all(nms == names(cnms)))
      warning("nms != names(cnms)  -- whereas lme4-authors thought they were --\n",
              "Please report!", immediate. = TRUE)
  ans <- lapply(ncseq, function(i)
          {
              Li <- diag(nrow = nc[i])
              Li[lower.tri(Li, diag = TRUE)] <- thl[[i]]
              rownames(Li) <- cnms[[i]]
              val <- tcrossprod(sc * Li)
              stddev <- sqrt(diag(val))
              corr <- t(val / stddev)/stddev
              diag(corr) <- 1
              structure(val, stddev = stddev, correlation = corr)
          })
  if(is.character(nms)) {
    if (anyDuplicated(nms))
        nms <- make.names(nms, unique = TRUE)
    names(ans) <- nms
  }
  structure(ans, sc = sc)
    
}

wmsg <- function (n, cmp.val, allow.n, msg1 = "", msg2 = "", msg3 = "") 
{
  if (allow.n) {
    unident <- n < cmp.val
    cmp <- "<"
    rstr <- ""
  }
  else {
    unident <- n <= cmp.val
    cmp <- "<="
    rstr <- " and the residual variance (or scale parameter)"
  }
  wstr <- sprintf("%s (=%d) %s %s (=%d)%s; the random-effects parameters%s are probably unidentifiable", 
      msg1, n, cmp, msg2, cmp.val, msg3, rstr)
  list(unident = unident, wstr = wstr)
}

.makeCC <- function (action, tol, relTol, ...) 
{
    stopifnot(is.character(action), length(action) == 1)
    if (!is.numeric(tol)) 
        stop("must have a numeric 'tol' component")
    if (length(tol) != 1 || tol < 0) 
        stop("'tol' must be number >= 0")
    mis.rt <- missing(relTol)
    if (!mis.rt && !is.null(relTol)) 
        stopifnot(is.numeric(relTol), length(relTol) == 1, relTol >= 
            0)
    c(list(action = action, tol = tol), if (!mis.rt) list(relTol = relTol), 
        list(...))
}

getSingTol <- function() {
  getOption("lme4.singular.tolerance", 1e-4)
}

isSingular <- function (x, tol = getSingTol()) 
{
    lwr <- getME(x, "lower")
    theta <- getME(x, "theta")
    any(theta[lwr == 0] < tol)
}

.get.checkingOpts <- function (nms) 
  nms[grepl("^check\\.(?!conv|rankX|scaleX)", nms, perl = TRUE)]

chk.cconv <- function (copt, callingFn) 
{
    cnm <- deparse(substitute(copt))
    if (is.character(copt)) {
        def <- eval(formals(callingFn)[[cnm]])
        def$action <- copt
        assign(cnm, def, envir = sys.frame(sys.parent()))
    }
    else chk.convOpt(copt)
}

namedList <- function (...) 
{
    L <- list(...)
    snm <- sapply(substitute(list(...)), deparse)[-1]
    if (is.null(nm <- names(L))) 
        nm <- snm
    if (any(nonames <- nm == "")) 
        nm[nonames] <- snm[nonames]
    setNames(L, nm)
}

colSort <- function (x) 
{
    termlev <- vapply(strsplit(x, ":"), length, integer(1))
    iterms <- split(x, termlev)
    iterms <- sapply(iterms, sort, simplify = FALSE)
    ilab <- "(Intercept)"
    if (ilab %in% iterms[[1]]) {
        iterms[[1]] <- c(ilab, setdiff(iterms[[1]], ilab))
    }
    unlist(iterms)
}

isAnyArgBar <- function (term) 
{
    if ((term[[1]] != as.name("~")) && (term[[1]] != as.name("("))) {
        for (i in seq_along(term)) {
            if (isBar(term[[i]])) 
                return(TRUE)
        }
    }
    FALSE
}

chk.convOpt <- function (opt) 
{
    cnm <- deparse(nm <- substitute(opt))[[1]]
    if (!is.list(opt)) 
        stop("check.conv* option ", cnm, " must be a list")
    if (!is.character(opt$action)) 
        stop("check.conv* option ", cnm, " has no 'action' string")
    if (!is.numeric(tol <- opt$tol)) 
        stop("check.conv* option ", cnm, " must have a numeric 'tol' component")
    if (length(tol) != 1 || tol < 0) 
        stop("check.conv* option ", cnm, "$tol must be number >= 0")
    if (!is.null(relTol <- opt$relTol)) 
        stopifnot(is.numeric(relTol), length(relTol) == 1, relTol >= 
            0)
    invisible()
}

getME <- function (object, name, ...) 
UseMethod("getME")

levelfun <- function (x, nl.n, sample_new_levels, factors) 
{
  old_levels <- dimnames(x)[["group"]]
  if (!all(nl.n %in% old_levels)) {
    nl.n.comb <- union(old_levels, nl.n)
    d <- dim(x)
    dn <- dimnames(x)
    dnn <- names(dn)
    # newx: num_predictors x num_levels x num_samples x num_chains
    newx <- array(0, c(d[1L], length(nl.n.comb), d[3L:4L]),
                  dimnames = list(dn[[1L]], nl.n.comb, dn[[3L]], dn[[4L]]))
    newx[,old_levels,,] <- x
    
    if (sample_new_levels) {
      new_levels <- nl.n.comb[!(nl.n.comb %in% old_levels)]
      n_predictors <- d[1L]
      n_groups  <- length(new_levels)
      n_samples <- d[3L]
      n_chains  <- d[4L]
      # each draw's lower factor, n_predictors x n_predictors; matrix()
      # keeps that shape for one predictor. crossprod() below transposes, so
      # the blocks are stored transposed, and a new level's effects are L u.
      L <- array(factors, c(n_predictors, n_predictors, n_samples * n_chains))
      L <- bdiag(lapply(seq_len(n_samples * n_chains),
                         function(i) t(matrix(L[,,i], n_predictors, n_predictors))))

      # L: block diagonal where each block is a sample of the covariance
      #    factor for the random effects at that level
      #    (p x p) x (n_samp x n_chain)
      u <- matrix(rnorm(n_predictors * n_groups * n_samples * n_chains),
                  n_predictors * n_samples * n_chains,
                  n_groups)

      # crossprod(L, u) == t(L) %*% u: (n_predictors x n_samp x n_chain) x n_groups
      newx[,new_levels,,] <- aperm(array(as.vector(Matrix::crossprod(L, u)), c(n_predictors, n_samples, n_chains, n_groups)), c(1L, 4L, 2L, 3L))
    }
    x <- newx
    names(dimnames(x)) <- dnn
    old_levels <- dimnames(x)[["group"]]
  }
  # the new design's columns take the levels in the order of 'nl.n', which
  # can interleave levels the fit never held with those it did: matched by
  # name, not position
  if (!identical(old_levels, nl.n))
    x <- x[, nl.n, , , drop = FALSE]
  x
}

# can't use lme4 version, as we need to use stan4bartFit terms and model.frame
get.orig.levs <- function (object, FUN = levels, newdata = NULL, sparse = FALSE, ...) 
{
  terms <- terms(object, ...)
  frame <- model.frame(object, ...)
  
  isFac <- vapply(frame, is.factor, FUN.VALUE = TRUE)
  isFac[attr(terms, "response")] <- FALSE
  frame <- frame[isFac]
  hasSparse <- any(grepl("sparse", names(formals(FUN))))
  orig_levs <- if (any(isFac) && hasSparse) lapply(frame, FUN, sparse = sparse) else if(any(isFac) && !hasSparse) lapply(frame, FUN)
  
  if (!is.null(newdata)) {      
    for (n in names(frame)) {
      orig_levs[[n]] <- c(orig_levs[[n]],
                          setdiff(unique(as.character(newdata[[n]])), c(orig_levs[[n]], NA)))
    }
    
  }
  if (!is.null(orig_levs)) attr(orig_levs, "isFac") <- isFac
  orig_levs
}

# The formula a fit's parts are read from: its own with dbarts::bart() as
# bart() and the group terms as read_group_terms() has them. A fit without one
# beside its formula has it as its formula.
read_formula <- function(x) if (is.null(x$formula_read)) x$formula else x$formula_read

# The formula, or with a 'type' that part of the one read.
formula.stan4bartFit <- function(x, type = c("all", "fixed", "random", "bart"), ...)
{
  type <- match.arg(type)

  if (is.null(formula <- x$formula)) {
    if (!grepl("stan4bart$", deparse(x$call[[1]]))) 
      stop("can't find formula stored in model frame or call")
    form <- as.formula(formula(x$call))
  }
  if (type != "all") formula <- read_formula(x)
  
  if (type == "fixed") {
    RHSForm(formula) <- nobart(nobars(RHSForm(formula)))
  } else if (type == "random") {
    formula <- reOnly(formula, response = TRUE)
  } else if (type == "bart") {
    RHSForm(formula) <- allbart(nobars(RHSForm(formula)))
  }
  
  formula
}

terms.stan4bartFit <- function(x, type = c("fixed", "random", "bart", "all"), ...)
{
  type <- match.arg(type)
  
  terms <- attr(x$frame, "terms")
  if (type == "all")
    return(terms)
  
  part_formula <- formula(x, type = type)
  if (type == "random")
    part_formula <- subbars(part_formula)

  part_terms(terms.formula(part_formula, data = x$frame),
             part_variables(terms, type),
             attr(terms, paste0("predvars.", type)))
}

model.frame.stan4bartFit <- function(formula, type = c("all", "fixed", "random", "bart"), ...)
{
  type <- match.arg(type)
  
  frame <- formula$frame
  
  if (type == "fixed") {
    # can return a lot of useless junk
    frame <- frame[column_names(part_variables(terms(formula, "all"), "fixed"))]
  } else if (type == "random") {
    frame <- frame[column_names(part_variables(terms(formula, "all"), "random"))]
  } else if (type == "bart") {
    frame <- frame[attr(terms(formula, "all"), "varnames.bart")]
  }

  frame
}

# The fixed-effect design, on the rows that are fit, as lme4's gives its own.
# Without this, stats' default builds one from terms(), group and tree
# predictors with it.
model.matrix.stan4bartFit <- function(object, type = "fixed", ...)
{
  type <- match.arg(type, "fixed")
  object$X
}

make_glmerControl <- function(..., ignore_lhs = FALSE, ignore_x_scale = FALSE) {
  glmerControl(check.nlev.gtreq.5 = "ignore",
               check.nlev.gtr.1 = "stop",
               check.nobs.vs.rankZ = "ignore",
               check.nobs.vs.nlev = "ignore",
               check.nobs.vs.nRE = "ignore", 
               check.formula.LHS = if (ignore_lhs) "ignore" else "stop",
               check.scaleX = if (ignore_x_scale) "ignore" else "warning",
               ...)  
}



# The fixed-effect design. The BART component carries the overall level, and
# stan4bart centers every fixed-effect column, so a factor coded with all its
# levels (no intercept in the formula) would lose one rank to the centering.
# A formula without an intercept whose coding differs from the one it has with
# an intercept is built as if the intercept were there; the caller drops the
# intercept column as it always does. 'announce' sends the one-time message.
fixed_model_matrix <- function(formula, frame, contrasts = NULL, announce = FALSE)
{
  X <- model.matrix(formula, frame, contrasts)
  tt <- terms(formula, data = frame)
  # no intercept to add, or no columns to code (a fixed part of just 0)
  if (attr(tt, "intercept") == 1L || length(attr(tt, "term.labels")) == 0L)
    return(X)
  attr(tt, "intercept") <- 1L
  X1 <- model.matrix(tt, frame, contrasts)
  if (identical(colnames(X1)[-1L], colnames(X)))
    return(X)
  if (announce && !isTRUE(.message_env$level_in_bart)) {
    .message_env$level_in_bart <- TRUE
    message(sprintf(
      "the BART component carries the overall level, so '%s' is fit as '%s' (once per session)",
      paste(deparse(formula[[length(formula)]]), collapse = ""),
      paste(attr(tt, "term.labels"), collapse = " + ")))
  }
  X1
}
