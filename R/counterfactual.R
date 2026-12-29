# The counterfactual rows of a treatment fit are the fit's own at the other
# treatment, and hold what predict() gives for them. What reads the treatment, a
# term, an offset or the weights, is evaluated again with the treatment flipped,
# a term as the fit's terms have it for new rows, poly() and scale() with what
# they found in the training rows; what does not read it keeps the fit's values.
# Unlike new rows these are the training rows, so a value that the fit found for
# each of them outside its data is theirs here as well. A counterfactual row is
# one person at the other treatment and the others as they were, so a value that
# a row takes from the others' treatment, as mean(tr), is not worked out.

# The values of a treatment that are not 0 and 1 or a logical's, else NULL.
other_values <- function(z)
{
  values <- as.vector(unique(z[!is.na(z)]))
  if (length(values) >= 2L && !is.logical(values) && !(is.numeric(z) && all(values %in% c(0, 1)))) values
}

# 'z' with each of 'values' in place of the next, which for two is the other, a
# factor keeping its levels; with no 'values', a logical or 0 and 1 the other way
# about. More than two are of rows that the fit leaves out, or are refused.
flip_treatment <- function(z, values = NULL)
{
  if (is.null(values)) return(if (is.logical(z)) !z else if (is.numeric(z)) 1 - z else z)
  at <- match(as.vector(z), values)
  z[!is.na(at)] <- values[at[!is.na(at)] %% length(values) + 1L]
  z
}

# Stops unless the treatment holds two values.
refuse_treatment_values <- function(z, treatment)
{
  values <- unique(z[!is.na(z)])
  if (length(values) == 2L) return(invisible(NULL))
  name <- deparse1(as.name(treatment), backtick = TRUE)
  stop("the treatment must be a column of 'data' with two values, such as 0 and 1; '", treatment, "' holds ",
       if (length(values) == 1L) "one value in every row"
       else paste0(length(values), " values", if (length(values) == 3L)
                     paste0("; make it 0 and 1, as in as.numeric(", name, " == ",
                            if (is.numeric(z)) max(values)
                            else dQuote(utils::tail(levels(droplevels(factor(z))), 1L), FALSE), ")")),
       call. = FALSE)
}

# The name of the treatment given as an unevaluated symbol or an expression.
treatment_name <- function(expr, env)
{
  name <- if (is.symbol(expr)) as.character(expr) else tryCatch(eval(expr, env), error = function(e) NULL)
  if (!is.character(name) || length(name) != 1L || is.na(name))
    stop("'treatment' argument must be a character or symbol naming a column of 'data', ",
         "not an expression such as tr == 1 or factor(tr)", call. = FALSE)
  name
}

# Evaluates 'expr' and leaves R's generator as it was.
with_seed_kept <- function(expr)
{
  seed <- get0(".Random.seed", globalenv(), inherits = FALSE)
  on.exit(if (!is.null(seed)) assign(".Random.seed", seed, globalenv())
          else if (exists(".Random.seed", globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
  expr
}

# Where the fit's expressions are evaluated at both treatments: 'observed' and
# 'flipped', the variables of the data at each; 'env', where others are found;
# 'n', the count of the rows of these; and 'rows', the positions among them of
# the rows of the fit's frame, NULL where they are the frame's own. A na.action
# of the user's may have changed the values of the variables, or, where 'rows'
# is NULL, returned rows that are none of the data's: 'data' are those the fit
# was given, and 'n_given' the count of their rows.
treatment_scopes <- function(frame, treatment, data, env, rows, n, own_action)
{
  scope <- as.list(data)
  n_given <- n
  if (own_action) {
    variables <- as.list(attr(attr(frame, "terms"), "variables"))[-1L]
    held <- names(frame)[seq_along(variables)][vapply(variables, is.symbol, NA)]
    if (is.null(rows)) {
      scope <- as.list(frame)[held]
      n <- nrow(frame)
    } else for (name in held) {
      value <- if (name %in% names(scope)) scope[[name]] else get0(name, envir = env)
      scope[[name]] <- with_frame_values(value, frame[[name]], rows)
    }
  }
  if (treatment %not_in% names(scope) && !is.null(rows)) {
    z <- get0(treatment, envir = env)
    if (is.atomic(z) && length(z) == n) scope[[treatment]] <- z
  }
  flipped <- scope
  z <- scope[[treatment]]
  # the rows that are fit, which alone decide the values
  fit <- if (is.null(rows)) seq_len(n) else rows
  dropped <- attr(frame, "na.action.all")
  if (length(dropped) > 0L) fit <- fit[-dropped]
  values <- other_values(z[fit])
  if (!is.null(z)) flipped[[treatment]] <- flip_treatment(z, values)
  list(observed = scope, flipped = flipped, treatment = treatment, values = values, env = env, n = n, rows = rows,
       data = data, n_given = n_given)
}

# 'given', a variable on the rows of the data, with the values that the frame's
# rows, those at 'rows', have for it.
with_frame_values <- function(given, values, rows)
{
  if (identical(as.vector(take_rows(given, rows)), as.vector(values))) return(given)
  known <- !is.na(rows)
  at <- rows[known]
  if (is.factor(given)) {
    result <- as.character(given)
    result[at] <- as.character(values)[known]
    return(factor(result, union(levels(given), result[at]), ordered = is.ordered(given)))
  }
  if (is.factor(values)) values <- as.character(values)
  if (length(dim(given)) == 2L) given[at, ] <- values[known, ] else given[at] <- values[known]
  given
}

# Whether 'expr' reads the treatment: it names it, or it reads variables that it
# does not name, as get() does, and its value changes with it.
reads_treatment <- function(expr, scopes)
{
  if (!is.language(expr)) return(FALSE)
  if (scopes$treatment %in% dbarts_internal("expressionDataNames")(expr, withParts = TRUE)) return(TRUE)
  if (!is.call(expr) ||
      !dbarts_internal("readsByWays")(expr, dbarts_internal("variablesPlace")(scopes$observed, scopes$env)))
    return(FALSE)
  value <- function(scope)
    with_seed_kept(tryCatch(suppressWarnings(eval(expr, scope, scopes$env)), error = function(e) NULL))
  !identical(value(scopes$observed), value(scopes$flipped))
}

# Stops where the value of 'expr' in a row changes with the treatment of other
# rows, as mean(tr) does.
refuse_other_rows <- function(expr, what, scopes)
{
  z <- scopes$observed[[scopes$treatment]]
  arm <- as.integer(z %in% (scopes$values[2L] %ORifNULL% 1))
  arm[is.na(z)] <- NA
  value_at <- function(changed) {
    at <- which(changed != arm)
    scope <- scopes$observed
    scope[[scopes$treatment]][at] <- scopes$flipped[[scopes$treatment]][at]
    # one that has no value there stops with its own error
    tryCatch(suppressWarnings(eval(expr, scope, scopes$env)), error = function(e) NULL)
  }
  if (dbarts_internal("readsOtherRows")(arm, value_at))
    stop(what, " cannot be worked out at the other treatment: its value in a row depends on the treatment of ",
         "other rows, as mean(", scopes$treatment, ") does. For a center, use scale(", scopes$treatment,
         ", scale = FALSE) as a term by itself, or work the center out before the fit and write ",
         scopes$treatment, " - m", call. = FALSE)
}

# 'expr', called 'what', at the other treatment, on the rows of the fit's frame.
# 'recycle' is for an offset or weights, which may be one number for all rows, and
# 'values' has the variables at the treatment.
at_other_treatment <- function(expr, what, scopes, recycle = FALSE, values = scopes$flipped)
{
  if (is.null(scopes$rows)) {
    # rows that are none of the data's have no value of a variable, or of a
    # part of an object, that the na.action was not given
    parts <- offset_variables(list(expr), scopes$treatment, scopes$observed, scopes$env, scopes$n_given)
    known <- vapply(parts, function(x) is.symbol(x) && as.character(x) %in% names(scopes$observed), NA)
    if (!all(known) || any(setdiff(all.vars(expr), names(scopes$observed)) %in% names(scopes$data)))
      stop(what, " cannot be worked out at the other treatment: 'na.action' returned rows that cannot be ",
           "matched to those of the data", call. = FALSE)
  }
  value <- tryCatch(eval(expr, values, scopes$env), error = function(e)
    stop(what, " could not be worked out at the other treatment: ", conditionMessage(e), call. = FALSE))
  if (recycle) {
    value <- row_values(value)
    if (is.null(dim(value)) && length(value) == 1L) value <- rep_len(value, scopes$n)
  }
  if (NROW(value) != scopes$n)
    stop(what, " does not give one value for each row at the other treatment", call. = FALSE)
  if (is.null(scopes$rows) || identical(scopes$rows, seq_len(scopes$n))) value else take_rows(value, scopes$rows)
}

# The fit's frame with the treatment flipped and every term that reads it worked
# out again; offset() terms are left to offsets_at_other().
counterfactual_frame <- function(object, scopes, na.action)
{
  frame <- object$frame
  tt <- attr(frame, "terms")
  predvars <- as.list(attr(tt, "predvars"))[-1L]
  treatment <- scopes$treatment
  dropped <- attr(frame, "na.action.all")
  kept <- seq_len(nrow(frame)) %not_in% dropped
  # a counterfactual row with a missing term is reported as missing only where
  # such rows of the fit are, and the trees route a missing value only of a
  # predictor that had one in the training rows
  excludes <- identical(na.action, stats::na.exclude) || identical(na.action, "na.exclude")
  pads <- excludes || keeps_predictors(na.action) || inherits(dropped, "exclude")
  in_bart <- attr(tt, "varnames.bart")
  in_random <- attr(tt, "varnames.random")
  parametric <- c(attr(tt, "varnames.fixed"), in_random)
  read <- treatment %in% names(frame)
  if (!read && is.null(scopes$observed[[treatment]])) refuse_unused_treatment(treatment)
  if (read) {
    refuse_treatment_values(frame[[treatment]][kept], treatment)
    # by the frame's own values, which a na.action may have changed in kind
    frame[[treatment]] <- flip_treatment(frame[[treatment]], other_values(frame[[treatment]][kept]))
  }
  for (i in seq_along(predvars)) {
    expr <- predvars[[i]]
    label <- names(frame)[i]
    if (i == attr(tt, "response") || label == treatment) next
    is_offset <- i %in% attr(tt, "offset")
    # one that the formula takes out, as '. - x' does, is in no part
    if (!is_offset && label %not_in% c(parametric, in_bart)) next
    what <- paste0("'", label, "'")
    # an offset is worked out by itself, and only says here that one reads it
    if (!is.call(expr) || is_offset && read || !reads_treatment(expr, scopes)) next
    if (!read) {
      z <- scopes$observed[[treatment]]
      refuse_treatment_values(z[if (is.null(scopes$rows)) kept else scopes$rows[kept]], treatment)
    }
    read <- TRUE
    if (is_offset) next
    refuse_other_rows(expr, what, scopes)
    seed <- .GlobalEnv$.Random.seed
    is_random <- FALSE
    value <- with_seed_kept({
      value <- at_other_treatment(expr, what, scopes)
      is_random <- !identical(seed, .GlobalEnv$.Random.seed)
      value
    })
    fitted <- frame[[label]]
    # random numbers are the fit's at neither treatment, and are the same at both here
    observed <- if (is_random) with_seed_kept(at_other_treatment(expr, what, scopes, values = scopes$observed))
                else fitted
    if (isTRUE(all.equal(value, observed, tolerance = 1e-12, check.attributes = FALSE)))
      dbarts_internal("refuseSameAtBoth")(expr, label, treatment, take_rows(fitted, which(kept)))
    lacks <- !stats::complete.cases(value)
    lacked <- !stats::complete.cases(fitted)
    if (any(kept & lacks & !lacked) &&
        !((label %not_in% parametric || pads) && (label %not_in% in_bart || excludes || any(lacked[kept]))))
      stop(what, " is missing at the other treatment in ", rows_named(frame, kept & lacks & !lacked),
           "; fill the missing values in the data, or use na.action = na.exclude, which reports the prediction ",
           "of such a row as missing", call. = FALSE)
    if ((is.factor(value) || is.character(value)) && label %not_in% in_random) {
      unseen <- setdiff(as.character(value)[kept & !is.na(value)], as.character(fitted)[kept])
      if (length(unseen) > 0L)
        stop(what, " cannot be worked out at the other treatment: it has values there that no row of the fit has, ",
             paste0("'", unseen[seq_len(min(3L, length(unseen)))], "'", collapse = ", "),
             if (length(unseen) > 3L) ", ...", call. = FALSE)
    }
    frame[[label]] <- value
  }
  if (!read) refuse_unused_treatment(treatment)
  frame
}

refuse_unused_treatment <- function(treatment)
  stop("treatment must be the name of a column in data that the model formula uses: '",
       treatment, "' is not a variable of the formula", call. = FALSE)

# "row 3" or "rows 2, 5", naming up to five of the frame's rows, 'which' a logical.
rows_named <- function(frame, which)
{
  names <- row.names(frame)[which]
  paste0(if (length(names) > 1L) "rows " else "row ", paste0(utils::head(names, 5L), collapse = ", "),
         if (length(names) > 5L) paste0(" and ", length(names) - 5L, " more"))
}

# The weights of the counterfactual rows: the fit's, worked out again where they
# are written with the treatment. Predictive draws alone read them, so where they
# cannot be worked out, or are missing, this is the error that says why, for
# extract() to stop with. Weights are read as written, with the others' treatment
# changed as well: a sum that normalizes them is no part of a row's effect.
counterfactual_weights <- function(object, scopes, is_bernoulli)
{
  weights <- object$frame[["(weights)"]]
  expr <- object$call$weights
  if (!is.language(expr) || is_dots_reference(expr)) return(weights)
  what <- paste0("the weights (", deparse1(expr), ")")
  tryCatch({
    if (!reads_treatment(expr, scopes)) return(weights)
    value <- with_seed_kept(at_other_treatment(expr, what, scopes, recycle = TRUE))
    what <- paste(what, "at the other treatment")
    if (is.logical(value) && all(is.na(value))) value <- as.double(value)
    refuse_weights_form(value, nrow(object$frame), what, "row")
    lacks <- is.na(value) & seq_along(value) %not_in% attr(object$frame, "na.action.all")
    if (any(lacks))
      stop(what, " are missing in ", rows_named(object$frame, lacks), "; fill them in the data", call. = FALSE)
    refuse_weight_values(value, is_bernoulli, what)
    as.double(value)
  }, error = identity)
}

# The offsets 'exprs' that read the treatment (treatment_offsets), at the other
# one: numbers, one for each row.
offsets_at_other <- function(exprs, scopes)
  lapply(exprs, function(expr) {
    what <- paste("the offset", deparse1(expr))
    refuse_other_rows(expr, what, scopes)
    value <- with_seed_kept(at_other_treatment(expr, what, scopes, recycle = TRUE))
    if (!is.numeric(value) && !is.logical(value) || !is.null(dim(value)))
      stop(what, " is not a number for each row at the other treatment", call. = FALSE)
    as.double(value)
  })

# The offset of the counterfactual rows: the fit's own, but for the parts in
# 'flipped' (offsets_at_other), named by their columns in the fit's frame.
# list(terms, argument), each NULL where the fit has none.
counterfactual_offset <- function(object, flipped)
{
  frame <- object$frame
  value <- function(name) flipped[[name]] %ORifNULL% as.double(row_values(frame[[name]]))
  positions <- attr(attr(frame, "terms"), "offset")
  list(terms = if (length(positions) > 0L) Reduce(`+`, lapply(names(frame)[positions], value)),
       argument = if (!is.null(object$offset_expr)) value("(offset)"))
}
