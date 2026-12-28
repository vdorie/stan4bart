# The counterfactual rows of a treatment fit are the fit's own at the other
# treatment, and hold what predict() gives for them. What reads the treatment, a
# term, an offset or the weights, is evaluated again with the treatment flipped,
# a term as the fit's terms have it for new rows, poly() and scale() with what
# they found in the training rows; what does not read it keeps the fit's values.
# Unlike new rows these are the training rows, so a value that the fit found for
# each of them outside its data is theirs here as well.

flip_treatment <- function(z) if (is.logical(z)) !z else 1 - z

# Stops unless the treatment holds 0 and 1 or a logical's two values.
refuse_treatment_values <- function(z, treatment)
{
  values <- if (is.numeric(z) || is.logical(z)) unique(z[!is.na(z)])
  if (length(values) == 2L && all(values %in% c(0, 1))) return(invisible(NULL))
  stop("the treatment must be a column that holds 0 and 1, or TRUE and FALSE, and both of them; '", treatment, "' ",
       if (is.factor(z)) "is a factor"
       else if (is.character(z)) "holds text"
       else if (length(values) == 1L) paste("is", values, "in every row")
       else "holds other values", call. = FALSE)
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
# was given, 'given' the treatment as they have it, and 'n_given' the count of
# their rows.
treatment_scopes <- function(frame, treatment, data, env, rows, n, own_action)
{
  scope <- as.list(data)
  n_given <- n
  given <- if (treatment %in% names(scope)) scope[[treatment]] else get0(treatment, envir = env)
  if (!is.atomic(given) || length(given) != n) given <- NULL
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
  if (treatment %not_in% names(scope) && !is.null(rows)) scope[[treatment]] <- given
  flipped <- scope
  z <- scope[[treatment]]
  if (is.numeric(z) || is.logical(z)) flipped[[treatment]] <- flip_treatment(z)
  list(observed = scope, flipped = flipped, treatment = treatment, env = env, n = n, rows = rows,
       data = data, given = given, n_given = n_given)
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

# Whether 'expr' reads the treatment: it names it, or its value changes with it,
# as one that finds it through get() does.
reads_treatment <- function(expr, scopes)
{
  if (!is.language(expr)) return(FALSE)
  if (scopes$treatment %in% all.vars(expr)) return(TRUE)
  if (!is.call(expr)) return(FALSE)
  value <- function(scope)
    with_seed_kept(tryCatch(suppressWarnings(eval(expr, scope, scopes$env)), error = function(e) NULL))
  !identical(value(scopes$observed), value(scopes$flipped))
}

# Copies of the objects among 'names' that hold the treatment's values outside
# the data, with the treatment flipped in them: a list or a matrix with a column
# of its name, as d in d$tr, and a function that finds it, itself or through
# another, where it was defined. 'inside' is for the names in a function's code,
# where the treatment itself is found outside. Functions of packages find none.
flipped_outside <- function(names, scopes, env = scopes$env, inside = FALSE, seen = character())
{
  holds <- function(x)
    (is.numeric(x) || is.logical(x)) && identical(as.double(x), as.double(scopes$given))
  flip <- function(name) {
    value <- get0(name, envir = env)
    if (is.function(value)) {
      where <- environment(value)
      if (is.null(where) || isNamespace(topenv(where)) || name %in% seen) return(NULL)
      copies <- flipped_outside(setdiff(all.names(body(value)), names(formals(value))), scopes, where, TRUE,
                                c(seen, name))
      if (length(copies) == 0L) return(NULL)
      environment(value) <- list2env(copies, parent = where)
      return(value)
    }
    if (inside && name == scopes$treatment)
      return(if (holds(value)) flip_treatment(value))
    if (is.matrix(value) && scopes$treatment %in% colnames(value) && holds(value[, scopes$treatment])) {
      value[, scopes$treatment] <- flip_treatment(value[, scopes$treatment])
      return(value)
    }
    if (is.list(value) && scopes$treatment %in% names(value) && holds(value[[scopes$treatment]])) {
      value[[scopes$treatment]] <- flip_treatment(value[[scopes$treatment]])
      return(value)
    }
    NULL
  }
  names <- unique(names)
  Filter(Negate(is.null), sapply(names, flip, simplify = FALSE))
}

# Stops where 'expr', called 'what', reads the training rows' treatment from
# outside the data, where flipping the column does not reach it. 'held' is
# whether the expression has the training rows' own values (row_requirements);
# without them, as in tr * x - mean(d$tr * d$x), what it reads outside the data is
# a constant of the fit, for new rows as well.
refuse_treatment_outside <- function(expr, what, scopes, held)
{
  if (!is.call(expr) || !held) return(invisible(NULL))
  copies <- flipped_outside(setdiff(all.names(expr), names(scopes$observed)), scopes)
  if (length(copies) == 0L) return(invisible(NULL))
  value <- function(env)
    with_seed_kept(tryCatch(suppressWarnings(eval(expr, scopes$observed, env)), error = function(e) NULL))
  as_fitted <- value(scopes$env)
  for (name in names(copies)) {
    if (identical(value(list2env(copies[name], parent = scopes$env)), as_fitted)) next
    stop(what, " cannot be worked out at the other treatment: ",
         if (is.function(copies[[name]]))
           paste0("the function '", name, "' reads '", scopes$treatment, "' from outside the data; give it '",
                  scopes$treatment, "' as an argument")
         else paste0("'", scopes$treatment, "' is read from '", name, "' there, not from the data; write '",
                     scopes$treatment, "' by itself"), call. = FALSE)
  }
  invisible(NULL)
}

# 'expr', called 'what', at the other treatment, on the rows of the fit's frame.
# 'recycle' is for an offset or weights, which may be one number for all rows.
at_other_treatment <- function(expr, what, scopes, recycle = FALSE)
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
  value <- tryCatch(eval(expr, scopes$flipped, scopes$env), error = function(e)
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
# out again; offset() terms are left to flipped_offset().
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
    # the frame holds text as a factor
    refuse_treatment_values(if (is.character(scopes$given)) scopes$given else frame[[treatment]], treatment)
    frame[[treatment]] <- flip_treatment(frame[[treatment]])
  }
  for (i in seq_along(predvars)) {
    expr <- predvars[[i]]
    if (!is.call(expr) || i == attr(tt, "response")) next
    label <- names(frame)[i]
    is_offset <- i %in% attr(tt, "offset")
    # one that the formula takes out, as '. - x' does, is in no part
    if (!is_offset && label %not_in% c(parametric, in_bart)) next
    what <- paste0("'", label, "'")
    refuse_treatment_outside(expr, what, scopes, label %in% object$requirements$held)
    if (!reads_treatment(expr, scopes)) next
    if (!read) {
      z <- scopes$observed[[treatment]]
      refuse_treatment_values(if (is.null(scopes$rows)) z else z[scopes$rows], treatment)
    }
    read <- TRUE
    if (is_offset) next
    value <- with_seed_kept(at_other_treatment(expr, what, scopes))
    fitted <- frame[[label]]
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
# are written with the treatment.
counterfactual_weights <- function(object, scopes, is_bernoulli)
{
  weights <- object$frame[["(weights)"]]
  expr <- object$call$weights
  if (is_dots_reference(expr)) return(weights)
  what <- paste0("the weights (", deparse1(expr), ")")
  if (is.call(expr))
    refuse_treatment_outside(expr, what, scopes,
                             length(row_requirements(list(weights = expr), scopes$data, scopes$env)$held) > 0L)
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
}

# The offset of the counterfactual rows. The formula's offset() terms, and the
# offset argument where it is an expression, are read again whether or not they
# name the treatment in so many words; an offset given as a vector is the fit's.
# list(terms, argument), each NULL where the fit has none.
flipped_offset <- function(object, scopes)
{
  frame <- object$frame
  read <- function(expr) {
    what <- paste("the offset", paste(deparse(expr, width.cutoff = 500L), collapse = ""))
    value <- at_other_treatment(expr, what, scopes, recycle = TRUE)
    if (!is.numeric(value) && !is.logical(value) || !is.null(dim(value)))
      stop(what, " is not a number for each row at the other treatment", call. = FALSE)
    as.double(value)
  }
  tt <- attr(frame, "terms")
  positions <- attr(tt, "offset")
  variables <- as.list(attr(tt, "variables"))[-1L]
  argument <- object$offset_expr
  list(terms = if (length(positions) > 0L) Reduce(`+`, lapply(variables[positions], read)),
       argument = if (is.language(argument)) read(argument)
                  else if (!is.null(argument)) frame[["(offset)"]])
}

# The same where a na.action of the user's made the fit's rows: the fit's own
# values, those written with the treatment as computed at the other one from
# what the function returned ('flipped', by column).
returned_offset <- function(object, flipped)
{
  frame <- object$frame
  value <- function(name) flipped[[name]] %ORifNULL% as.double(row_values(frame[[name]]))
  positions <- attr(attr(frame, "terms"), "offset")
  list(terms = if (length(positions) > 0L) Reduce(`+`, lapply(names(frame)[positions], value)),
       argument = if (!is.null(object$offset_expr)) value("(offset)"))
}
