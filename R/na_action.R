# A na.action of the user's, one that is not R's or dbarts', which drop rows and
# change no value, is called once, on the frame of every variable, and the model is
# fitted to what it returns, as lm and dbarts do. Which it is, and which rows it
# returned, is dbarts' to say.
is_users_na_action <- function(na.action) !dbarts_internal("onlyDropsRows")(na.action)

call_users_na_action <- function(na.action, frame)
{
  taken <- dbarts_internal("callNaAction")(na.action, frame)
  taken$columns <- as.list(taken$frame)
  taken
}

take_rows <- function(x, rows)
  if (length(dim(x)) == 2L) x[rows, , drop = FALSE] else x[rows]

# The rows of a frame of 'n' that hold what the na.action returned, in the order
# returned: those that are not left out, as lm places them, or NULL where nothing
# tells which are.
held_at <- function(taken, n) if (!is.null(taken$left)) seq_len(n)[seq_len(n) %not_in% taken$left]

# 'frame', a model frame on the given rows, holding what the na.action returned
# (dbarts' callNaAction): its values and, with 'cut', only the rows it kept, those
# left out recorded in "na.action". Where nothing tells which are left out, the
# frame's columns and rows are the returned ones and nothing is recorded. The rows
# have the data's names, or where which they are is not known the returned ones;
# without 'cut' those would be mixed with the names of the rows left out, and the
# frame keeps its own.
# 'by_name' is for new rows, whose factors keep the fit's levels whatever levels
# the returned ones have.
with_taken_rows <- function(frame, taken, cut = TRUE, by_name = FALSE)
{
  attributes_of_frame <- attributes(frame)
  at <- held_at(taken, nrow(frame))
  if (is.null(at)) {
    columns <- intersect(names(frame), names(taken$columns))
    result <- taken$columns[columns]
    attributes(result) <- c(list(names = columns, row.names = row.names(taken$frame)),
                            attributes_of_frame[setdiff(names(attributes_of_frame),
                                                        c("names", "row.names"))])
    return(result)
  }
  if (!is.null(taken$at) && !identical(taken$at, at))
    row.names(frame)[at] <- row.names(frame)[taken$at]
  for (name in intersect(names(frame), names(taken$columns))) {
    value <- taken$columns[[name]]
    old <- frame[[name]]
    if (by_name && is.factor(old) && (is.factor(value) || is.character(value)) &&
        all(as.character(value) %in% c(levels(old), NA))) {
      frame[[name]][at] <- as.character(value)
    } else if (name %in% taken$recast) {
      frame[[name]] <- take_rows(value, match(seq_len(nrow(frame)), at))
    } else if (!identical(take_rows(old, at), value)) {
      if (length(dim(value)) == 2L) frame[[name]][at, ] <- value else frame[[name]][at] <- value
    }
  }
  if (!cut || length(taken$left) == 0L) return(frame)
  result <- frame[at, , drop = FALSE]
  if (is.null(taken$at)) row.names(result) <- row.names(taken$frame)
  attr(result, "terms") <- attr(frame, "terms")
  attr(result, "na.action") <- attr(taken$frame, "na.action")
  result
}

# A function of the user's may leave a predictor of bart() missing, which the
# trees route, and nothing else: the other parts need every value.
refuse_missing_values <- function(fixed, random)
{
  # both hold the response, the weights and the offset
  if (!all(stats::complete.cases(fixed)) ||
      (ncol(random) > 0L && !all(stats::complete.cases(random))))
    stop("'na.action' left missing values; only bart() predictors may be missing", call. = FALSE)
  invisible(NULL)
}

# An offset written with the treatment is needed at both treatments, which the
# function, giving one value a row, cannot say. As in bartCause, the function is
# given what such an offset reads in place of the offset, which is then computed
# from what it returns.

# The offsets of 'terms' and the offset argument 'argument' that read the
# treatment of 'scopes', as their expressions named by their columns in the model
# frame.
treatment_offsets <- function(terms, argument, scopes)
{
  variables <- as.list(attr(terms, "variables"))[-1L]
  offsets <- variables[attr(terms, "offset")]
  names(offsets) <- column_names(attr(terms, "variables"))[attr(terms, "offset")]
  offsets <- lapply(offsets, function(x) x[[2L]])
  if (is.language(argument)) offsets[["(offset)"]] <- argument
  Filter(function(expr) reads_treatment(expr, scopes), offsets)
}

# The parts of 'exprs' that hold a value for each of 'n' rows, the treatment
# aside: variables, and parts taken from an object, as d$x is.
offset_variables <- function(exprs, treatment, data, env, n)
{
  read <- function(expr) {
    if (identical(expr, as.name(treatment))) return(list())
    is_part <- is.call(expr) && is.symbol(expr[[1L]]) &&
      as.character(expr[[1L]]) %in% c("$", "@", "[[", "[") && treatment %not_in% all.vars(expr)
    if (is.symbol(expr) || is_part) {
      value <- tryCatch(eval(expr, data, env), error = function(e) NULL)
      return(if (is.atomic(value) && !is.null(value) && NROW(value) == n) list(expr))
    }
    if (!is.call(expr) || is_function_code(expr)) return(list())
    do.call(c, lapply(parts_of(expr)[-1L], read))
  }
  result <- unique(do.call(c, lapply(unname(exprs), read)))
  names(result) <- column_names(as.call(c(quote(list), result)))
  result
}

# The offsets at the treatment each returned row has and at the other one, each
# a list named by column; 'replaced' names those not wanted at the other one.
offsets_from_returned <- function(exprs, variables, treatment, columns, env, replaced = NULL)
{
  n <- NROW(columns[[1L]])
  observed <- columns[[treatment]]
  refuse_treatment_values(observed, treatment)
  values <- other_values(observed)
  scopes <- list(observed = columns, flipped = replace(columns, treatment, list(flip_treatment(observed, values))),
                 treatment = treatment, values = values, env = env, n = n)
  if (length(variables) > 0L)
    exprs[] <- lapply(exprs, sub_frame_columns, variables, names(variables))
  evaluate <- function(label, scope) {
    value <- row_values(eval(exprs[[label]], scope, env))
    if (!is.numeric(value) && !is.logical(value) || !is.null(dim(value)) || !length(value) %in% c(1L, n))
      stop("the offset ", deparse1(exprs[[label]]), " is not a number for each row", call. = FALSE)
    value <- rep_len(as.double(value), n)
    if (anyNA(value))
      stop("the offset ", deparse1(exprs[[label]]), " is missing on some rows that 'na.action' returned",
           call. = FALSE)
    value
  }
  labels <- stats::setNames(nm = names(exprs))
  wanted <- labels[labels %not_in% replaced]
  for (expr in exprs[wanted]) refuse_other_rows(expr, paste("the offset", deparse1(expr)), scopes)
  list(observed = lapply(labels, evaluate, scopes$observed), flipped = lapply(wanted, evaluate, scopes$flipped))
}
