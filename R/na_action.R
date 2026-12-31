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
with_taken_rows <- function(frame, taken, cut = TRUE)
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
    # text made numbers is recast as well
    if (name %in% taken$recast || is.character(old) != is.character(value)) {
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

# As treatment_scopes(), for rows that a na.action of the user's returned:
# 'columns', their values.
returned_scopes <- function(treatment, columns, env)
{
  z <- columns[[treatment]]
  refuse_treatment_values(z, treatment)
  values <- other_values(z)
  n <- length(z)
  list(observed = columns, flipped = replace(columns, treatment, list(flip_treatment(z, values))),
       treatment = treatment, values = values, env = env, n = n, rows = seq_len(n))
}

# What predict() makes of the rows of 'frame', the variables of new data, under
# 'na.action': the 'frame' to predict and the 'offset' and 'weights' there, and
# 'index', for each row of the result its row of that frame, NA for a row of NA, or
# NULL where the two are the same. The function is given the frame with "(offset)"
# and "(weights)" beside it where they have a value for each row, as lm gives it.
# na.pass is asked nothing: a row whose offset or weight is missing is NA, as are
# those 'lacking' another value that there is no prediction without.
taken_new_rows <- function(frame, na.action, offset, weights, lacking)
{
  beside <- list("(offset)" = offset, "(weights)" = weights)
  per_row <- names(beside)[lengths(beside) > 1L | (nrow(frame) == 1L & lengths(beside) == 1L)]
  cut_to <- function(frame, columns, index)
    list(frame = structure(frame, terms = terms), index = index,
         offset = if ("(offset)" %in% per_row) columns[["(offset)"]] else offset,
         weights = if ("(weights)" %in% per_row) columns[["(weights)"]] else weights)
  terms <- attr(frame, "terms")
  if (identical(na.action, stats::na.pass)) {
    out <- Reduce(`|`, lapply(beside[per_row], is.na), lacking)
    index <- match(seq_along(out), which(!out))
    return(cut_to(frame[!out, , drop = FALSE], lapply(beside[per_row], `[`, !out),
                  if (any(out)) index))
  }
  given <- frame
  given[per_row] <- beside[per_row]
  taken <- dbarts_internal("callNaAction")(na.action, given, ifNone = function() NULL)
  places <- dbarts_internal("placesOfReturned")(taken, nrow(frame))
  kept <- taken$frame
  attr(kept, "na.action") <- NULL
  cut_to(kept[names(frame)], as.list(kept),
         if (inherits(attr(taken$frame, "na.action"), "exclude")) match(seq_len(nrow(frame)), places))
}

# Which rows of 'frame' are missing a value of a bart() predictor, where the parts
# 'type' read them, in a column that had none missing in the fit.
unrouted_rows <- function(object, frame, type)
{
  if (type %not_in% c("all", "bart") || is.null(object$bartData)) return(rep(FALSE, nrow(frame)))
  terms <- delete.response(frame_columns_as_names(terms(object, type = "bart"), object, names(frame)))
  read <- suppressWarnings(model.frame(terms, frame, na.action = stats::na.pass,
                                       xlev = attr(terms(object, "all"), "levels.bart")))
  dbarts_internal("unroutedNewRows")(object$bartData, read)
}

# 'expr', a prediction, with the refusal of a missing value by dbarts going on to
# say which na.action takes it.
with_na_action_advice <- function(expr)
  withCallingHandlers(expr, dbartsTestMissingError = function(e)
    stop(conditionMessage(e), ", or use na.action = na.pass to give NA for them, or na.omit to drop them",
         call. = FALSE))

# The same for a fit's own test rows, which predict() is the way to have.
with_test_rows_advice <- function(expr)
  dbarts_internal("withTestMissingAdvice")(expr, "bart_args = list(keepTrees = TRUE)")
