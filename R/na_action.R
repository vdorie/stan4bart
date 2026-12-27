# A na.action of the user's: one that is not R's or dbarts', which drop rows and
# change no value. It is called once, on the frame of every variable, and the
# model is fitted to what it returns, as lm and dbarts do.

is_users_na_action <- function(na.action)
{
  if (is.character(na.action)) na.action <- get(na.action, globalenv(), mode = "function")
  known <- list(dbarts::na.keepPredictors, stats::na.omit, stats::na.exclude, stats::na.pass,
                stats::na.fail)
  !is.null(na.action) && !any(vapply(known, identical, NA, na.action))
}

# Calls it on 'frame' and reads what it returned: 'columns' and 'names', the
# returned columns and row names; 'recast', the columns returned with another
# class, levels or width; and, where the returned rows can be placed among those
# of 'frame' in their order, 'at', their positions, 'dropped', the others, and
# 'class', "omit" or "exclude", of the record the function left, or "omit" where
# it left none. Rows are placed by their names, or where those do not say by
# the function's own record. Otherwise 'at' is NULL. This follows dbarts.
call_users_na_action <- function(na.action, frame)
{
  if (is.character(na.action)) na.action <- get(na.action, globalenv(), mode = "function")
  given <- structure(as.list(frame), names = names(frame), row.names = row.names(frame),
                     class = "data.frame", terms = attr(frame, "terms"))
  # where the function sees none of the variables here
  kept <- eval(as.call(list(na.action, given)), globalenv())
  if (!is.data.frame(kept))
    stop("'na.action' must return a data frame", call. = FALSE)
  if (!setequal(names(given), names(kept)))
    stop("'na.action' must return the columns it is given, ",
         paste0("'", names(given), "'", collapse = ", "), ", and no others", call. = FALSE)
  count <- nrow(kept)
  if (count == 0L)
    stop("'na.action' dropped every row", call. = FALSE)
  n <- nrow(given)
  names_kept <- row.names(kept)
  record <- attr(kept, "na.action")
  columns <- as.list(kept)[names(given)]

  # whether each returned row holds every value that was there in the row of
  # 'given' at its place in 'from', where it has one
  agrees <- function(from)
  {
    result <- rep_len(TRUE, count)
    for (name in names(given)) {
      was <- take_rows(given[[name]], from)
      is <- columns[[name]]
      if (length(was) != length(is) || !is.atomic(was) || !is.atomic(is)) return(rep_len(FALSE, count))
      alike <- is.na(was) | (!is.na(is) & as.vector(was) == as.vector(is))
      result <- result & rowSums(!matrix(alike, count)) == 0
    }
    result
  }
  told <- match(names_kept, row.names(given))
  # R names a copy of the row "1" "1.1", which can be another row's name
  first <- sub("[.][0-9]+$", "", names_kept)
  copied <- match(replace(first, first == names_kept | first %not_in% names_kept, NA), row.names(given))
  copied <- !is.na(copied) & !is.na(told) & agrees(copied) & !agrees(told)
  told[copied] <- NA
  # names numbered again from 1 do not say which rows were left out
  renumbered <- count < n && identical(names_kept, as.character(seq_len(count))) &&
    !anyNA(told) && !all(agrees(told))
  at <- if (!anyNA(told) && !renumbered) {
    if (!is.unsorted(told, strictly = TRUE)) told
  } else if (!any(copied) && is.numeric(record) && length(record) == n - count &&
             all(record %in% seq_len(n)) && !anyDuplicated(record)) {
    seq_len(n)[seq_len(n) %not_in% record]
  }

  kind <- function(x) list(oldClass(x), levels(x), ncol(x))
  list(columns = columns, names = names_kept, at = at,
       recast = names(given)[!mapply(identical, lapply(given, kind)[names(given)],
                                     lapply(columns, kind))],
       dropped = if (!is.null(at)) seq_len(n)[seq_len(n) %not_in% at],
       # a stale na.exclude record, rows having gone after it, still says exclude
       class = if (inherits(record, "exclude")) "exclude" else "omit")
}

take_rows <- function(x, rows)
  if (length(dim(x)) == 2L) x[rows, , drop = FALSE] else x[rows]

# 'frame', a model frame on the given rows, holding what the na.action returned:
# its values and, with 'cut', only the rows it kept, those left out recorded in
# "na.action". Where 'at' is NULL, the frame's columns and rows are the returned
# ones and nothing is recorded. 'by_name' is for new rows, whose factors keep the
# fit's levels whatever levels the returned ones have.
with_taken_rows <- function(frame, taken, cut = TRUE, by_name = FALSE)
{
  attributes_of_frame <- attributes(frame)
  if (is.null(taken$at)) {
    columns <- intersect(names(frame), names(taken$columns))
    result <- taken$columns[columns]
    attributes(result) <- c(list(names = columns, row.names = taken$names),
                            attributes_of_frame[setdiff(names(attributes_of_frame),
                                                        c("names", "row.names"))])
    return(result)
  }
  at <- taken$at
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
  if (!cut || length(taken$dropped) == 0L) return(frame)
  result <- frame[at, , drop = FALSE]
  attr(result, "terms") <- attr(frame, "terms")
  attr(result, "na.action") <- structure(taken$dropped, names = row.names(frame)[taken$dropped],
                                         class = taken$class)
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

# The offsets of 'terms' and the offset argument 'argument' that are written
# with 'treatment', as their expressions named by their columns in the model
# frame: those that name it, and those, as one that reads it through get(),
# whose value on 'data' changes with it.
treatment_offsets <- function(terms, argument, treatment, data, env)
{
  variables <- as.list(attr(terms, "variables"))[-1L]
  offsets <- variables[attr(terms, "offset")]
  names(offsets) <- column_names(attr(terms, "variables"))[attr(terms, "offset")]
  offsets <- lapply(offsets, function(x) x[[2L]])
  if (is.language(argument)) offsets[["(offset)"]] <- argument
  changes <- function(expr)
  {
    scope <- as.list(data)
    z <- if (treatment %in% names(scope)) scope[[treatment]] else get0(treatment, envir = env)
    if (!(is.numeric(z) || is.logical(z)) || !all(z %in% c(0, 1, NA))) return(FALSE)
    # what an offset draws is left undrawn, and is the same at both treatments
    seed <- get0(".Random.seed", globalenv(), inherits = FALSE)
    on.exit(if (!is.null(seed)) assign(".Random.seed", seed, globalenv()))
    at <- function(z) {
      scope[[treatment]] <- z
      if (!is.null(seed)) assign(".Random.seed", seed, globalenv())
      tryCatch(eval(expr, scope, env), error = function(e) NULL)
    }
    !identical(at(z), at(if (is.logical(z)) !z else 1 - z))
  }
  Filter(function(expr) treatment %in% all.vars(expr) || changes(expr), offsets)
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
# a list named by column.
offsets_from_returned <- function(exprs, variables, treatment, columns, env)
{
  n <- NROW(columns[[1L]])
  observed <- columns[[treatment]]
  if (!(is.numeric(observed) || is.logical(observed)) || !all(observed %in% c(0, 1)))
    stop("treatment must in { 0, 1 }^n", call. = FALSE)
  flipped <- if (is.logical(observed)) !observed else 1 - observed
  evaluate <- function(label, z) {
    scope <- columns
    scope[[treatment]] <- z
    expr <- exprs[[label]]
    if (length(variables) > 0L) expr <- sub_frame_columns(expr, variables, names(variables))
    value <- row_values(eval(expr, scope, env))
    if (!is.numeric(value) && !is.logical(value) || !is.null(dim(value)) || !length(value) %in% c(1L, n))
      stop("the offset ", deparse1(exprs[[label]]), " is not a number for each row", call. = FALSE)
    value <- rep_len(as.double(value), n)
    if (anyNA(value))
      stop("the offset ", deparse1(exprs[[label]]), " is missing on some rows that 'na.action' returned",
           call. = FALSE)
    value
  }
  labels <- stats::setNames(nm = names(exprs))
  list(observed = lapply(labels, evaluate, observed), flipped = lapply(labels, evaluate, flipped))
}
