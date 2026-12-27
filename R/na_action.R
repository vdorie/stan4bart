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
# returned columns and row names; where the returned rows are rows of 'frame' in
# their order, with columns of the same types, 'rows', their positions,
# 'dropped', the others, and 'class', "omit" or "exclude", of the record the
# function left, or "omit" where it left none; and 'at', which is 'rows' where
# the function changed no value that was there, else NULL.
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
  n <- nrow(kept)
  if (n == 0L)
    stop("'na.action' dropped every row", call. = FALSE)
  names_kept <- row.names(kept)
  record <- attr(kept, "na.action")
  columns <- as.list(kept)[names(given)]

  at <- match(names_kept, row.names(given))
  # names that are not the given ones can still be every row in its place
  if (anyNA(at) && n == nrow(given)) at <- seq_len(n)
  if (anyNA(at) || is.unsorted(at, strictly = TRUE)) at <- NULL
  rows <- at
  at <- NULL
  if (!is.null(rows)) {
    kind <- function(x) list(oldClass(x), levels(x), ncol(x))
    if (!all(mapply(identical, lapply(given, kind)[names(given)], lapply(columns, kind)))) {
      rows <- NULL
    } else {
      same <- function(was, is) {
        was <- take_rows(was, rows)
        all(is.na(was) | (!is.na(is) & was == is))
      }
      if (all(mapply(same, as.list(given)[names(given)], columns))) at <- rows
    }
  }
  list(columns = columns, names = names_kept, rows = rows, at = at,
       dropped = if (!is.null(rows)) seq_len(nrow(given))[seq_len(nrow(given)) %not_in% rows],
       class = if (inherits(record, "exclude")) "exclude" else "omit")
}

take_rows <- function(x, rows)
  if (length(dim(x)) == 2L) x[rows, , drop = FALSE] else x[rows]

# 'frame', a model frame on the given rows, holding what the na.action returned:
# its values and, with 'cut', only the rows it kept, those left out recorded in
# "na.action". Where 'at' is NULL, the frame's columns and rows are the returned
# ones and nothing is recorded.
with_taken_rows <- function(frame, taken, cut = TRUE)
{
  if (is.null(taken$at)) {
    columns <- intersect(names(frame), names(taken$columns))
    result <- taken$columns[columns]
    attributes(result) <- c(list(names = columns, row.names = taken$names),
                            attributes(frame)[setdiff(names(attributes(frame)), c("names", "row.names"))])
    return(result)
  }
  at <- taken$at
  for (name in intersect(names(frame), names(taken$columns))) {
    value <- taken$columns[[name]]
    if (identical(take_rows(frame[[name]], at), value)) next
    if (length(dim(value)) == 2L) frame[[name]][at, ] <- value else frame[[name]][at] <- value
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
    stop("'na.action' left missing values that only a bart() predictor may have", call. = FALSE)
  invisible(NULL)
}
