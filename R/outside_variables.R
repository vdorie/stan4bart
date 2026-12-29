# A formula, an offset or weights may use a variable that is not a column of the
# fit's data. New rows are read for it first. Where they lack it, one value for
# all rows, or a table that a column indexes, is the fit's; a value for each
# training row belongs to those rows alone, however many the new ones are.

# What rows other than the fit's own need for 'exprs', a list named by what they
# are called: 'columns', the names of the columns each needs; 'outside', those
# that the fit found outside its data; 'held', the names of the expressions that
# hold the training rows' values under no name a column could have, as rates$v
# does; and 'env', where they are evaluated on other rows, with the fit's values
# of what else it found outside its data. Without 'takes_value', for weights, no
# function of the user's is run.
row_requirements <- function(exprs, data, env, takes_value = TRUE)
  dbarts_internal("newdataVars")(exprs, data, env, takesValue = takes_value)

# Stops where 'data', the argument 'rows' as given, lacks a column that the
# expressions named need of it.
refuse_missing_columns <- function(requirements, names, data, rows)
{
  lacking <- setdiff(unlist(requirements$columns[names]), given_columns(data))
  if (length(lacking) == 0L) return(invisible(NULL))
  # one that no column can stand for is told of first
  held <- any(lacking %in% requirements$held)
  outside <- intersect(lacking, if (held) requirements$held else requirements$outside)
  # of offset(rates$v), it is rates$v that can be a column
  outside <- unique(sub("^offset\\((.*)\\)$", "\\1", outside))
  several <- length(outside) > 1L
  quoted <- paste0("'", outside, "'", collapse = ", ")
  if (length(outside) == 0L)
    stop("'", rows, "' is missing ", if (length(lacking) > 1L) "variables" else "a variable",
         " required by the model: ", paste0("'", lacking, "'", collapse = ", "), call. = FALSE)
  stop(quoted, if (several) " are not columns" else " is not a column", " of the fit's data and ",
       if (several) "have" else "has", " one value for each training row and none for new rows; ",
       if (held) paste0("add ", if (several) "them to the data as columns" else "it to the data as a column",
                        " and fit again")
       else paste0("add ", if (several) "columns " else "a column ", quoted, " to the new rows"),
       ", or use fitted() for the training rows", call. = FALSE)
}

# Where the expressions are evaluated on new rows; 'env' for a fit saved before
# requirements were kept.
requirements_env <- function(requirements, env)
  if (is.null(requirements)) env else requirements$env

# The names of the columns of new rows, a data frame, a list or a matrix.
given_columns <- function(data) if (is.matrix(data)) colnames(data) else names(data)

# An argument of the fit's, 'offset' or 'weights', evaluated on the rows 'data',
# its variables found in 'data', then in the fit's values: 'expr' as written, and
# what it needs of other rows. NULL where its values are the training rows' own or the
# rows lack a column that it needs, which is never read elsewhere. An error in
# the expression is the caller's to report.
argument_on_rows <- function(expr, requirements, data)
{
  if (length(requirements$held) > 0L || !all(unlist(requirements$columns) %in% given_columns(data)))
    return(NULL)
  if (is.matrix(data)) data <- as.data.frame(data)
  row_values(eval(expr, data, requirements$env))
}

# The fit's weights at 'n' other rows, for 'test' and for predict alike: numbers,
# one or one per row, that may be missing, which each caller answers; NULL where
# the rows have none (argument_on_rows) and draw at weight 1. Weights that cannot
# be evaluated there stop, 'what' naming them, 'row' what a row is of and
# 'instead' what the user can do.
weights_on_rows <- function(object, data, n, what, row, instead)
{
  if (is.null(object$weights_requirements)) return(NULL)
  value <- tryCatch(argument_on_rows(object$weights_expr, object$weights_requirements, data),
                    error = function(e)
                      stop(what, " could not be evaluated: ", conditionMessage(e),
                           # the message on a variable has a remedy of its own
                           if (inherits(e, "dbartsNoValueError")) ", or " else "; ", instead, call. = FALSE))
  if (is.null(value)) return(NULL)
  # a column of missing values alone is logical: its weights are missing
  if (is.logical(value) && all(is.na(value))) value <- as.double(value)
  refuse_weights_form(value, n, what, row, instead = instead)
  value
}

# The columns that the fit's weights need and the rows lack; none where the
# weights name no column.
lacking_weights_columns <- function(object, data)
  setdiff(object$weights_requirements$columns$weights, given_columns(data))
