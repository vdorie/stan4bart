# A formula, an offset or weights may use a variable that is not a column of the
# fit's data. New rows are read for it first. Where they lack it, one value for
# all rows, or a table that a column indexes, is the fit's; a value for each
# training row belongs to those rows alone, however many the new ones are.

# What rows other than the fit's own need for 'exprs', a list named by what they
# are called: 'columns', the names of the columns each needs; 'outside', those
# that the fit found outside its data; 'held', the names of the expressions that
# hold the training rows' values under no name a column could have, as rates$v
# does; and 'env', where they are evaluated on other rows, with the fit's values
# of what else it found outside its data.
#
# The rule is dbarts' own, which it does not export. It is looked up at each
# call, so that no copy of it is kept in this package.
row_requirements <- function(exprs, data, env)
  get("newdataVars", envir = asNamespace("dbarts"))(exprs, data, env)

# Stops where 'data', the argument 'rows' as given, lacks a column that the
# expressions named need of it.
refuse_missing_columns <- function(requirements, names, data, rows)
{
  given <- if (is.matrix(data)) colnames(data) else names(data)
  lacking <- setdiff(unlist(requirements$columns[names]), given)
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
