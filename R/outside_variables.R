# A formula, an offset or weights may use a variable that is not a column of the
# fit's data. New rows are read for it first. Where they lack it, one value for
# all rows, or a table that a column indexes, is the fit's; a value for each
# training row belongs to those rows alone, however many the new ones are. This
# is dbarts' rule for its own fits (storeExpression there, which it does not
# export and which does not look into a function of the user's).

# What rows other than the fit's own need for 'exprs', a list named by what they
# are called: 'columns', the names of the columns each needs; 'outside', those
# that the fit found outside its data; 'held', the names of the expressions that
# hold the training rows' values under no name a column could have, as rates$v
# does; and 'values', what else the fit found outside its data, by name.
row_requirements <- function(exprs, data, env)
{
  # one environment for all of them
  place <- if (is.null(data)) env else list2env(as.list(data)[nzchar(names(data))], parent = env)
  found <- lapply(exprs, expression_requirements, data, place)
  held <- vapply(found, `[[`, NA, "held")
  columns <- lapply(found, `[[`, "columns")
  needed <- unique(unlist(columns))
  values <- do.call(c, lapply(unname(found), `[[`, "values"))
  # a column for one expression is a column for all of them
  columns <- lapply(found, function(x) union(x$columns, intersect(names(x$values), needed)))
  columns[held] <- as.list(names(exprs)[held])
  list(columns = columns,
       outside = if (!is.null(data)) setdiff(needed, names(data)),
       held = names(exprs)[held],
       values = values[!duplicated(names(values)) & names(values) %not_in% needed])
}

# The same for one expression, 'place' being where it finds its variables. It is
# judged by its values, not by how it is written: the data's rows are put in
# another order, and with them those of the variables outside that have a value
# for each row. The variables that have to go along for the values to come in
# that order are ones other rows need.
expression_requirements <- function(expr, data, place)
{
  requirements <- function(columns = character(), moved = character(), held = FALSE, values = list())
    list(columns = c(columns, moved), held = held, values = if (!held) values[setdiff(names(values), moved)])
  if (is.symbol(expr) && as.character(expr) %in% names(data))
    return(requirements(as.character(expr)))

  # the expression draws the same random numbers each time, and leaves the
  # stream as it was
  seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  restore_seed <- function()
    if (!is.null(seed)) assign(".Random.seed", seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())

  read <- character()  # columns of the data
  outside <- list()    # variables outside it
  in_functions <- 0    # the count of values the user's functions find themselves
  n <- NULL
  # the values with the rows of the data and of 'moved' in 'order', and with
  # nothing outside the data at the rows 'blank'
  evaluate <- function(order = NULL, moved = character(), blank = NULL) {
    # the names as 'from' has them, each noted when it is read
    watch <- function(names, from, in_function) {
      watched <- new.env(parent = from)
      for (name in names[nzchar(names)]) local({
        name <- name
        found <- tryCatch(list(get(name, envir = from)), error = function(e) NULL)
        if (length(found) > 0L && !is_package_function(found[[1L]]))
          makeActiveBinding(name, function() {
            x <- found[[1L]]
            if (is.function(x)) {
              environment(x) <- watch(names_in(list(formals(x), body(x))), environment(x), TRUE)
              return(x)
            }
            if (!in_function && name %in% names(data)) {
              read <<- union(read, name)
              return(if (is.null(order)) x else rows_of(x, order))
            }
            if (in_function) in_functions <<- in_functions + count_values(x)
            else outside[name] <<- list(x)
            if (!is.null(blank))
              x <- if (is.environment(x)) list2env(blank_rows(as.list(x), blank, n), parent = parent.env(x))
                   else blank_rows(x, blank, n)
            if (!in_function && name %in% moved) rows_of(x, order) else x
          }, watched)
      })
      watched
    }
    on.exit(restore_seed())
    # what the expression assigns is its own
    tryCatch(suppressMessages(suppressWarnings(eval(expr, new.env(parent = watch(names_in(expr), place, FALSE))))),
             error = function(e) NULL)
  }

  all <- evaluate()
  # what cannot be evaluated here cannot be at other rows
  if (is.null(all)) return(requirements(held = TRUE))
  n <- if (is.null(data)) NROW(all) else nrow(data)
  per_row <- as.character(names(outside)[vapply(outside, function(x) is.atomic(x) && NROW(x) == n, NA)])
  if (length(read) + length(per_row) == 0L)
    return(requirements(held = NROW(all) != 1L, values = outside))
  counts <- vapply(outside, count_values, 0)
  # nothing outside has room for a value for each row
  if (n <= 1L || count_values(expr) + sum(counts) + in_functions < n)
    return(requirements(read, values = outside))

  # two orders that leave no row in its place, and every other row of the first
  cycles <- lapply(sqrt(2:3), function(step) order((seq_len(n)^2 * step) %% 1))
  orders <- lapply(cycles, function(cycle) replace(integer(n), cycle, cycle[c(2:n, 1L)]))
  half <- cycles[[1L]][seq.int(1L, n, 2L)]
  follows <- function(moved, blank = NULL) {
    here <- if (is.null(blank)) all else evaluate(blank = blank)
    # an expression that takes no missing value says nothing
    is.null(here) || all(vapply(orders, function(order)
      same_values(evaluate(order, moved, blank), rows_of(here, order)), NA))
  }
  # Values that repeat can agree with another row's, so the same is asked with
  # half of those outside missing, and the other half. There may also be fewer
  # rows.
  suffices <- function(moved)
    follows(moved) && NROW(evaluate(-1L, moved)) == n - 1L &&
      follows(moved, half) && follows(moved, setdiff(seq_len(n), half))
  # the fewest that do; of many, a few or all but a few are tried
  sizes <- seq.int(0L, length(per_row))
  if (length(per_row) > 5L) sizes <- sizes[pmin(sizes, rev(sizes)) <= 2L]
  for (size in sizes) {
    moved <- Find(suffices, utils::combn(per_row, size, simplify = FALSE))
    if (!is.null(moved))
      return(requirements(read, moved, length(read) + length(moved) == 0L, outside))
  }
  # the order of the rows matters, cumsum(v), or their values are found under no
  # name that other rows could have
  others <- count_values(expr) + sum(counts[names(counts) %not_in% per_row]) + in_functions
  requirements(read, per_row, length(per_row) == 0L || others >= n, outside)
}

# Every name in an expression, and every string, as get("v") has one; those of a
# function written out in it are among them.
names_in <- function(expr)
{
  if (is.symbol(expr) || is.character(expr)) return(as.character(expr))
  if (!is.call(expr) && !is.pairlist(expr) && !is.list(expr)) return(character())
  unique(unlist(lapply(parts_of(expr), names_in)))
}

# The parts of a call or a list, less the empty ones, as in x[1, ], and the
# source that a function written out keeps.
parts_of <- function(expr)
{
  parts <- as.list(expr)
  # a formula's class, or a list's, has no say here
  attributes(parts) <- NULL
  if (is_function_code(expr)) parts <- parts[2:3]
  parts[!vapply(parts, identical, NA, quote(expr = ))]
}

is_package_function <- function(x)
  is.primitive(x) || is.function(x) && isNamespace(topenv(environment(x)))

# The count of values in 'x' that may be those of rows, whatever its depth in a
# list; Inf for what cannot be looked into.
count_values <- function(x)
{
  if (is.list(x) || is.call(x) || is.pairlist(x))
    sum(vapply(parts_of(x), count_values, 0))
  else if (is.atomic(x) && !isS4(x))
    length(x)
  else if (is.symbol(x) || is.function(x))
    0
  else
    Inf
}

# 'x' with NA at 'rows' in each part of it, whatever its depth in a list, that
# has a value for each of 'n' rows.
blank_rows <- function(x, rows, n)
{
  if (is.list(x)) {
    parts <- lapply(unclass(x), blank_rows, rows, n)
    attributes(parts) <- attributes(x)
    return(parts)
  }
  if (is.atomic(x) && !isS4(x)) {
    if (length(dim(x)) == 2L && nrow(x) >= n) x[rows, ] <- NA
    else if (length(dim(x)) == 2L && ncol(x) >= n) x[, rows] <- NA
    else if (length(x) >= n) x[rows] <- NA
  }
  x
}

rows_of <- function(x, rows)
  if (length(dim(x)) == 2L) x[rows, , drop = FALSE] else x[rows]

# Whether two values of one expression are the same but for rounding, which
# depends on the order of the rows where a basis is a matrix product.
same_values <- function(x, y)
{
  if (is.factor(x)) x <- as.character(x)
  if (is.factor(y)) y <- as.character(y)
  isTRUE(all.equal(x, y, check.attributes = FALSE))
}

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

# Where the expressions are evaluated on new rows: the fit's values of what it
# found outside its data, before 'env'.
requirements_env <- function(requirements, env)
  if (length(requirements$values) > 0L) list2env(requirements$values, parent = env) else env
