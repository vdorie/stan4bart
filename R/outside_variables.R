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
  found <- lapply(exprs, expression_requirements, data, watched_variables(exprs, data, env))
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

# The same for one expression, by this rule. A term is fit for other rows if,
# for some set of the outside vectors that have a value for each row, cutting
# and ordering that set along with the data cuts and orders the term's values in
# the same way. The smallest such set is what new rows need, and none is needed
# if the empty set serves. If no set serves, the term is held. So it is judged by
# its values, not by how it is written. 'watched' is where it finds its variables.
expression_requirements <- function(expr, data, watched)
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

  state <- watched$state
  functions <- new.env(parent = watched$place)  # those that a variable of their name hides
  # the values, NULL where there are none, with the rows of the data and of
  # 'moved' in 'order', and with nothing outside the data at the rows 'blank'
  evaluate <- function(order = NULL, moved = character(), blank = NULL) {
    state$order <- order
    state$moved <- moved
    state$blank <- if (!is.null(blank)) list(rows = blank, n = n)
    state$evaluation <- state$evaluation + 1
    on.exit(restore_seed())
    # what the expression assigns is its own
    tryCatch(suppressMessages(suppressWarnings(eval(expr, new.env(parent = functions)))),
             error = function(e) NULL)
  }
  evaluate_noting <- function() {
    state$read <- character()
    state$outside <- list()
    state$inside <- numeric()
    evaluate()
  }

  hidden <- Filter(Negate(is.null), sapply(names_in(expr), hidden_function, watched$place, simplify = FALSE))
  all <- evaluate_noting()
  # what cannot be evaluated here cannot be at other rows
  if (is.null(all)) return(requirements(held = TRUE))
  # R passes over a variable c where the expression calls c(), so one with a
  # function's name is read only if the function in its place gives other values
  for (name in names(hidden)) {
    assign(name, hidden[[name]], envir = functions)
    if (!same_values(evaluate(), all)) rm(list = name, envir = functions)
  }
  if (length(names(functions)) > 0L) all <- evaluate_noting()

  read <- state$read
  outside <- state$outside
  n <- if (is.null(data)) NROW(all) else nrow(data)
  if (n <= 1L) return(requirements(read, values = outside))
  counts <- vapply(outside, count_values, 0)
  per_row <- as.character(names(outside)[vapply(outside, function(x) is.atomic(x) && NROW(x) == n, NA)])
  if (length(read) + length(per_row) == 0L)
    return(requirements(held = NROW(all) != 1L, values = outside))

  # A row that is left out can take with it the only case of a level that the
  # expression names, so where there are no values another one is: one whose
  # values other rows have too, then the last.
  cuts <- function(moved) {
    left <- evaluate(-1L, moved)
    if (is.null(left)) {
      state$order <- NULL
      vectors <- c(mget(read, envir = watched$place), outside[per_row])
      for (row in unique(c(common_row(vectors, n), n)))
        if (!is.null(left <- evaluate(-row, moved))) break
    }
    NROW(left) == n - 1L
  }
  # Where nothing outside has room for a value for each row, the order of the
  # values is the expression's own doing, cumsum(x) * k.
  others <- count_values(expr) + sum(counts[names(counts) %not_in% per_row]) + sum(state$inside)
  room <- others + sum(counts[per_row]) >= n
  if (room) {
    # two orders that leave no row in its place, and every other row of the first
    cycles <- lapply(sqrt(2:3), function(step) order((seq_len(n)^2 * step) %% 1))
    orders <- lapply(cycles, function(cycle) replace(integer(n), cycle, cycle[c(2:n, 1L)]))
    half <- cycles[[1L]][seq.int(1L, n, 2L)]
  }
  follows <- function(moved, blank = NULL) {
    here <- if (is.null(blank)) all else evaluate(blank = blank)
    # an expression that takes no missing value says nothing
    is.null(here) || all(vapply(orders, function(order)
      same_values(evaluate(order, moved, blank), rows_of(here, order)), NA))
  }
  # Values that repeat can agree with another row's, so the order is asked for
  # with half of those outside missing too, and with the other half.
  orders_too <- function(moved)
    !room || follows(moved) && follows(moved, half) && follows(moved, setdiff(seq_len(n), half))

  # of many vectors, sets of a few or of all but a few are tried
  sizes <- seq.int(0L, length(per_row))
  if (length(per_row) > 5L) sizes <- sizes[pmin(sizes, rev(sizes)) <= 2L]
  largest <- character()
  for (size in sizes) for (moved in utils::combn(per_row, size, simplify = FALSE)) if (cuts(moved)) {
    if (orders_too(moved))
      return(requirements(read, moved, length(read) + length(moved) == 0L, outside))
    largest <- moved
  }
  # The order of the rows matters to the expression, cumsum(v), which new rows
  # with those columns can give. Otherwise the values are the training rows', made
  # by the expression, x + rep(0:1, each = 30), or found under no name that other
  # rows could have.
  requirements(read, largest, length(largest) == 0L || others >= n, outside)
}

# Where the expressions find their variables: 'place', an environment that has
# the columns of 'data' and then those of 'env', and 'state', which says how
# their rows are to be given and takes down what is read, however it is asked
# for, get(name) too.
watched_variables <- function(exprs, data, env)
{
  state <- list2env(list(order = NULL, moved = character(), blank = NULL, evaluation = 0,
                         read = character(), outside = list(), inside = numeric(), functions = list()))
  outer <- watch_environment(env, names_in(exprs), state, FALSE)
  place <- if (is.null(data)) outer else new.env(parent = outer)
  for (name in unique(names(data)[nzchar(names(data))])) local({
    name <- name
    column <- data[[name]]
    makeActiveBinding(name, function() {
      state$read <- union(state$read, name)
      if (is.null(state$order)) column else rows_of(column, state$order)
    }, place)
  })
  list(place = place, state = state)
}

# An environment with every variable that 'env' leads to, less what packages
# hold but for the variables among 'names'. 'in_function' is for a function of
# the user's, which finds no column of new rows, so what it reads has no name to
# ask for.
watch_environment <- function(env, names, state, in_function)
{
  watched <- new.env(parent = env)
  of_packages <- Filter(function(name) {
    x <- tryCatch(get0(name, envir = env), error = function(e) NULL)
    !is.null(x) && !is.function(x)
  }, names)
  for (name in setdiff(union(user_names(env), of_packages), c("", "..."))) local({
    name <- name
    own <- NULL       # what a function assigns with <<- is its own, for one evaluation
    assigned_in <- -1
    found <- NULL
    makeActiveBinding(name, function(value) {
      if (!missing(value)) {
        own <<- value
        assigned_in <<- state$evaluation
      }
      if (assigned_in == state$evaluation) return(own)
      if (is.null(found)) {
        x <- get(name, envir = env)
        found <<- list(x = x, watched = watch_functions(x, state),
                       count = if (in_function || is.function(x)) count_values(x))
      }
      x <- found$watched
      if (in_function || is.function(x)) state$inside[name] <- max(state$inside[name], found$count, na.rm = TRUE)
      else state$outside[name] <- list(found$x)
      if (is.function(x)) return(x)
      if (!is.null(state$blank))
        x <- if (is.environment(x)) list2env(blank_rows(as.list(x), state$blank$rows, state$blank$n), parent = parent.env(x))
             else blank_rows(x, state$blank$rows, state$blank$n)
      if (!in_function && name %in% state$moved) rows_of(x, state$order) else x
    }, watched)
  })
  watched
}

# 'x' with the functions of the user's in it, itself or at whatever depth in a
# list, finding their variables in a watched environment, one for each function.
# What packages hold or made is left as it is.
watch_functions <- function(x, state)
{
  if (is.list(x) && !is.data.frame(x) && !isS4(x)) {
    parts <- lapply(unclass(x), watch_functions, state)
    attributes(parts) <- attributes(x)
    return(parts)
  }
  if (!is.function(x) || is_of_package(x)) return(x)
  known <- Find(function(known) identical(known$x, x), state$functions)
  if (is.null(known)) {
    known <- list(x = x, watched = x)
    environment(known$watched) <- watch_environment(environment(x), names_in(list(formals(x), body(x))), state, TRUE)
    state$functions <- c(state$functions, list(known))
  }
  known$watched
}

# The names in 'env' and the environments behind it that no package holds.
user_names <- function(env)
{
  names <- character()
  while (!identical(env, emptyenv())) {
    if (!isNamespace(env) && !identical(env, baseenv()) && !grepl("^(package|imports):", c(attr(env, "name"), "")[1L]))
      names <- c(names, ls(env, all.names = TRUE, sorted = FALSE))
    env <- parent.env(env)
  }
  unique(names)
}

# The function that a variable of its name hides, NULL where none is.
hidden_function <- function(name, env)
  tryCatch(if (nzchar(name) && !is.function(get(name, envir = env))) get(name, envir = env, mode = "function"),
           error = function(e) NULL)

# The first of 'n' rows whose values the fewest of 'vectors' have at it alone.
common_row <- function(vectors, n)
{
  alone <- lapply(vectors, function(x) {
    x <- if (length(dim(x)) == 2L) seq_len(n) else x
    !duplicated(x) & !duplicated(x, fromLast = TRUE)
  })
  which.min(Reduce(`+`, alone, numeric(n)))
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

is_of_package <- function(x)
  is.primitive(x) || isNamespace(topenv(environment(x)))

# Whether a package's function made the function 'x', as Vectorize(f) and
# splinefun(x, y) do. It has variables of its own, which may be right only
# together, a store of values and an index to it: they are not to be watched,
# and may be values of rows.
is_made_by_package <- function(x)
  is_of_package(x) && !is.primitive(x) && !isNamespace(environment(x))

# The count of values in 'x' that may be those of rows, whatever its depth in a
# list; Inf for what cannot be looked into.
count_values <- function(x)
{
  if (is.list(x) || is.call(x) || is.pairlist(x))
    sum(vapply(parts_of(x), count_values, 0))
  else if (is.atomic(x) && !isS4(x))
    length(x)
  else if (is.symbol(x) || is.function(x) && !is_made_by_package(x))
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

# Where the expressions are evaluated on new rows: the fit's values of what it
# found outside its data, before 'env'.
requirements_env <- function(requirements, env)
  if (length(requirements$values) > 0L) list2env(requirements$values, parent = env) else env
