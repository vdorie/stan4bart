"%not_in%" <- function(x, table) match(x, table, nomatch = 0L) <= 0L

# Whether a formula holds a bart() call with more than the predictors in it. A
# second argument, or one named other than 'x', is a setting for the trees, and
# model.frame would run the call as a fit of its own before stopping.
has_bart_settings <- function(expr) {
  if (!is.call(expr)) return(FALSE)
  if (identical(expr[[1L]], quote(bart)) &&
      (length(expr) != 2L || any(names(expr)[2L] %not_in% c("", "x"))))
    return(TRUE)
  for (i in seq_along(expr)[-1L]) {
    if (!identical(expr[[i]], quote(expr = )) && has_bart_settings(expr[[i]]))
      return(TRUE)
  }
  FALSE
}

# Whether an expression is a function written out, sapply(x, function(z) z * 2),
# whose code holds no term of a formula.
is_function_code <- function(expr) is.call(expr) && identical(expr[[1L]], quote(`function`))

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

# Every symbol appearing in function position anywhere in an expression.
called_names <- function(expr) {
  if (!is.call(expr)) return(character())
  c(if (is.symbol(expr[[1L]])) as.character(expr[[1L]]),
    unlist(lapply(as.list(expr), called_names)))
}

quoteInNamespace <- function(name, character.only = FALSE) {
  result <- quote(a + b)
  result[[1L]] <- as.symbol(":::")
  result[[2L]] <- as.symbol("stan4bart")
  
  result[[3L]] <- if (character.only) name else match.call()[[2]]
  result
}

# The names a model frame gives the variables of 'variables', the call list(...)
# a terms object holds as its "variables" or "predvars": a column name stands as
# it is, `a b` as "a b", where as.character() of the call keeps the backticks, and
# the lines of code in braces are joined by a space
column_names <- function(variables)
  vapply(as.list(variables)[-1L], deparse1, "")

# The variables the fit read for a part, 'terms' being its frame's. A fit saved
# by 0.0-13 recorded only their predvars, which read as the variables in every
# formula it could fit.
part_variables <- function(terms, type)
  attr(terms, paste0("variables.", type)) %ORifNULL% attr(terms, paste0("predvars.", type))

# 'terms', read from a part's formula over the fit's frame, made into the terms
# the fit read for that part: its 'variables', in the fit's order, with their
# 'predvars', and no term of any other variable, which a '.' finds in the frame.
# Variables are matched by name, since a predvar need not read as its variable,
# as scale(x) carries its center and scale.
part_terms <- function(terms, variables, predvars) {
  kept <- match(column_names(variables), column_names(attr(terms, "variables")))
  factors <- attr(terms, "factors")
  if (length(factors) > 0L) {
    used <- colSums(factors[-kept, , drop = FALSE] != 0L) == 0L
    attr(terms, "factors") <- factors[kept, used, drop = FALSE]
    attr(terms, "term.labels") <- attr(terms, "term.labels")[used]
    attr(terms, "order") <- attr(terms, "order")[used]
  }
  offsets <- which(vapply(as.list(variables)[-1L], function(v)
    is.call(v) && identical(v[[1L]], as.name("offset")), logical(1L)))
  attr(terms, "offset") <- if (length(offsets) > 0L) offsets
  attr(terms, "variables") <- variables
  attr(terms, "predvars") <- predvars
  terms
}

# Whether lme4 does the mixed-model fits: it is installed, and the option
# 'stan4bart.lme4' is not FALSE. The option is how a test reaches the paths
# that run without lme4 on a machine that has it.
lme4_is_used <- function()
{
  !isFALSE(getOption("stan4bart.lme4")) && requireNamespace("lme4", quietly = TRUE)
}

# An argument's expression as written, and the environment it was written in.
# match.call() records an argument forwarded through a wrapper's dots as ..N,
# and evaluating that forces the wrapper caller's promise outside whatever the
# caller wants bound. Each forwarding frame's own call names the Nth dots
# element, so the walk back reaches the original expression; it stops where
# that is not possible and leaves the reference to evaluate as an ordinary one.
# Must run while the forwarding frames are still on the stack.
recover_forwarded_argument <- function(expr, env) {
  while (is_dots_reference(expr)) {
    recovered <- tryCatch(
      {
        # a closure can reference dots its enclosing function owns
        while (!exists("...", envir = env, inherits = FALSE))
          env <- parent.env(env)
        # the frame's first place on the stack is its own call; later ones are
        # evaluations in it (eval(call, env)), whose caller is not the one that
        # wrote the dots
        frame <- Position(function(f) identical(f, env), sys.frames())
        parent <- sys.parents()[frame]
        # NextMethod(name = value) replaces the method's dots, but the frame
        # still records the generic's call
        if (frame > 1L && identical(sys.function(frame - 1L), NextMethod))
          stop("dots replaced by NextMethod")
        # a caller that is no frame on the stack, do.call(envir = ), numbers as
        # the frame itself and cannot be named
        if (parent >= frame) stop("unknown caller")
        caller <- sys.frame(parent)
        dots <- match.call(sys.function(frame), sys.call(frame), expand.dots = FALSE,
                           envir = referenced_dots(caller))$...
        list(dots[[as.integer(substring(expr, 3L))]], caller)
      },
      error = function(e) NULL)
    if (is.null(recovered)) break
    expr <- recovered[[1L]]
    env <- recovered[[2L]]
  }
  list(expr = expr, env = env)
}

# An environment whose dots are those of `env` as references, ..1 to ..N under
# their own names, so that match.call() records an argument passed on through
# them as a reference even where it is a constant; `env` itself where it sees
# no dots.
referenced_dots <- function(env) {
  if (!exists("...", envir = env)) return(env)
  dots <- as.list(match.call(function(...) NULL, quote(f(...)), envir = env))
  references <- lapply(seq_along(dots[-1L]), function(i) as.name(paste0("..", i)))
  names(references) <- names(dots[-1L])
  do.call(function(...) environment(), references)
}

is_dots_reference <- function(expr)
  is.symbol(expr) && grepl("^\\.\\.[1-9][0-9]*$", expr)

# The value of a bart_args argument given as written (`expr`, from match.call()),
# and the environment it was written in (`caller`, the frame that called
# stan4bart() or mvbart()): list(value, env). Shared by both functions so that
# they read the same list the same way. Must run while the forwarding frames are
# still on the stack.
#
# dbarts's prior vocabulary is not exported - it is a list that
# dbarts::parsePriors binds into the environment it evaluates a prior argument
# in - so a bare 'chi' or 'cgm' here would not resolve. Each constructor called
# in the expression (the prior vocabulary and monotone()) is bound to a function
# that returns its own call exactly as written, nothing evaluated or expanded,
# and the callers evaluate that call later with dbarts's own vocabulary bound,
# in the returned environment. So a name inside a prior argument is looked up
# where the user wrote it, after dbarts's constructor names and its data name
# (num.vars), as dbarts() itself reads it; a bare constructor (normal(k = chi)),
# an empty argument (chi(, Inf)) and a call passing on dots keep working. The
# callers hand dbarts their own data as values, never as names in that
# environment, so none of their variables can stand for a user's.
#
# Only names actually CALLED in the expression are bound. dbarts binds the
# vocabulary to evaluate one prior ARGUMENT at a time; this evaluates the whole
# bart_args list, so an unconditional binding would also shadow a caller's own
# 'fixed' or 'normal' passed as a value. In call position a prior name has no
# competing reading.
#
# interactions/blocks are dbarts's forest vocabulary, not the prior one: bind the
# called names straight to dbarts::dbartsForests$interactions/$blocks (the real
# constructors, not a quoting stand-in), so the call is built right here, in the
# user's own frame, as a value.
evaluate_bart_args <- function(expr, caller)
{
  written <- recover_forwarded_argument(expr, caller)
  defn_env <- new.env(parent = written$env)
  for (prior_name in intersect(c(names(dbarts::dbartsPriors), "monotone"),
                               called_names(written$expr)))
    assign(prior_name, function(...) sys.call(), envir = defn_env)
  for (forest_name in intersect(c("interactions", "blocks"), called_names(written$expr)))
    assign(forest_name, dbarts::dbartsForests[[forest_name]], envir = defn_env)
  list(value = eval(written$expr, envir = defn_env), env = written$env)
}

# A bart_args for a package that writes the call of a fit and has settings of the
# trees that go by the predictors, as bartCause has: 'settings' is a function
# that stan4bart() calls with the design of the bart() part, on the rows and with
# the columns that the forest has, and that returns the list. So the design is
# made once, and only here. Not exported: bartCause looks it up by this name.
bart_args_from_predictors <- function(settings)
  structure(list(settings = settings), class = "bart_args_from_predictors")

# A value for each row, given as an array or a Matrix package value, as its
# vector, where it is one, by dbarts' rule for an offset or weights.
row_values <- function(value) dbarts_internal("rowValues")(value, length(value))

# Functions of dbarts that fit a model, which a formula has no place for.
dbarts_fitters <- c("bart2", "bartBT", "dbarts", "rbart_vi", "xbart", "pdbart", "pd2bart")

# Whether a call's head names a function that fits trees: "bart" for bart() and
# dbarts::bart(), "other" for another of dbarts' and for another package's
# bart(), and "" for the rest. A function of the user's with the name of one of
# dbarts' others is his own.
fitter_named_by <- function(head, env)
{
  if (is.call(head) && length(head) == 3L && is.symbol(head[[1L]]) &&
      as.character(head[[1L]]) %in% c("::", ":::")) {
    package <- as.character(head[[2L]])
    name <- as.character(head[[3L]])
    if (name == "bart") return(if (package == "dbarts") "bart" else "other")
    return(if (package == "dbarts" && name %in% dbarts_fitters) "other" else "")
  }
  if (!is.symbol(head)) return("")
  name <- as.character(head)
  if (name == "bart") return("bart")
  if (name %not_in% dbarts_fitters) return("")
  found <- get0(name, envir = env, mode = "function")
  if (is.null(found) || identical(environment(found), asNamespace("dbarts"))) "other" else ""
}

# The formula with each offset() term inside a bart() written after it instead:
# an offset has coefficient 1 wherever it is written, and the trees have no
# column to take it.
lift_bart_offsets <- function(formula)
{
  if (!is.call(formula)) return(formula)
  env <- environment(formula)
  if (is.null(env)) env <- globalenv()
  lifted <- list()
  # a sum without its offset() terms, NULL where nothing is left of it
  strip <- function(term) {
    if (!is.call(term) || !is.symbol(term[[1L]])) return(term)
    operator <- as.character(term[[1L]])
    if (operator == "offset") {
      lifted[[length(lifted) + 1L]] <<- term
      return(NULL)
    }
    if (operator %not_in% c("+", "-", "(")) return(term)
    parts <- lapply(as.list(term)[-1L], strip)
    kept <- !vapply(parts, is.null, NA)
    if (all(kept)) as.call(c(term[[1L]], parts))
    else if (!any(kept)) NULL
    else if (operator == "-" && !kept[1L]) call("-", parts[[2L]])
    else parts[[which(kept)]]
  }
  walk <- function(term) {
    if (!is.call(term)) return(term)
    if (fitter_named_by(term[[1L]], env) == "bart") {
      if (length(term) == 2L) term[[2L]] <- strip(term[[2L]]) %ORifNULL% 1
    } else if (is.symbol(term[[1L]]) && as.character(term[[1L]]) %in% c("~", "+", "-", "(")) {
      for (i in seq_along(term)[-1L])
        if (is.call(term[[i]])) term[[i]] <- walk(term[[i]])
    }
    term
  }
  right <- length(formula)
  formula <- walk(formula)
  for (term in lifted)
    formula[[right]] <- call("+", formula[[right]], term)
  formula
}

# The formula with dbarts::bart() written as bart(). A bart() stands by itself,
# as a term added to the others: inside a function, an interaction or a group
# term it would be a model that is not fitted here, and it stops, as it does
# where it is subtracted. So do the other functions that fitter_named_by()
# knows. 'within' is the call that a term is an argument of: the nearest
# function, or without one the nearest operator other than those that add terms
# up. A covariance function of a group term is none of these: its bar is.
read_bart_calls <- function(formula)
{
  env <- environment(formula)
  if (is.null(env)) env <- globalenv()
  refuse_other <- function(call)
    stop("'", deparse1(call[[1L]]), "()' cannot be used in a formula; write bart(x1 + x2) for the ",
         "predictors of the trees, and give their settings in 'bart_args'", call. = FALSE)
  operator_of <- function(call) if (is.symbol(call[[1L]])) as.character(call[[1L]]) else ""
  refuse_within <- function(call) {
    as_in <- paste0(", as in '", deparse1(call), "'; ")
    operator <- operator_of(call)
    if (operator == "bart")
      stop("bart() cannot be inside another bart()", as_in, "write every predictor in one, as in bart(x1 + x2)",
           call. = FALSE)
    if (operator %in% c("|", "||"))
      stop("bart() cannot be in a group term", as_in, "write it as a term of its own", call. = FALSE)
    if (operator == "-")
      stop("bart() cannot be subtracted", as_in, "leave it out, or add it with +", call. = FALSE)
    if (operator %in% interactions)
      stop("bart() cannot be in an interaction (a:b, a*b, a/b, a %in% b, (a + b)^2)", as_in,
           "write bart(x1 + x2), whose trees can split on both", call. = FALSE)
    stop("bart() cannot be inside another function", as_in,
         "to transform a predictor, write bart(log(x))", call. = FALSE)
  }
  sums <- c("~", "+", "-", "(")
  interactions <- c(":", "*", "/", "^", "%in%")
  walk <- function(term, within) {
    fitter <- fitter_named_by(term[[1L]], env)
    if (fitter == "other") refuse_other(term)
    if (fitter == "bart") {
      if (!is.null(within)) refuse_within(within)
      term[[1L]] <- quote(bart)
    }
    operator <- operator_of(term)
    operators <- c(interactions, "|", "||", "-", "bart")
    if (operator %not_in% c(sums, interactions, "|", "||")) {
      if (is.null(covariance_call(out_of_I(term)))) within <- term
    } else if (operator %not_in% sums && (is.null(within) || operator_of(within) %in% operators))
      within <- term
    subtracted <- if (operator == "-") length(term) else 0L
    # only calls are put back: an empty argument cannot be passed on, and
    # assigning NULL would remove one
    for (i in seq_along(term)[-1L])
      if (is.call(term[[i]]))
        term[[i]] <- walk(term[[i]], if (i == subtracted && is.null(within)) term else within)
    term
  }
  right <- length(formula)
  if (is.call(formula) && is.call(formula[[right]])) formula[[right]] <- walk(formula[[right]], NULL)
  formula
}

# The first function in the right side of a formula that fitter_named_by() knows,
# as written, or NULL. The calls still to look at are kept in a list: a walk that
# calls itself runs out of stack on a long sum of terms.
fitter_in <- function(formula)
{
  env <- environment(formula)
  if (is.null(env)) env <- globalenv()
  left <- list(formula[[length(formula)]])
  while (length(left) > 0L) {
    term <- left[[length(left)]]
    left[[length(left)]] <- NULL
    if (!is.call(term)) next
    if (nzchar(fitter_named_by(term[[1L]], env))) return(deparse1(term[[1L]]))
    left <- c(left, Filter(is.call, parts_of(term)))
  }
  NULL
}

# A function that dbarts keeps for its own packages and does not export. It is
# looked up at each call, so that no copy of it is kept in this package.
dbarts_internal <- function(name)
  get(name, envir = asNamespace("dbarts"), mode = "function")

# dbarts' default thread count: the cores on the machine, no more than 'chains'
# and no more than 2 under R CMD check's core limit; NA where the cores cannot be
# counted.
default_threads <- function(chains)
  dbarts_internal("defaultNumThreads")(chains)
