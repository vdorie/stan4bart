# The counterfactual rows of a treatment fit are the fit's own at the other
# treatment, and hold what predict() gives for them. What reads the treatment, a
# term, an offset or the weights, is evaluated again with the treatment flipped,
# a term as the fit's terms have it for new rows, poly() and scale() with what
# they found in the training rows; what does not read it keeps the fit's values.
# Unlike new rows these are the training rows, so a value that the fit found for
# each of them outside its data is theirs here as well. A counterfactual row is
# one person at the other treatment and the others as they were, so a value that
# a row takes from the others' treatment, as mean(tr), is not worked out.

# The values of a treatment that are not 0 and 1 or a logical's, else NULL.
other_values <- function(z)
{
  values <- as.vector(unique(z[!is.na(z)]))
  if (length(values) >= 2L && !is.logical(values) && !(is.numeric(z) && all(values %in% c(0, 1)))) values
}

# 'z' with each of 'values' in place of the next, which for two is the other, a
# factor keeping its levels; with no 'values', a logical or 0 and 1 the other way
# about. More than two are of rows that the fit leaves out, or are refused.
flip_treatment <- function(z, values = NULL)
{
  if (is.null(values)) return(if (is.logical(z)) !z else if (is.numeric(z)) 1 - z else z)
  at <- match(as.vector(z), values)
  z[!is.na(at)] <- values[at[!is.na(at)] %% length(values) + 1L]
  z
}

# Stops unless the treatment holds two values.
refuse_treatment_values <- function(z, treatment)
{
  values <- unique(z[!is.na(z)])
  if (length(values) == 2L) return(invisible(NULL))
  name <- deparse1(as.name(treatment), backtick = TRUE)
  stop("the treatment must be a column of 'data' with two values, such as 0 and 1; '", treatment, "' holds ",
       if (length(values) == 1L) "one value in every row"
       else paste0(length(values), " values", if (length(values) == 3L)
                     paste0("; make it 0 and 1, as in as.numeric(", name, " == ",
                            if (is.numeric(z)) max(values)
                            else dQuote(utils::tail(levels(droplevels(factor(z))), 1L), FALSE), ")")),
       call. = FALSE)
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
  # the rows that are fit, which alone decide the values
  fit <- if (is.null(rows)) seq_len(n) else rows
  dropped <- attr(frame, "na.action.all")
  if (length(dropped) > 0L) fit <- fit[-dropped]
  values <- other_values(z[fit])
  if (!is.null(z)) flipped[[treatment]] <- flip_treatment(z, values)
  list(observed = scope, flipped = flipped, treatment = treatment, values = values, env = env, n = n, rows = rows,
       fit = if (is.null(rows)) seq_along(given) else fit, data = data, given = given, n_given = n_given)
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

# What 'name' is in 'env', NULL where it is nothing there or fails when it is read,
# as a delayed value may that the term itself does not use.
read_entry <- function(name, env) tryCatch(get0(name, envir = env), error = function(e) NULL)

# 'value', found outside the data, with the treatment flipped in it, NULL where it
# holds no copy of the treatment: a value for each row of the data with two values
# that divide the fit's rows as the treatment does, under any name, itself, as a
# column of a matrix, in a list, an environment or a slot at any depth, or as
# what a function finds where it was defined or in a default. Functions of packages, and
# objects of a reference class, are not looked into. Only an environment, or a
# function in one, can hold itself; 'seen' has those already read.
flipped_copy <- function(value, scopes, seen = list2env(list(values = list())))
{
  split <- function(x) match(x <- as.vector(x)[scopes$fit], unique(x))
  holds <- function(x) is.atomic(x) && length(x) == length(scopes$given) && identical(split(x), split(scopes$given))
  swap <- function(x) flip_treatment(x, unique(stats::na.omit(as.vector(x)[scopes$fit])))
  if (holds(value)) return(swap(value))
  if (is.matrix(value) && is.atomic(value) && any(at <- apply(value, 2L, holds))) {
    for (i in which(at)) value[, i] <- swap(value[, i])
    return(value)
  }
  if (is.atomic(value) || is.null(value) || is.language(value)) return(NULL)
  where <- if (is.environment(value)) value else if (is.function(value)) environment(value)
  if (!is.null(where)) {
    if (isNamespace(topenv(where)) || any(vapply(seen$values, identical, NA, value))) return(NULL)
    seen$values <- c(seen$values, list(value))
    # get() may name the treatment where the function's code does not
    names <- if (is.environment(value)) ls(value, all.names = TRUE)
             else setdiff(c(scopes$treatment, unlist(lapply(c(body(value), formals(value)), all.names))),
                          c("", "...", names(formals(value))))
    parts <- sapply(names, read_entry, where, simplify = FALSE)
  } else parts <- if (isS4(value)) attributes(value) else if (is.list(value)) unclass(value)
  copies <- lapply(parts, flipped_copy, scopes, seen)
  at <- which(!vapply(copies, is.null, NA))
  if (length(at) == 0L) return(NULL)
  if (!is.null(where)) {
    where <- list2env(replace(parts, at, copies[at]), parent = where)
    if (is.environment(value)) return(where)
    environment(value) <- where
  } else for (i in at) {
    if (isS4(value)) attr(value, names(parts)[i]) <- copies[[i]] else value[[i]] <- copies[[i]]
  }
  value
}

# Stops where 'expr', called 'what', reads the training rows' treatment from
# outside the data, where flipping the column does not reach it. 'requirements'
# say what other rows need for 'expr', their expression 'label'
# (row_requirements): what it reads outside the data and they do not need, as
# d in tr * x - mean(d$tr * d$x), is a constant of the fit.
refuse_treatment_outside <- function(expr, what, scopes, requirements, label)
{
  names <- if (label %in% requirements$held) all.names(expr)
           else setdiff(requirements$columns[[label]], names(scopes$data))
  # under a na.action of the user's the scope holds what the function was given,
  # outside variables as well
  own <- scopes$observed[names(scopes$observed) %in% c(names(scopes$data), scopes$treatment)]
  value <- function(env) with_seed_kept(tryCatch(suppressWarnings(eval(expr, own, env)), error = function(e) NULL))
  for (name in setdiff(names, c(names(scopes$data), scopes$treatment))) {
    copy <- flipped_copy(read_entry(name, scopes$env), scopes)
    if (is.null(copy)) next
    changed <- value(list2env(stats::setNames(list(copy), name), parent = scopes$env))
    if (is.null(changed) || identical(changed, value(scopes$env))) next
    of <- paste0(" the values of '", scopes$treatment, "', or of '", scopes$treatment, "' with its two values swapped,")
    stop(what, " cannot be worked out at the other treatment: ",
         if (is.function(copy))
           paste0("the function '", name, "' reads", of, " from outside the data; give it '", scopes$treatment,
                  "' as an argument")
         else paste0("'", name, "' holds", of, " outside the data; write '", scopes$treatment,
                     "' in place of what is read from it"),
         "; if it is not the treatment, make it a column of 'data'", call. = FALSE)
  }
}

# Stops where the value of 'expr' in a row changes with the treatment of other
# rows, as mean(tr) does: where it is not the same with half of the rows flipped
# as with all of them. Each half has every other row of both arms, the first of
# the treated and the first of the controls in different ones, and every row is in
# one. A difference that is another one at another state of R's generator is
# that of the random numbers a term draws.
refuse_other_rows <- function(expr, what, scopes)
{
  z <- scopes$observed[[scopes$treatment]]
  place <- stats::ave(seq_along(z), z, FUN = seq_along) + z %in% (scopes$values[2L] %ORifNULL% 1)
  value <- function(scope, further) with_seed_kept({
    if (further) stats::runif(1L)
    tryCatch(suppressWarnings(eval(expr, scope, scopes$env)), error = function(e) NULL)
  })
  difference <- function(half, all, further) {
    in_half <- function(x) {
      x <- if (NROW(x) == scopes$n) take_rows(row_values(x), half) else row_values(x)
      if (is.numeric(x) || is.logical(x)) as.double(x) else as.character(x)
    }
    part <- scopes$observed
    part[[scopes$treatment]][half] <- scopes$flipped[[scopes$treatment]][half]
    all <- in_half(all)
    part <- in_half(value(part, further))
    # one that has no value there stops with its own error
    if (length(all) == 0L) return(0)
    if (length(all) != length(part)) return(1)
    same <- (is.na(all) & is.na(part)) | (all == part) %in% TRUE
    result <- if (is.double(all) && is.double(part)) all - part else as.double(!same)
    result[same | abs(result) %in% 0] <- 0
    replace(result, is.na(result), 1)
  }
  all <- value(scopes$flipped, FALSE)
  for (side in 0:1) {
    half <- which(!is.na(z) & place %% 2 == side)
    found <- difference(half, all, FALSE)
    if (any(found != 0) && isTRUE(all.equal(found, difference(half, value(scopes$flipped, TRUE), TRUE))))
      stop(what, " cannot be worked out at the other treatment: its value in a row depends on the treatment of ",
           "other rows, as mean(", scopes$treatment, ") does. For a center, use scale(", scopes$treatment,
           ", scale = FALSE) as a term by itself, or work the center out before the fit and write ",
           scopes$treatment, " - m", call. = FALSE)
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
    refuse_treatment_values(frame[[treatment]][kept], treatment)
    # by the frame's own values, which a na.action may have changed in kind
    frame[[treatment]] <- flip_treatment(frame[[treatment]], other_values(frame[[treatment]][kept]))
  }
  for (i in seq_along(predvars)) {
    expr <- predvars[[i]]
    label <- names(frame)[i]
    if (i == attr(tt, "response") || label == treatment) next
    is_offset <- i %in% attr(tt, "offset")
    # one that the formula takes out, as '. - x' does, is in no part
    if (!is_offset && label %not_in% c(parametric, in_bart)) next
    what <- paste0("'", label, "'")
    refuse_treatment_outside(expr, what, scopes, object$requirements, label)
    if (!is.call(expr) || !reads_treatment(expr, scopes)) next
    if (!read) {
      z <- scopes$observed[[treatment]]
      refuse_treatment_values(z[if (is.null(scopes$rows)) kept else scopes$rows[kept]], treatment)
    }
    read <- TRUE
    refuse_other_rows(expr, what, scopes)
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
# are written with the treatment. Predictive draws alone read them, so where they
# cannot be worked out, or are missing, this is the error that says why, for
# extract() to stop with. Weights are read as written, with the others' treatment
# changed as well: a sum that normalizes them is no part of a row's effect.
counterfactual_weights <- function(object, scopes, is_bernoulli)
{
  weights <- object$frame[["(weights)"]]
  expr <- object$call$weights
  if (!is.language(expr) || is_dots_reference(expr)) return(weights)
  what <- paste0("the weights (", deparse1(expr), ")")
  tryCatch({
    refuse_treatment_outside(expr, what, scopes,
                             row_requirements(list(weights = expr), scopes$data, scopes$env, once = TRUE), "weights")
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
  }, error = identity)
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
