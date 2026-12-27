# The parametric part was named "stan" through 0.0-13, which drew it with Stan:
# the element of 'skip', the type of extract() and fitted(), and the component of
# a fit and of its warmup. The old name is read for one release, with a warning
# once a session for each of these.

# Warns of the old name, once a session for each 'where'.
warn_stan_name <- function(where, old, new)
{
  if (isTRUE(.message_env[[where]])) return(invisible(NULL))
  .message_env[[where]] <- TRUE
  warning(old, " is deprecated and will be removed in a future release; use ", new,
          " (once per session)", call. = FALSE)
}

# A 'type' with the old name, alone or in a whole default vector, made the new
# one where the method has it.
read_type_name <- function(type, choices)
{
  if (!is.character(type) || "stan" %not_in% type || "parametric" %not_in% choices) return(type)
  warn_stan_name("stan_type", "type = \"stan\"", "type = \"parametric\"")
  type[type %in% "stan"] <- "parametric"
  type
}

# The name under which 'x', a fit or its warmup, holds the component asked for
# as 'name'. One saved by an earlier version holds the parametric draws as
# "stan", whichever name asks for them.
stored_name <- function(x, name)
{
  if (isTRUE(name == "stan")) {
    warmup <- if (inherits(x, "stan4bartWarmup")) "warmup$"
    warn_stan_name(paste0("stan_component", warmup), paste0("'fit$", warmup, "stan'"),
                   paste0("'fit$", warmup, "parametric'"))
  } else if (!isTRUE(name == "parametric")) {
    return(name)
  }
  if ("stan" %in% names(x)) "stan" else "parametric"
}

# The methods that let a fit be read and written by either name, as the list it
# is in all else. The warmup of a fit is stored as a plain list, and given the
# class that has these methods as it is read, so nothing of them is saved.
# .subset2() reads without dispatch, and matches part of a name where 'exact'
# is FALSE, as `$` does.
read_component <- function(x, i, exact)
{
  value <- .subset2(x, stored_name(x, i), exact = exact)
  if (isTRUE(i == "warmup") && is.list(value) && !is.object(value))
    class(value) <- "stan4bartWarmup"
  value
}

`$.stan4bartFit` <- function(x, name) read_component(x, name, FALSE)

`[[.stan4bartFit` <- function(x, i, exact = TRUE) read_component(x, i, exact)

`[[<-.stan4bartFit` <- function(x, i, value)
{
  i <- stored_name(x, i)
  class_x <- oldClass(x)
  x <- unclass(x)
  x[[i]] <- value
  class(x) <- class_x
  x
}

`$<-.stan4bartFit` <- function(x, name, value) `[[<-.stan4bartFit`(x, name, value)

# as for any list with a class, a plain list; its elements have the names asked
# for
`[.stan4bartFit` <- function(x, i)
{
  if (missing(i)) return(x)
  asked <- i
  if (is.character(i)) for (j in which(i %in% c("stan", "parametric"))) i[j] <- stored_name(x, i[j])
  result <- unclass(x)[i]
  if (is.character(i)) {
    found <- !is.na(names(result))
    names(result)[found] <- asked[found]
  }
  result
}
