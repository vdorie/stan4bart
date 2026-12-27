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

# 'i' with the parametric draws' two names made the one under which 'x', a fit
# or its warmup, holds them: "stan" in a fit saved by an earlier version.
stored_names <- function(x, i)
{
  if (!is.character(i) || !any(i %in% c("stan", "parametric"))) return(i)
  if ("stan" %in% i) {
    warmup <- if (inherits(x, "stan4bartWarmup")) "warmup$"
    warn_stan_name(paste0("stan_component", warmup), paste0("'fit$", warmup, "stan'"),
                   paste0("'fit$", warmup, "parametric'"))
  }
  i[i %in% c("stan", "parametric")] <- if ("stan" %in% names(x)) "stan" else "parametric"
  i
}

# The same for the index of `[[`, whose second name is one of the first's
# components. A list that holds a fit reads such an index itself, so
# list(a = fit)[[c("a", "stan")]] is NULL.
stored_path <- function(x, i)
{
  if (!is.character(i) || length(i) == 0L) return(i)
  if (length(i) > 1L && i[1L] %in% "warmup") i[2L] <- stored_names(x[["warmup"]], i[2L])
  i[1L] <- stored_names(x, i[1L])
  i
}

# The methods that let a fit be read and written by either name, as the list it
# is in all else. The warmup is stored as a plain list: `$` and `[[` give it the
# class that has these methods as they read it, and a write takes it off.
# .subset2() reads without dispatch.
read_component <- function(x, i, exact)
{
  value <- .subset2(x, stored_path(x, i), exact = exact)
  if (isTRUE(i == "warmup") && is.list(value)) class(value) <- "stan4bartWarmup"
  value
}

plain_warmup <- function(value) if (inherits(value, "stan4bartWarmup")) unclass(value) else value

# `$` matches part of a name, with base R's warning where that is asked for
`$.stan4bartFit` <- function(x, name)
  read_component(x, name, if (isTRUE(getOption("warnPartialMatchDollar"))) NA else FALSE)

`[[.stan4bartFit` <- function(x, i, exact = TRUE) read_component(x, i, exact)

`[[<-.stan4bartFit` <- function(x, i, value)
{
  i <- stored_path(x, i)
  class_x <- oldClass(x)
  x <- unclass(x)
  x[[i]] <- plain_warmup(value)
  class(x) <- class_x
  x
}

`$<-.stan4bartFit` <- function(x, name, value) `[[<-.stan4bartFit`(x, name, value)

# a plain list, as for any list with a class, its elements named as asked for
`[.stan4bartFit` <- function(x, i, ..., drop)
{
  if (missing(i)) return(unclass(x)[])
  result <- unclass(x)[stored_names(x, i), ...]
  if (is.character(i)) {
    found <- !is.na(names(result))
    names(result)[found] <- i[found]
  }
  result
}

`[<-.stan4bartFit` <- function(x, i, value)
{
  i <- if (missing(i)) seq_along(x) else stored_names(x, i)
  class_x <- oldClass(x)
  x <- unclass(x)
  x[i] <- if (is.list(value)) lapply(value, plain_warmup) else value
  class(x) <- class_x
  x
}

print.stan4bartWarmup <- function(x, ...)
{
  print(unclass(x), ...)
  invisible(x)
}

str.stan4bartWarmup <- function(object, ...) str(unclass(object), ...)
