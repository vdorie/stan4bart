# The response families stan4bart fits: gaussian, and binomial with the logit
# or the probit link. The 'family' argument is read as written, as dbarts reads
# its own: dbarts does not export its family constructors, so the argument is
# evaluated where dbarts' vocabulary (dbartsFamilies, and dbartsPriors for a
# residual prior) resolves bare names, everything else falling through to the
# frame it was written in. There gaussian is dbarts' where the call gives a
# residual specification, which only dbarts' takes, and stats' otherwise, so
# that gaussian(link = "log") reaches the link's refusal; binomial is stats'.

family_choices <- "use gaussian, binomial (link \"logit\" or \"probit\"), \"probit\" or \"logistic\""

# The refusal of a binomial family on a response that is not 0 or 1, two
# columns of successes and failures included.
not_binary_response <- "family binomial needs a response of 0 and 1"

# The refusal of a response of two character values, whose sort order, which
# depends on the locale, would pick the success. The sentence is dbarts' own,
# which does not export it: keep the two alike. 'values' are listed in code
# point order, the same in every locale, and 'response' is the response as the
# formula wrote it.
character_response_refusal <- function(values, response) {
  code <- function(x) paste0(deparse(x), collapse = "")
  values <- sort(values, method = "radix")
  paste0("the response must be binary, and a character response does not say ",
         "which value is the success: write factor(", response, ", levels = ",
         code(rev(values)), ") if ", code(values[1L]), " is the success, or factor(",
         response, ", levels = ", code(values), ") if ", code(values[2L]),
         " is, or 0/1")
}

# The environment the argument is evaluated in, over 'env', where it was
# written.
family_vocabulary <- function(env) {
  vocabulary <- c(dbarts::dbartsFamilies,
                  dbarts::dbartsPriors[setdiff(names(dbarts::dbartsPriors), names(dbarts::dbartsFamilies))])
  vocabulary$gaussian <- function(...) {
    arguments <- list(...)
    if ("sigma" %in% names(arguments) || any(vapply(arguments, isS4, NA)))
      dbarts::dbartsFamilies$gaussian(...)
    else
      stats::gaussian(...)
  }
  result <- new.env(parent = env)
  for (name in names(vocabulary))
    assign(name, vocabulary[[name]], envir = result)
  result
}

# The family the argument as written, 'expr' in 'env', asks for, as a stats
# family object: binomial(link = "logit"), binomial(link = "probit") or
# gaussian(); NULL where it asks for none, or for "auto", which follows the
# response. Refuses
# anything else, before any fit.
resolve_family <- function(expr, env) {
  if (is.null(expr)) return(NULL)
  value <- eval(expr, family_vocabulary(env))
  if (is.null(value)) return(NULL)
  # a constructor given bare, as glm() takes it
  if (is.function(value)) value <- value()

  cannot_fit <- function(name)
    stop("stan4bart cannot fit family \"", name, "\"; ", family_choices, call. = FALSE)
  if (is.character(value) && length(value) == 1L && !is.na(value)) {
    return(switch(value,
                  gaussian = gaussian(),
                  auto = NULL,
                  binomial = , logistic = binomial(link = "logit"),
                  probit = binomial(link = "probit"),
                  cannot_fit(value)))
  }
  if (methods::is(value, "dbartsFamily")) {
    if (identical(value@token, "gaussian")) {
      if (length(value@settings) > 0L)
        stop("stan4bart draws the residual standard deviation under prior_aux; use family = gaussian ",
             "and set its prior with prior_aux", call. = FALSE)
      return(gaussian())
    }
    return(switch(value@token,
                  logistic = binomial(link = "logit"),
                  probit = binomial(link = "probit"),
                  cannot_fit(value@token)))
  }
  if (!inherits(value, "family") || !is.character(value$family) || !is.character(value$link))
    stop("'family' not recognized", call. = FALSE)
  if (identical(value$family, "binomial")) {
    if (!value$link %in% c("logit", "probit"))
      stop("stan4bart fits binomial with link \"logit\" or \"probit\", not \"", value$link, "\"",
           call. = FALSE)
    return(binomial(link = value$link))
  }
  if (identical(value$family, "gaussian")) {
    if (!identical(value$link, "identity"))
      stop("stan4bart fits gaussian with link \"identity\", not \"", value$link, "\"", call. = FALSE)
    return(gaussian())
  }
  cannot_fit(value$family)
}

# "binomial [logit]", the family with its link, as rstanarm prints it.
family_label <- function(family) paste0(family$family, " [", family$link, "]")

# The inverse of a binary fit's link, which takes the linear predictor to the
# probability. pnorm and plogis rather than the family's linkinv, which clamps
# the linear predictor short of where the probability rounds to 0 or 1.
inverse_link <- function(family)
  if (identical(family$link, "logit")) plogis else pnorm
