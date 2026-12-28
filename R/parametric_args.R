# The parametric part's arguments: the priors and QR, as rstanarm spells them,
# and the sampler's adapt_delta, max_energy_error and init_r. Each is read off
# the call, so a prior constructor written in one resolves with nothing attached.

# The constructors a prior argument may call.
parametric_constructors <- function()
  list(normal = normal, student_t = student_t, cauchy = cauchy, hs = hs,
       hs_plus = hs_plus, laplace = laplace, lasso = lasso,
       product_normal = product_normal, exponential = exponential,
       decov = decov)

# Evaluates a prior argument as written in 'env' with the named list of
# 'constructors' bound. Only the names the expression holds in call position
# are bound, in an environment whose parent is the caller's frame, so a
# caller's own value called 'normal' is untouched.
eval_with_constructors <- function(expr, env, constructors) {
  bound <- new.env(parent = env)
  for (name in intersect(names(constructors), called_names(expr)))
    assign(name, constructors[[name]], envir = bound)
  eval(expr, envir = bound)
}

# 0.0-13's stan_args entries and where each lives now
stan_args_homes <- c(prior = "prior", prior_aux = "prior_aux",
                     prior_covariance = "prior_covariance", QR = "QR",
                     adapt_delta = "adapt_delta", init_r = "init_r")
# the entries that parse and do nothing
stan_args_ignored <- c("prior_intercept", "adapt_gamma", "adapt_kappa",
                       "adapt_t0", "adapt_init_buffer", "adapt_term_buffer",
                       "adapt_window", "stepsize", "stepsize_jitter",
                       "max_treedepth")

# Reads the parametric arguments. 'exprs' holds, for each of prior, prior_aux,
# prior_covariance and the deprecated stan_args the call supplied, the expression
# as written and the environment it was written in (a wrapper's forwarded one
# is already walked back to its writer), evaluated there with the constructors
# bound; 'values' holds the plain ones the call supplied, QR, init_r,
# adapt_delta and max_energy_error, as their values. Returns what the fit reads:
# prior, prior_aux, prior_covariance, QR, init_r, adapt_delta and
# max_energy_error, the last two NULL for the sampler's own default. An
# argument the call does not name takes the default rstanarm has for it; NULL
# for prior or prior_aux is rstanarm's flat prior.
resolve_parametric_args <- function(exprs, values) {
  given <- function(name) name %in% c(names(exprs), names(values))
  read <- function(name)
    if (name %in% names(values)) values[[name]]
    else eval_with_constructors(exprs[[name]]$expr, exprs[[name]]$env, parametric_constructors())

  # a NULL prior or prior_aux stays an entry: it is the flat prior, not a
  # missing name
  result <- list(
    prior = if (given("prior")) read("prior") else default_prior_coef_gaussian(),
    prior_aux = if (given("prior_aux")) read("prior_aux") else exponential(),
    prior_covariance = if (given("prior_covariance")) read("prior_covariance") else decov(),
    QR = if (given("QR")) read("QR") else FALSE,
    init_r = if (given("init_r")) read("init_r") else 2.0,
    adapt_delta = if (given("adapt_delta")) read("adapt_delta") else NULL,
    max_energy_error = if (given("max_energy_error")) read("max_energy_error") else NULL)
  explicit <- vapply(names(stan_args_homes), given, logical(1L))

  if (given("prior_covariance") && is.null(result$prior_covariance))
    stop("'prior_covariance' can't be NULL", call. = FALSE)

  if (given("stan_args")) {
    legacy <- read("stan_args")
    if (!is.null(legacy)) {
      if (!is.list(legacy))
        stop("'stan_args' must be a named list; its entries are now arguments of stan4bart()",
             call. = FALSE)
      check_bart_args_named(legacy, "stan_args")
      names_legacy <- names(legacy)
      if (anyDuplicated(names_legacy))
        stop("stan_args names '", names_legacy[anyDuplicated(names_legacy)], "' twice", call. = FALSE)
      unknown <- setdiff(names_legacy, c(names(stan_args_homes), stan_args_ignored))
      if (length(unknown) > 0L)
        stop("stan_args has unrecognized name", if (length(unknown) > 1L) "s" else "", ": ",
             paste0("'", unknown, "'", collapse = ", "), "; it accepts ",
             paste0("'", names(stan_args_homes), "'", collapse = ", "),
             ", which are now arguments of stan4bart(), and ",
             paste0("'", stan_args_ignored, "'", collapse = ", "),
             ", which are ignored", call. = FALSE)
      both <- intersect(names_legacy, names(stan_args_homes)[explicit])
      if (length(both) > 0L)
        stop(paste0("'", both, "' is given both as an argument of stan4bart() and in stan_args; ",
                    "give it as the argument", collapse = "\n"), call. = FALSE)
      routed <- intersect(names_legacy, names(stan_args_homes))
      for (name in routed) {
        # a NULL entry is the old spelling of "not given"
        if (!is.null(legacy[[name]])) result[name] <- list(legacy[[name]])
      }
      if (length(routed) > 0L && !isTRUE(.message_env$stan_args)) {
        .message_env$stan_args <- TRUE
        warning("'stan_args' is deprecated and will be removed in a future release; its entries are now arguments of stan4bart(): ",
                paste0("'", routed, "'", collapse = ", "),
                " (once per session)", call. = FALSE)
      }
      warn_ignored_nuts_args(legacy)
      if (!is.null(legacy[["prior_intercept"]]))
        warning("intercepts for BART models are redundantly parameterized and not included")
    }
  }
  result["prior"] <- list(read_prior_kind(result$prior, "prior"))
  result["prior_aux"] <- list(read_prior_kind(result$prior_aux, "prior_aux"))
  refuse_low_df_prior(result$prior)
  refuse_shrinkage_arguments(result$prior)
  refuse_infinite_arguments(result$prior, "prior")
  refuse_infinite_arguments(result$prior_aux, "prior_aux")
  refuse_prior_values(result$prior, "prior")
  refuse_prior_values(result$prior_aux, "prior_aux")
  result["prior"] <- list(complete_prior(result$prior))
  result["prior_aux"] <- list(complete_prior(result$prior_aux, scale = 1))
  refuse_covariance_prior_kind(result$prior_covariance)
  refuse_infinite_arguments(result$prior_covariance, "prior_covariance")
  refuse_prior_values(result$prior_covariance, "prior_covariance")
  refuse_covariance_autoscale(result$prior_covariance)
  for (name in names(sampler_numbers))
    result[name] <- list(read_sampler_number(result[[name]], name))
  result
}

# The numbers that set the parametric sampler: which finite ones each takes, and
# how a message says so
sampler_numbers <- list(
  adapt_delta = list(takes = function(x) x > 0 && x < 1, message = "a number above 0 and below 1"),
  max_energy_error = list(takes = function(x) x > 0, message = "a positive, finite number"),
  init_r = list(takes = function(x) x >= 0, message = "a finite number, 0 or more"))

# One of the sampler's numbers as a double: the sampler reads nothing else, and
# takes its default for a whole number stored as one. NULL is that default.
read_sampler_number <- function(value, name) {
  if (is.null(value)) return(NULL)
  number <- sampler_numbers[[name]]
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || !number$takes(value))
    stop("'", name, "' must be ", number$message, call. = FALSE)
  as.double(value)
}

# Warns of a prior other than the default for effects the user's offset
# replaces, which the model that is fitted does not have.
warn_replaced_priors <- function(object, parametric) {
  default <- resolve_parametric_args(list(), list())
  parts <- c(prior = "fixef", prior_covariance = "ranef")
  for (argument in names(parts))
    if (offset_replaces(object, parts[[argument]]) && !identical(parametric[[argument]], default[[argument]]))
      warning("'", argument, "' is not used, as the offset replaces the ",
              if (parts[[argument]] == "fixef") "fixed" else "random", " effects", call. = FALSE)
}

# The kinds of prior each argument takes, by the list's 'dist', and the
# constructor of each
prior_kinds <- list(
  prior = c(normal = "normal()", t = "student_t()", cauchy = "cauchy()", hs = "hs()",
            hs_plus = "hs_plus()", laplace = "laplace()", lasso = "lasso()",
            product_normal = "product_normal()"),
  prior_aux = c(normal = "normal()", t = "student_t()", cauchy = "cauchy()",
                exponential = "exponential()"))

# Refuses what is not NULL or a list, and a list whose 'dist' is no kind the
# argument takes. Returns the prior, a list with dist "cauchy", which only a
# user writes, as cauchy() makes it: a t with 1 df. NULL and an empty list pass.
read_prior_kind <- function(prior, argument) {
  if (is.null(prior) || is.list(prior) && length(prior) == 0L) return(prior)
  kinds <- prior_kinds[[argument]]
  refuse <- function(given)
    stop("'", argument, "' must be ", paste(kinds[-length(kinds)], collapse = ", "), ", ",
         kinds[length(kinds)], " or NULL; ", given, " was given", call. = FALSE)
  if (!is.list(prior)) refuse("a value that is not a prior")
  dist <- prior[["dist"]]
  if (!(is.character(dist) && length(dist) == 1L && dist %in% names(kinds))) {
    given <- if (is.character(dist) && length(dist) == 1L && !is.na(dist)) {
      constructor <- prior_constructor_name(prior)
      if (is.na(constructor)) paste0("a list with dist = \"", dist, "\"") else paste0(constructor, "()")
    } else "a list with no 'dist', the name of the prior,"
    refuse(given)
  }
  if (dist == "cauchy") {
    if (!all(is.na(prior$df) | prior$df %in% 1))
      stop("cauchy() has no df; for another df use student_t()", call. = FALSE)
    prior$dist <- "t"
    prior$df <- 1
  }
  prior
}

# Whether a prior's scale or df can be read: numbers above 0
is_positive_value <- function(x) is.numeric(x) && length(x) > 0L && isTRUE(all(x > 0))

# Whether a prior's location can be read: numbers, or the logical NA by which R
# writes a missing one
is_location_value <- function(x) is.numeric(x) || is.logical(x) && all(is.na(x))

# Refuses a value of a prior that is not a number, which a constructor passes
# on for some arguments and a list made by hand for all: 'location' may be
# missing, to be read as 0, and a scale must be positive. The prior on sigma
# takes one value of each argument, and its t distribution a positive df. A
# covariance prior's numbers are all positive; how many it takes depends on the
# group terms (refuse_covariance_prior_lengths), and its 'autoscale', one value
# or several, is refuse_covariance_autoscale()'s.
refuse_prior_values <- function(prior, argument) {
  if (length(prior) == 0L || !is.list(prior)) return(invisible(NULL))
  need <- function(met, field, what)
    if (!met) stop(prior_constructor_name(prior), "() needs ", what, " ",
                   prior_argument_name(prior, field), call. = FALSE)
  if (argument == "prior_covariance") {
    for (field in c("shape", "scale", "regularization", "concentration"))
      need(length(prior[[field]]) == 0L || is_positive_value(prior[[field]]), field, "a positive")
    return(invisible(NULL))
  }
  need(is.null(prior$location) || is_location_value(prior$location), "location", "a numeric")
  # a df of NA is read as 1, and the priors with no df hold NA
  need(is.null(prior$df) || is_location_value(prior$df), "df", "a numeric")
  for (field in c("scale", "global_df", "global_scale", "slab_df", "slab_scale"))
    need(is.null(prior[[field]]) || is_positive_value(prior[[field]]), field, "a positive")
  if (argument == "prior_aux") {
    for (field in c("location", "scale", "df")) if (length(prior[[field]]) > 1L)
      stop(prior_constructor_name(prior), "() has ", length(prior[[field]]), " values of ", field,
           "; 'prior_aux' takes 1", call. = FALSE)
    if (prior$dist == "t")
      need(length(prior$df) == 1L && (is.na(prior$df) || prior$df > 0), "df", "a positive")
  }
  if (!is.null(prior$autoscale) && !isTRUE(prior$autoscale) && !isFALSE(prior$autoscale))
    stop("'autoscale' of ", prior_constructor_name(prior), "() must be TRUE or FALSE", call. = FALSE)
}

# A prior's list with the numbers the fit reads where it has none: the scale,
# the location 0 and a t distribution's df of 1.
complete_prior <- function(prior, scale = if (identical(prior$dist, "product_normal")) 1 else 2.5) {
  # an empty list is a flat prior, as NULL is
  if (length(prior) == 0L || !is.list(prior)) return(prior)
  if (prior$dist %in% c("hs", "hs_plus")) {
    if (is.null(prior$slab_scale)) prior$slab_scale <- scale
    return(prior)
  }
  if (is.null(prior$scale)) prior$scale <- scale
  if (length(prior$location) == 0L) prior$location <- 0
  prior$location[is.na(prior$location)] <- 0
  if (identical(prior$dist, "t")) prior$df[is.na(prior$df)] <- 1
  prior
}

# The constructor a call writes to make a prior's list, by the list's 'dist';
# NA for a kind no constructor makes.
prior_constructor_name <- function(prior) {
  constructor <- c(t = "student_t", normal = "normal", hs = "hs", hs_plus = "hs_plus",
                   laplace = "laplace", lasso = "lasso", product_normal = "product_normal",
                   exponential = "exponential", decov = "decov", lkj = "lkj",
                   dirichlet = "dirichlet", R2 = "R2")[prior$dist]
  if (identical(prior$dist, "t") && length(prior$df) > 0L && isTRUE(all(prior$df == 1))) "cauchy" else unname(constructor)
}

# The covariance of the random effects takes rstanarm's decov() prior and no
# other: a list of another kind has none of the shape, scale, concentration
# or regularization the sampler reads, and would be read as the default.
refuse_covariance_prior_kind <- function(prior_covariance) {
  if (is.list(prior_covariance) && identical(prior_covariance$dist, "decov"))
    return(invisible(NULL))
  given <- if (is.list(prior_covariance) && is.character(prior_covariance$dist)) {
    constructor <- prior_constructor_name(prior_covariance)
    if (is.na(constructor)) paste0("a '", prior_covariance$dist, "' prior") else paste0(constructor, "()")
  } else {
    "a value that is not a prior"
  }
  stop("'prior_covariance' must be decov(), the prior of the random effects' covariance; ",
       given, " was given", call. = FALSE)
}

# Refuses an 'autoscale' that is not TRUE or FALSE, one value or several. A list
# with none, as rstanarm's decov() makes, passes.
refuse_covariance_autoscale <- function(prior_covariance) {
  autoscale <- prior_covariance$autoscale
  if (!is.null(autoscale) && (!is.logical(autoscale) || length(autoscale) == 0L || anyNA(autoscale)))
    stop("'autoscale' of decov() must be TRUE or FALSE", call. = FALSE)
}

# Refuses a decov() with a number of values that is neither one nor what the
# model's group terms take: of 'shape', 'scale' and 'autoscale' one for each
# term, and, of the terms with two or more columns, of 'regularization' one for
# each and of 'concentration' one for each column. The engine reads that many. A
# list with no 'autoscale' passes, and a model without group terms reads none.
refuse_covariance_prior_lengths <- function(prior_covariance, reTrms) {
  if (length(reTrms) == 0L) return(invisible())
  terms <- names(reTrms$Ztlist)
  by_column <- reTrms$diagonal
  terms[by_column] <- paste(unlist(reTrms$cnms[by_column]), "in", terms[by_column])
  p <- lengths(reTrms$cnms)
  wide <- p > 1L
  check <- function(fields, count, of, terms) for (field in fields) {
    n_values <- length(prior_covariance[[field]])
    if (n_values == 1L || n_values == count && count > 0L || field == "autoscale" && n_values == 0L) next
    stop("decov() has ", n_values, " values of ", field,
         if (count == 0L) ", which only a group term with two or more columns reads"
         else paste0(" for ", count, " ", of[1L + (count > 1L)], " (", paste(terms, collapse = ", "), ")"),
         "; give 1", if (count > 1L) paste0(" or ", count), call. = FALSE)
  }
  check(c("shape", "scale", "autoscale"), length(terms), c("group term", "group terms"), terms)
  check("regularization", sum(wide), paste(c("group term", "group terms"), "with two or more columns"), terms[wide])
  check("concentration", sum(p[wide]), c("column", "columns"), paste(p[wide], "in", terms[wide]))
}

# A student_t or cauchy coefficient is drawn as a Cornish-Fisher polynomial
# in a standard normal deviate, which approximates the t quantile only at df
# of 1 and above: below, the approximation's tails part from the t's, and
# below df of about 0.3245 the polynomial stops increasing and the prior
# folds back on itself. Checked on the list a constructor returns, so a
# list from rstanarm's constructors is held to the same bound. A df of NULL
# would reach the sampler as 0, and an NA one is read as 1. prior_aux takes
# the exact t density and is not limited.
refuse_low_df_prior <- function(prior) {
  if (is.list(prior) && identical(prior$dist, "t") &&
      (length(prior$df) == 0L || is.numeric(prior$df) && any(prior$df < 1, na.rm = TRUE)))
    stop("student_t() needs df of at least 1", call. = FALSE)
}

# The coefficient priors that shrink most coefficients toward their location
# and leave a few large
shrinkage_dists <- c("hs", "hs_plus", "laplace", "lasso", "product_normal")

# The argument of the prior's constructor that a field of its list holds:
# hs_plus() keeps its df1 as 'df' and its df2 as 'scale'.
prior_argument_name <- function(prior, field) {
  if (identical(prior$dist, "hs_plus") && field %in% c("df", "scale"))
    c(df = "df1", scale = "df2")[[field]]
  else field
}

# Refuses a shrinkage prior whose arguments it cannot take, whether a
# constructor or the user made the list: the sampler checks no value, and reads
# the first of several where the prior has one. A length that depends on the
# number of coefficients is refuse_prior_lengths()'s.
refuse_shrinkage_arguments <- function(prior) {
  if (!is.list(prior) || !isTRUE(prior$dist %in% shrinkage_dists)) return(invisible(NULL))
  need <- function(met, ...) if (!met) stop(prior$dist, "() needs ", ..., call. = FALSE)
  # one value for all the coefficients, or one for each
  need_positive <- function(field)
    need(is_positive_value(prior[[field]]), "a positive ", prior_argument_name(prior, field))
  need_one <- function(field)
    need(length(prior[[field]]) == 1L && is_positive_value(prior[[field]]), field, " to be one positive number")

  if (prior$dist %in% c("hs", "hs_plus")) {
    need_positive("df")
    if (prior$dist == "hs_plus") need_positive("scale")
    for (field in c("global_df", "global_scale", "slab_df")) need_one(field)
    # none is the default scale
    if (!is.null(prior$slab_scale)) need_one("slab_scale")
  } else {
    if (prior$dist == "lasso") need_one("df")
    if (prior$dist == "product_normal")
      need(is_positive_value(prior$df) && all(prior$df == round(prior$df)), "whole-number df of at least 1")
  }
}

# The sampler's log density is finite for no infinite argument but two, which
# are taken: the slab_scale of hs() and hs_plus(), and the df of a
# coefficient's student_t(), which is then the normal. An infinite scale is a
# flat prior, whose spelling is NULL. 'argument' is the one of stan4bart() that
# holds the prior.
refuse_infinite_arguments <- function(prior, argument) {
  if (!is.list(prior) || !is.character(prior$dist)) return(invisible(NULL))
  fields <- c("location", "scale", "global_df", "global_scale", "slab_df",
              if (argument != "prior" || prior$dist != "t") "df",
              if (argument == "prior_covariance") c("shape", "regularization", "concentration"))
  for (field in intersect(fields, names(prior))) if (is.numeric(prior[[field]]) && any(is.infinite(prior[[field]])))
    stop(prior_constructor_name(prior), "() needs a finite ", prior_argument_name(prior, field),
         if (field == "scale" && prior$dist != "hs_plus" && argument != "prior_covariance")
           paste0("; for a flat prior use ", argument, " = NULL"),
         call. = FALSE)
  # exponential() keeps 1 / rate as its scale
  if (prior$dist == "exponential" && isTRUE(prior$scale == 0))
    stop("exponential() needs a finite rate", call. = FALSE)
}

# Refuses a coefficient prior with a number of values that is neither one nor
# one for each coefficient.
refuse_prior_lengths <- function(prior, n_coefs) {
  for (field in intersect(c("location", "scale", "df"), names(prior))) {
    n_values <- length(prior[[field]])
    if (n_values > 1L && n_values != n_coefs)
      stop(prior_constructor_name(prior), "() has ", n_values, " values of ", prior_argument_name(prior, field),
           " for ", n_coefs, if (n_coefs == 1L) " coefficient" else " coefficients", "; give 1",
           if (n_coefs > 1L) paste0(" or ", n_coefs), call. = FALSE)
  }
}
