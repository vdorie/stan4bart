# The parametric part's arguments: the priors and QR, as rstanarm spells them,
# and the sampler's adapt_delta and init_r. Each is read off the call, so a
# prior constructor written in one resolves with nothing attached.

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
# bound; 'values' holds the plain ones the call supplied, QR, init_r and
# adapt_delta, as their values. Returns what the fit reads: prior, prior_aux,
# prior_covariance, QR, init_r, adapt_delta, and the two internal switches. An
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
    prior_aux = if (given("prior_aux")) read("prior_aux") else exponential(autoscale = TRUE),
    prior_covariance = if (given("prior_covariance")) read("prior_covariance") else decov(),
    QR = if (given("QR")) read("QR") else FALSE,
    init_r = if (given("init_r")) read("init_r") else 2.0,
    adapt_delta = if (given("adapt_delta")) read("adapt_delta") else NULL)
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
  refuse_low_df_prior(result$prior)
  refuse_covariance_prior_kind(result$prior_covariance)
  result
}

# The covariance of the random effects takes rstanarm's decov() prior and no
# other: a list of another kind has none of the shape, scale, concentration
# or regularization the sampler reads, and would be read as the default.
refuse_covariance_prior_kind <- function(prior_covariance) {
  if (is.list(prior_covariance) && identical(prior_covariance$dist, "decov"))
    return(invisible(NULL))
  given <- if (is.list(prior_covariance) && is.character(prior_covariance$dist)) {
    dist <- prior_covariance$dist
    constructor <- c(t = "student_t", normal = "normal", hs = "hs", hs_plus = "hs_plus",
                     laplace = "laplace", lasso = "lasso", product_normal = "product_normal",
                     exponential = "exponential", lkj = "lkj", dirichlet = "dirichlet",
                     R2 = "R2")[dist]
    if (identical(dist, "t") && isTRUE(all(prior_covariance$df == 1))) constructor <- "cauchy"
    if (is.na(constructor)) paste0("a '", dist, "' prior") else paste0(constructor, "()")
  } else {
    "a value that is not a prior"
  }
  stop("'prior_covariance' must be decov(), the prior of the random effects' covariance; ",
       given, " was given", call. = FALSE)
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
