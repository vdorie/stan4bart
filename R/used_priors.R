# The priors a fit used, kept in the fit and shown by print() and summary().

# The priors on the coefficients, 'prior', and on sigma, 'prior_aux', read off
# the resolved arguments once their scales are those the sampler takes. Each is
# its constructor's list, or one of dist "flat". An autoscaled one adds 'sd_y',
# for a continuous response, and each scale the data changed, by its name behind
# 'adjusted_': the one each coefficient's prior has in the units of the data, by
# predictor, or under QR by rotated predictor. Under QR 'prior' says so by a
# 'QR' of TRUE. A model without coefficients has a 'prior' that is NULL, an
# entry all the same: without one, fit$prior would complete to 'prior_aux'. A
# model without sigma has no 'prior_aux'.
used_priors <- function(stan_args, ss, x)
{
  used <- function(prior, adjusted) {
    if (length(prior) == 0L) return(list(dist = "flat"))
    prior[c("default", "version")] <- NULL
    if (isTRUE(prior$autoscale)) {
      if (!is.null(ss)) prior$sd_y <- ss
      prior[paste0("adjusted_", names(adjusted))] <- adjusted
    }
    prior
  }
  # each coefficient's scale, times one number, which may have come as a matrix
  by_coef <- function(multiple = 1) {
    scale <- as.vector(multiple) * as.vector(stan_args$prior_scale)
    if (stan_args$QR) scale else setNames(scale, colnames(x))
  }

  result <- list(prior = NULL)
  if (ncol(x) > 0L)
    result$prior <- used(stan_args$prior,
      if (isTRUE(stan_args$prior$dist %in% c("hs", "hs_plus")))
        list(global_scale = by_coef(stan_args$global_prior_scale),
             slab_scale = by_coef(stan_args$slab_scale))
      else list(scale = by_coef()))
  if (stan_args$QR && !is.null(result$prior)) result$prior$QR <- TRUE
  if (!is.null(ss))
    result$prior_aux <- used(stan_args$prior_aux, list(scale = as.vector(stan_args$prior_scale_for_aux)))
  result
}

# Values as an argument is written, or, where they have names, listed by them:
# one where all are equal, and at most five.
format_values <- function(x, digits = 4L)
{
  if (length(unique(x)) == 1L) x <- x[[1L]]
  more <- length(x) - 5L
  shown <- vapply(x[seq_len(min(length(x), 5L))], format, "", digits = digits)
  if (!is.null(names(x)))
    paste(c(paste(names(shown), shown), if (more > 0L) paste("and", more, "more")), collapse = ", ")
  else if (length(x) > 1L) paste0("c(", paste(c(shown, if (more > 0L) "..."), collapse = ", "), ")")
  else shown
}

# The lines that show one of used_priors(): the call that gives it, and a line
# for each scale the data changed, with how.
format_prior <- function(prior, of)
{
  if (is.null(prior)) return(character())
  head <- paste0("prior on ", of, if (isTRUE(prior$QR)) " of the rotated predictors (QR)", ": ")
  if (prior$dist == "flat") return(paste0(head, "flat"))

  constructor <- prior_constructor_name(prior)
  slab <- c("global_df", "global_scale", "slab_df", "slab_scale")
  fields <- switch(constructor,
    normal = , cauchy = , laplace = c("location", "scale"),
    student_t = , lasso = , product_normal = c("df", "location", "scale"),
    hs = c("df", slab),
    hs_plus = c("df", "scale", slab),
    exponential = "scale")
  # exponential() keeps 1 / rate as its scale
  shown <- function(field, value) if (constructor == "exponential") 1 / value else value
  name_of <- function(field) if (constructor == "exponential") "rate" else prior_argument_name(prior, field)

  arguments <- vapply(fields, function(field)
    paste(name_of(field), "=", format_values(shown(field, prior[[field]]))), "")
  if (isTRUE(prior$autoscale)) arguments <- c(arguments, "autoscale = TRUE")
  call <- paste0(head, constructor, "(", paste(arguments, collapse = ", "), ")")

  # the coefficients' own predictors, which a rotation or sigma has not
  over_x <- function(adjusted) if (!is.null(names(adjusted))) " / sd(x)"
  lines <- character()
  for (field in fields) {
    adjusted <- prior[[paste0("adjusted_", field)]]
    # the global scale is a multiple of sigma, so of the response's units already
    sd_y <- if (field != "global_scale") prior$sd_y
    if (is.null(adjusted) || is.null(c(sd_y, over_x(adjusted))) || any(is.infinite(adjusted))) next
    rule <- if (constructor == "exponential") "rate / sd(y)"
            else if (constructor == "product_normal")
              paste0("scale * (", if (is.null(sd_y)) "1" else "sd(y)", over_x(adjusted), ")^(1 / df)")
            else paste0(field, if (!is.null(sd_y)) " * sd(y)", over_x(adjusted))
    lines <- c(lines, paste0("  ", name_of(field), " used: ", format_values(shown(field, adjusted), 3L), " (", rule,
                             if (!is.null(sd_y)) paste0(", sd(y) = ", format(sd_y, digits = 3L)), ")"))
  }
  c(call, lines)
}

format_priors <- function(fit)
  c(format_prior(fit[["prior"]], "coefficients"), format_prior(fit[["prior_aux"]], "sigma"))
