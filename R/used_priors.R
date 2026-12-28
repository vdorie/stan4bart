# The priors a fit used, kept in the fit and shown by print() and summary().

# The priors on the coefficients, 'prior', on sigma, 'prior_aux', and on the
# covariances of the group effects, 'prior_covariance', read off
# the resolved arguments once their scales are those the sampler takes. Each is
# its constructor's list, or one of dist "flat". An autoscaled one adds 'sd_y',
# for a continuous response, and each scale the data changed, by its name behind
# 'adjusted_': the one each coefficient's prior has in the units of the data, by
# predictor, or under QR by rotated predictor. Under QR 'prior' says so by a
# 'QR' of TRUE. A model without coefficients has a 'prior' that is NULL, an
# entry all the same: without one, fit$prior would complete to 'prior_aux'. A
# model without sigma has no 'prior_aux', and one without group terms no
# 'prior_covariance'.
used_priors <- function(stan_args, ss, x, group, group_readings)
{
  used <- function(prior, adjusted) {
    if (length(prior) == 0L) return(list(dist = "flat"))
    prior[c("default", "version", "autoscale_given")] <- NULL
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
  if (length(group_readings) > 0L)
    result$prior_covariance <- used_covariance_prior(stan_args$prior_covariance, group, group_readings)
  result
}

# A covariance prior's list with what each term's prior read its columns from
# and over: 'predictor_center' and 'predictor_scale', lists by term of values by
# column, 0 and 1 for one read as it is.
used_covariance_prior <- function(prior, group, group_readings)
{
  by_term <- function(field)
    setNames(Map(function(reading, names) setNames(reading[[field]], names), group_readings, group$cnms),
             names(group$Ztlist))
  prior$predictor_center <- by_term("from")
  prior$predictor_scale <- by_term("unit")
  # which of these are single columns of a diag() term, if any
  if (any(group$diagonal)) prior$diagonal <- group$diagonal
  prior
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
# for each scale the data changed, with how. The prior on sigma is one of a
# positive number, which a constructor's name alone does not say.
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

  half <- cut <- FALSE
  if (of == "sigma" && "location" %in% fields) {
    half <- all(prior$location == 0)
    cut <- !half
  }
  arguments <- vapply(if (half) setdiff(fields, "location") else fields, function(field)
    paste(name_of(field), "=", format_values(shown(field, prior[[field]]))), "")
  if (isTRUE(prior$autoscale)) arguments <- c(arguments, "autoscale = TRUE")
  call <- paste0(head, if (half) "half-", constructor, "(", paste(arguments, collapse = ", "), ")",
                 if (cut) ", cut off below 0")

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

# The lines that show the covariance prior: for each group term the call that
# gives its prior, by the arguments the term reads, and the predictors as that
# prior read them. diag(x | g) has a prior for each column, shown as one call.
# A term of one column has no use for a regularization or a concentration, nor
# one that is an intercept alone for an autoscale. A predictor whose mean or sd
# is 0 or 1 up to rounding shows as read from or over just that.
format_covariance_prior <- function(prior)
{
  p <- lengths(prior$predictor_scale)
  t <- length(p)
  first <- cumsum(c(0L, ifelse(p > 1L, p, 0L)))
  # the columns of one diag() term follow each other under the term's name
  by_column <- prior$diagonal %ORifNULL% logical(t)
  starts <- !(by_column & duplicated(names(p)))
  lines <- lapply(split(seq_len(t), cumsum(starts)), function(columns) {
    i <- columns[1L]
    values <- list(shape = rep_len(prior$shape, t)[columns], scale = rep_len(prior$scale, t)[columns])
    if (p[i] > 1L)
      values <- c(list(regularization = rep_len(prior$regularization, sum(p > 1L))[sum(p[seq_len(i)] > 1L)],
                       concentration = rep_len(prior$concentration, first[t + 1L])[first[i] + seq_len(p[i])]), values)
    arguments <- paste(names(values), "=", vapply(values, format_values, ""))
    center <- unlist(unname(prior$predictor_center[columns]))
    scale <- unlist(unname(prior$predictor_scale[columns]))
    center[abs(center) <= 1e-12 * scale] <- 0
    scale[abs(scale - 1) <= 1e-12] <- 1
    scaled <- columns[!(p[columns] == 1L & names(scale)[seq_along(columns)] == "(Intercept)")]
    if (length(scaled) > 0L)
      arguments <- c(arguments, paste("autoscale =", format_values(rep_len(prior$autoscale, t)[scaled])))
    number <- function(x) vapply(x, format, "", digits = 3L)
    read <- ifelse(center == 0, names(center),
                   paste0("(", names(center), ifelse(center < 0, " + ", " - "), number(abs(center)), ")"))
    read <- paste0(read, ifelse(scale == 1, "", paste0(" / ", number(scale))))[center != 0 | scale != 1]
    if (length(read) > 5L) read <- c(read[1:5], paste("and", length(read) - 5L, "more"))
    term <- if (by_column[i]) paste("each column of", names(p)[i]) else paste0("(", names(p)[i], ")")
    c(paste0("prior on ", term, ": decov(", paste(arguments, collapse = ", "), ")"),
      if (length(read) > 0L) paste0("  predictors used: ", paste(read, collapse = ", ")))
  })
  unlist(lines, use.names = FALSE)
}

format_priors <- function(fit)
  c(format_prior(fit[["prior"]], "coefficients"), format_prior(fit[["prior_aux"]], "sigma"),
    format_covariance_prior(fit[["prior_covariance"]]))
