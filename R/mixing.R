# End-of-fit mixing check. The split rank-normalized R-hat of Vehtari, Gelman,
# Simpson, Carpenter and Buerkner (2021), as posterior::rhat computes it, of
# the few quantities a fit is judged by: sigma, each fixed coefficient, each
# grouping factor's standard deviations, and the in-sample RMSE of the expected
# value. Group effects are many, so they are not checked. A fit with a BART
# component has no fixed intercept.

# Each chain cut in two, the middle draw of an odd length dropped.
split_halves <- function(x)
{
  n <- nrow(x)
  h <- n %/% 2L
  cbind(x[seq_len(h), , drop = FALSE], x[seq.int(n - h + 1L, n), , drop = FALSE])
}

# Plain R-hat of the columns of x, each a chain.
plain_rhat <- function(x)
{
  n <- nrow(x)
  w <- mean(apply(x, 2L, var))
  sqrt((n * var(colMeans(x)) / w + n - 1) / n)
}

normal_scores <- function(x)
{
  z <- qnorm((rank(x, ties.method = "average") - 3 / 8) / (length(x) + 1 / 4))
  dim(z) <- dim(x)
  z
}

# Split rank-normalized R-hat of a draws-by-chains matrix: the larger of the
# bulk value and the value for the draws folded about their median. NA when
# the draws cannot be compared: a missing or infinite value, a constant
# quantity, or fewer than four draws per chain.
split_rhat <- function(x)
{
  x <- as.matrix(x)
  if (nrow(x) < 4L || !all(is.finite(x)) || max(x) - min(x) < .Machine$double.eps)
    return(NA_real_)
  result <- max(plain_rhat(normal_scores(split_halves(x))),
                plain_rhat(normal_scores(split_halves(abs(x - median(x))))))
  # a folded column that is constant has no within-chain variance: 0 / 0
  if (is.nan(result)) NA_real_ else result
}

# split_rhat of 'draws', evaluated here: NA with the error's message as its
# "reason" attribute where computing the draws or the R-hat fails, as for want
# of memory, so a check never loses a fit (mvbart's).
guarded_rhat <- function(draws)
  tryCatch(split_rhat(draws),
           error = function(e) structure(NA_real_, reason = conditionMessage(e)))

# Sets result[name] to a guarded R-hat, keeping the reason of a failure in the
# "reasons" attribute of the vector.
set_rhat <- function(result, name, rhat)
{
  result[name] <- rhat
  if (!is.null(attr(rhat, "reason")))
    attr(result, "reasons") <- c(attr(result, "reasons"), structure(attr(rhat, "reason"), names = name))
  result
}

# Named vector of the R-hats of a fit's checked quantities: "sigma" unless
# the response is binary, "<factor> sd" per grouping factor (with the predictor
# appended for a factor with several, over all of its terms), "fit", the
# per-draw weighted in-sample RMSE the sampling loop took, and last, since they
# can be many, "<column> coef" per fixed coefficient. A fit made with
# keep_fits = FALSE keeps the draws of sigma, the coefficients and the
# covariance factor for it.
fit_mixing <- function(object)
{
  result <- numeric()
  draws <- object$parametric %ORifNULL% object$kept_pars
  parameters <- as.character(dimnames(draws)[[1L]])
  if ("aux.1" %in% parameters)
    result["sigma"] <- split_rhat(extract(object, "sigma", combine_chains = FALSE))

  if (any(startsWith(parameters, "theta_L."))) {
    Sigmas <- extract(object, "Sigma", combine_chains = FALSE)
    cnms <- object$reTrms$cnms
    groups <- names(written_group_terms(object$reTrms))
    for (j in seq_along(Sigmas)) {
      Sigma <- Sigmas[[j]]
      group <- groups[j]
      several <- sum(lengths(cnms[names(cnms) == group])) > 1L
      for (k in seq_len(dim(Sigma)[1L])) {
        label <- paste0(group, " sd", if (several) paste0(" ", rownames(Sigma)[k]))
        result[label] <- split_rhat(matrix(sqrt(Sigma[k, k, , ]), dim(Sigma)[3L], dim(Sigma)[4L]))
      }
    }
  }

  if (!is.null(object$fit_rmse))
    result["fit"] <- split_rhat(object$fit_rmse)

  coefficients <- grep("^(beta|gamma)\\.", parameters)
  for (i in seq_along(coefficients))
    result[paste(colnames(object$X)[i], "coef")] <-
      split_rhat(matrix(draws[coefficients[i], , ], dim(draws)[2L]))
  result
}

# The R-hats of a summary, each quantity followed by its value as it is, broken
# between quantities where the line would pass 'width', and the line that says
# what an NA says.
format_mixing <- function(mixing, width = getOption("width"))
{
  values <- ifelse(is.na(mixing), "NA", formatC(mixing, digits = 2L, format = "f"))
  items <- paste0(names(mixing), " ", values, rep(c(",", ""), c(length(mixing) - 1L, 1L)))
  lines <- paste("R-hat:", items[1L])
  for (item in items[-1L]) {
    last <- length(lines)
    if (nchar(lines[last], "width") + 1L + nchar(item, "width") < width)
      lines[last] <- paste(lines[last], item)
    else
      lines <- c(lines, paste0("  ", item))
  }
  c(lines,
    if (anyNA(mixing))
      paste0("NA: could not be checked",
             if (length(reasons <- unique(attr(mixing, "reasons"))))
               paste0(" (", paste(reasons, collapse = "; "), ")")))
}

# The R-hats of an mvbart fit: each outcome's residual standard deviation (the
# square root of the covariance diagonal) and its in-sample RMSE, the forest's
# fit against the response, per draw.
mvbart_mixing <- function(Sigma, train, y, outcome_names)
{
  q <- length(outcome_names)
  d <- dim(Sigma)[3L:4L]
  result <- numeric()
  for (k in seq_len(q))
    result <- set_rhat(result, paste(outcome_names[k], "sd"),
                       guarded_rhat(matrix(sqrt(Sigma[k, k, , ]), d[1L], d[2L])))
  for (k in seq_len(q))
    result <- set_rhat(result, paste(outcome_names[k], "fit"), guarded_rhat({
      resid <- train[, k, , ] - y[, k]
      dim(resid) <- c(nrow(y), prod(d))
      matrix(sqrt(colMeans(resid^2)), d[1L], d[2L])
    }))
  result
}
