\name{print.stan4bartFit}

\alias{print.stan4bartFit}
\alias{summary.stan4bartFit}
\alias{print.summary.stan4bartFit}

\title{Print and Summarize stan4bart Model Fits}
\description{
  Print a brief description of a fitted model, or compute and print a short
  summary of it. Both show the priors the fit used, and say so when the parametric sampler took many steps per
  draw.
}
\usage{
\method{print}{stan4bartFit}(x, \dots)

\method{summary}{stan4bartFit}(object, \dots)

\method{print}{summary.stan4bartFit}(x, \dots)
}
\arguments{
  \item{x, object}{a fitted model resulting from a call to
  \code{\link{stan4bart}}, or for \code{print.summary.stan4bartFit}, the
  result of a call to \code{summary} on one.}
  \item{\dots}{unused, but provided to match the signatures of other
  generics.}
}
\details{
  Both \code{print} and \code{summary} show the prior on the coefficients,
  the one on \code{sigma}, and the one on the covariance of each group term's
  effects. Where the scale came from the data, a second line
  gives the scale used, for each predictor, and what it was made from;
  a fit with more than five shows the first five, and the rest are in
  \code{object$prior} (see \code{\link{stan4bart}}). The prior on \code{sigma}
  is cut off at zero, and the line says so: \code{normal(0, 1)} shows as
  \code{half-normal(scale = 1)}, and \code{normal(5, 1)} as
  \code{normal(location = 5, scale = 1), cut off below 0}. For a group term, the second
  line gives each predictor as the prior read it: \code{(age - 45.2) / 10.3} is
  \code{age} from its mean and over its standard deviation. A predictor that is not
  on that line was read as it is. \code{diag(x | g)}, whose columns each have
  a prior, shows them together.

  Both \code{print} and \code{summary} examine
  \code{object$adaptation$mean_leapfrog}, the mean number of leapfrog
  (gradient evaluation) steps per transition during the sampling phase, per
  chain (see \code{\link{stan4bart}}). When the largest per-chain value
  exceeds 30, a one-line message is issued: \dQuote{The parametric sampler took
  many steps per draw (mean \dots). The posterior may be hard to sample; check
  the R-hat values in summary().} Most fits stay well under this value. One
  above it either had too little \code{warmup}, less than roughly 100 for large
  fits with many random-effect levels, or has a posterior that takes small
  steps. No message is issued for a fit with no adaptation record, e.g. one run
  with \code{warmup = 0}, nor under the priors \code{hs}, \code{hs_plus},
  \code{lasso} and \code{product_normal}, where more than 30 steps can go
  with good mixing.

  \code{summary} additionally returns an object of class
  \code{summary.stan4bartFit}, printed by \code{print.summary.stan4bartFit},
  giving the formula, family, chain/sample counts, priors, the per-chain warmup
  and sampling mean leapfrog counts, and the fit's R-hats, which are the
  numbers of the mixing check (see \dQuote{Mixing check} in
  \code{\link{stan4bart}}): one compact line such as
  \code{R-hat: sigma 1.00, g sd 1.01, fit 1.00, x1 coef 1.00}, broken between
  quantities when long, each value as it is, with no star, bar or note, and \code{NA: could not be checked}, with the reason
  when a computation failed, when a value is \code{NA}. \code{print} is
  unchanged.

  R-hat compares each chain's spread with the spread of the chains pooled, so
  a value above 1 says the chains disagree, not that pooling them is wrong. At
  the defaults BART's chains routinely disagree on \code{sigma}, on the
  standard deviations of the random effects, on the in-sample error and on a
  single row's prediction, so values above 1 there are expected, and no
  single bar says whether a fit is usable. Averaged estimands, such as the
  mean prediction over a subgroup or a contrast between two subgroups, mix far
  better, so read R-hat on the estimand you report. A coefficient you report is
  such an estimand: a value well above 1 says that its chains disagree.
  \sQuote{Tuning the sampler} in \code{\link{stan4bart}} says what to change
  then. \code{extract} with
  \code{combine_chains = FALSE} gives each chain's draws of the expected
  value; the example computes R-hat of a contrast of subgroup means with them
  and \code{dbarts::rhat}. Call both with the \code{dbarts::} prefix, as
  other packages export functions of the same names (see
  \code{\link[dbarts]{rhat}}).
}
\value{
  \code{print.stan4bartFit} and \code{print.summary.stan4bartFit} return
  their argument, invisibly.

  \code{summary.stan4bartFit} returns a list of class
  \code{summary.stan4bartFit}, printed by \code{print.summary.stan4bartFit}.
}
\author{
  Vincent Dorie: \email{vdorie@gmail.com}.
}
\seealso{
  \code{\link{stan4bart}}
}
\examples{
\donttest{
# R-hat of the estimand reported: the difference between the mean expected
# value of two subgroups, one value per draw and chain
set.seed(1)
n <- 200L
df <- data.frame(g = sample(10L, n, replace = TRUE), x1 = rnorm(n),
                 xb = runif(n))
df$y <- 3 * sin(pi * df$xb) + df$x1 + rnorm(df$g[1:10])[df$g] + rnorm(n)

fit <- stan4bart(y ~ x1 + bart(xb) + (1 | g), df, chains = 2L, iter = 300L,
                 warmup = 150L, verbose = -1, bart_args = list(n.trees = 25L))
summary(fit)

# observations by samples by chains
ev <- dbarts::extract(fit, "ev", combine_chains = FALSE)
group <- df$xb > 0.5
contrast <- apply(ev[group, , , drop = FALSE], 2:3, mean) -
  apply(ev[!group, , , drop = FALSE], 2:3, mean)
dbarts::rhat(contrast) # rhat() takes iterations by chains
}
}
