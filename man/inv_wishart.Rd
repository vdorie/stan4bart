\name{inv_wishart}
\alias{inv_wishart}
\title{Inverse-Wishart Prior on mvbart's Error Covariance}
\description{
  An inverse-Wishart prior on the error covariance of \code{\link{mvbart}}
  under which each error variance has \code{\link[dbarts]{bart}}'s prior on
  \eqn{\sigma^2}, so that with one outcome it would be that prior exactly.
  Written as the \code{prior} argument of \code{mvbart}, where it is read with
  nothing attached.
}
\usage{
inv_wishart(df = 3, quant = 0.9)
}
\arguments{
  \item{df}{a positive number; the degrees of freedom of each error
  variance's scaled inverse chi-square prior, \code{bart}'s \code{sigdf}.}
  \item{quant}{a probability; the prior probability that each error standard
  deviation lies below the outcome's \code{sigest}, \code{bart}'s
  \code{sigquant}.}
}
\details{
  With \eqn{\nu} = \code{df}, \eqn{q} outcomes and \eqn{s_k} outcome
  \eqn{k}'s \code{sigest},
  \deqn{\Sigma \sim \mathrm{IW}(\nu + q - 1,\ c\, \mathrm{diag}(s_1^2,
    \ldots, s_q^2)), \quad c = F^{-1}_{\chi^2_\nu}(1 - \mathit{quant}).}{
    Sigma ~ IW(df + q - 1, c diag(s_1^2, ..., s_q^2)), c = qchisq(1 - quant, df).}
  Each error correlation has density proportional to
  \eqn{(1 - r^2)^{(\nu - 2) / 2}}{(1 - r^2)^((df - 2) / 2)}. The package
  authors recommend it over the default, \code{\link{half_t}}, from their own
  simulations; see \code{\link{mvbart}}, Details, for that recommendation and
  its limit.
}
\value{
  A list with elements \code{dist} (\code{"inv_wishart"}), \code{df} and
  \code{quant}.
}
\references{
  Barnard, J., McCulloch, R. and Meng, X.-L. (2000). Modeling covariance
  matrices in terms of standard deviations and correlations, with
  application to shrinkage. \emph{Statistica Sinica} \bold{10}(4),
  1281--1311.
}
\seealso{
  \code{\link{mvbart}}, \code{\link{half_t}}
}
\examples{
set.seed(99)
n <- 100L
x <- matrix(runif(n * 2L), n, 2L, dimnames = list(NULL, c("x1", "x2")))
df <- data.frame(y1 = 2 * x[, 1L] + rnorm(n), y2 = x[, 2L] + rnorm(n), x)
fit <- mvbart(cbind(y1, y2) ~ x1 + x2, data = df, prior = inv_wishart(),
              n.samples = 100L, n.burn = 50L, n.chains = 1L, n.trees = 25L,
              seed = 1L)
fit$prior$scale
}
\keyword{models}
