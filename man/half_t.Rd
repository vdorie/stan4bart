\name{half_t}
\alias{half_t}
\title{Half-t Prior on mvbart's Error Covariance}
\description{
  The default prior on the error covariance of \code{\link{mvbart}}, that of
  Huang and Wand (2013): each error standard deviation is half-\eqn{t}, and at
  \code{df = 2} each error correlation is uniform on \eqn{(-1, 1)}. Written as
  the \code{prior} argument of \code{mvbart}, where it is read with nothing
  attached.
}
\usage{
half_t(df = 2, quant = 0.9)
}
\arguments{
  \item{df}{a positive number; the degrees of freedom of each error standard
  deviation's half-\eqn{t} prior.}
  \item{quant}{a probability; the prior probability that each error standard
  deviation lies below the outcome's \code{sigest}, which sets its scale as
  \code{\link[dbarts]{bart}} sets that of its prior on \eqn{\sigma}.}
}
\details{
  With \eqn{\nu} = \code{df} and \eqn{q} outcomes,
  \deqn{\Sigma \mid a \sim \mathrm{IW}(\nu + q - 1,\ 2\nu\,
    \mathrm{diag}(1/a_1, \ldots, 1/a_q)), \quad
    a_k \sim \mathrm{IG}(1/2, 1/A_k^2),}{Sigma | a ~ IW(df + q - 1, 2 df
    diag(1 / a)), a_k ~ IG(1/2, 1 / A_k^2),}
  with \eqn{A_k} = \code{sigest / qt((1 + quant) / 2, df)}. \code{prior = NULL}
  is \code{half_t()}. See \code{\link{mvbart}}, Details, for the prior's
  properties and how it compares with \code{\link{inv_wishart}}.
}
\value{
  A list with elements \code{dist} (\code{"half_t"}), \code{df} and
  \code{quant}.
}
\references{
  Huang, A. and Wand, M. P. (2013). Simple marginally noninformative prior
  distributions for covariance matrices. \emph{Bayesian Analysis}
  \bold{8}(2), 439--452.
}
\seealso{
  \code{\link{mvbart}}, \code{\link{inv_wishart}}
}
\examples{
set.seed(99)
n <- 100L
x <- matrix(runif(n * 2L), n, 2L, dimnames = list(NULL, c("x1", "x2")))
df <- data.frame(y1 = 2 * x[, 1L] + rnorm(n), y2 = x[, 2L] + rnorm(n), x)
fit <- mvbart(cbind(y1, y2) ~ x1 + x2, data = df, prior = half_t(df = 3),
              n.samples = 100L, n.burn = 50L, n.chains = 1L, n.trees = 25L,
              seed = 1L)
fit$prior$A
}
\keyword{models}
