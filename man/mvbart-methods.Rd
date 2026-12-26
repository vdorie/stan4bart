\name{mvbart-generics}

\alias{mvbart-generics}
\alias{extract.mvbartFit}
\alias{fitted.mvbartFit}
\alias{residuals.mvbartFit}
\alias{predict.mvbartFit}

\title{Generic Functions for mvbart Model Fits}
\description{
  Draws, posterior means, residuals and predictions from a model fitted by
  \code{\link{mvbart}}.
}
\usage{
\method{extract}{mvbartFit}(
  object,
  type = c("ev", "ppd", "sigma", "Sigma", "cor", "varcount", "trees"),
  sample = c("train", "test"),
  combine_chains = TRUE,
  \dots)

\method{fitted}{mvbartFit}(
  object,
  type = c("ev", "ppd", "sigma", "Sigma", "cor", "varcount"),
  sample = c("train", "test"),
  \dots)

\method{residuals}{mvbartFit}(object, \dots)

\method{predict}{mvbartFit}(
  object, newdata,
  type = c("ev", "ppd"),
  combine_chains = TRUE,
  na.action = dbarts::na.keepPredictors,
  \dots)
}
\arguments{
  \item{object}{a fitted model resulting from a call to \code{\link{mvbart}}.}
  \item{type}{a character string; one of the options listed below.}
  \item{sample}{one of \code{"train"} or \code{"test"}: the rows the fit kept,
  or those of the \code{test} argument it was given.}
  \item{combine_chains}{logical; if \code{TRUE}, the chains' draws are stacked
  into one dimension, the first chain's first; if \code{FALSE}, draws and
  chains are the last two dimensions.}
  \item{newdata}{a data frame of predictors at which to predict. It is framed as
  the training rows were, with the fit's factor levels. A variable of the formula
  that is not a column of the fit's data is read from the new rows if they have
  a column of its name. If they do not, a variable with one value for all rows,
  as \code{k} in \code{I(x * k)}, and a table that a column indexes, as in
  \code{tab[g]}, keep their values from the fit. A variable with one value for
  each training row has none for new rows, however many there are, so
  \code{predict} stops and names it: add it to \code{newdata} as a column, or
  use \code{fitted} for the training rows.}
  \item{na.action}{a function handling missing values in \code{newdata}. The
  default, \code{\link[dbarts]{na.keepPredictors}}, keeps every row: a missing
  value is predicted in a column that had missing values in the training rows,
  and refused, naming the column, in one that had none. \code{\link{na.omit}}
  drops every row with a missing value; \code{\link{na.exclude}} drops it for
  prediction and returns it as a row of \code{NA}, as \code{predict} does for
  \code{\link[dbarts]{bart}} fits.}
  \item{\dots}{for \code{extract(type = "trees")}, \code{chainNums},
  \code{sampleNums} and \code{treeNums} select chains, draws and trees, as in
  \code{\link[dbarts:dbartsSampler-class]{getTrees}}; otherwise unused, and
  ignored with a warning.}
}
\details{
  \code{extract} returns draws on the training or test rows, \code{fitted}
  averages them, and \code{predict} evaluates the kept trees at new rows.
  \code{predict} at new rows and \code{extract(type = "trees")} require the
  model to have been fit with \code{bart_args = list(keepTrees = TRUE)};
  without \code{newdata}, \code{predict} is \code{extract}.

  \subsection{Return type}{
    The type argument accepts:
    \itemize{
      \item \code{"ev"} - each outcome's expected value, the draws of
      \eqn{f_k(x)}
      \item \code{"ppd"} - draws from the posterior predictive distribution:
      each draw of \code{"ev"} plus, per row, one draw from
      \eqn{\mathrm{N}_q(0, \Sigma)}{N_q(0, Sigma)} at the same draw's
      \eqn{\Sigma}, so the outcomes' noise is correlated as the model says
      \item \code{"sigma"} - each outcome's error standard deviation, the
      square root of the diagonal of \eqn{\Sigma}
      \item \code{"Sigma"} - the error covariance matrix
      \item \code{"cor"} - the error correlation matrix
      \item \code{"varcount"} - the number of splits on each predictor in each
      outcome's trees
      \item \code{"trees"} - a data frame of flattened trees whose first columns
      are \code{outcome} and \code{chain}, the chain present at one chain
      too, followed by the columns of
      \code{\link[dbarts:dbartsSampler-class]{getTrees}}; see the subsection
      on extracted trees in \code{\link[dbarts]{bart}}
    }
  }
}
\value{
  With \code{combine_chains = TRUE}, \code{extract} and \code{predict} return
  arrays of dimensions observations \eqn{\times}{x} outcomes \eqn{\times}{x}
  draws for \code{"ev"} and \code{"ppd"}, outcomes \eqn{\times}{x} draws for
  \code{"sigma"}, outcomes \eqn{\times}{x} outcomes \eqn{\times}{x} draws for
  \code{"Sigma"} and \code{"cor"}, and predictors \eqn{\times}{x} outcomes
  \eqn{\times}{x} draws for \code{"varcount"}, where draws number
  \code{n.samples * n.chains}. With \code{combine_chains = FALSE} the last
  dimension is \code{n.samples}, followed by one of \code{n.chains}.

  \code{fitted} returns the posterior mean of the matching \code{extract},
  averaged over draws last: an observations \eqn{\times}{x} outcomes matrix
  for \code{"ev"} and \code{"ppd"}, a named vector for \code{"sigma"}, a matrix
  otherwise. The mean correlation is the mean of each draw's correlation,
  not the correlation of the mean covariance. On the training rows, a row the
  fit's \code{na.action} dropped and recorded, as the default
  \code{\link[dbarts]{na.keepPredictors}} records a row missing an outcome, is
  returned as a row of \code{NA}.

  \code{residuals} returns the response less \code{fitted(object, type = "ev")},
  observations \eqn{\times}{x} outcomes, on the rows \code{fitted} returns.
}
\author{
  Vincent Dorie: \email{vdorie@gmail.com}.
}
\seealso{
  \code{\link{mvbart}}
}
\examples{
set.seed(99)
n <- 100L
x <- matrix(runif(n * 3L), n, 3L)
colnames(x) <- paste0("x", 1:3)
e <- matrix(rnorm(n * 2L), n, 2L) \%*\% chol(matrix(c(1, 0.6, 0.6, 1), 2L))
df <- data.frame(y1 = x[, 1L] + e[, 1L], y2 = x[, 2L] - x[, 3L] + e[, 2L], x)

fit <- mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df,
              n.samples = 100L, n.burn = 50L, n.chains = 2L, n.trees = 25L,
              seed = 1L, bart_args = list(keepTrees = TRUE))

dim(extract(fit))                  # observations x outcomes x draws
fitted(fit, "cor")                 # posterior mean correlation matrix
head(residuals(fit))
new <- data.frame(x1 = c(0.2, 0.8), x2 = 0.5, x3 = 0.5)
apply(predict(fit, new), 1:2, mean)
}
\keyword{models}
\keyword{regression}
