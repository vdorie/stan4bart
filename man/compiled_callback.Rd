\name{compiled_callback}
\alias{compiled_callback}
\title{Callbacks Written in C or C++}
\description{
  Gives a callback written in C or C++ as the \code{callback} argument of
  \code{\link{stan4bart}}. A compiled callback is called at each draw on the
  thread that runs the chain, so chains run in parallel without stopping for
  it, as they stop for a callback written in R.
}
\usage{
compiled_callback(pointer, length = 1L)
}
\arguments{
  \item{pointer}{an external pointer to the callback, made in C or C++ by
    \code{stan4bart_makeCallbackPointer}, declared in the header
    \file{stan4bart/callback.h}.}
  \item{length}{the number of values the callback writes at each draw: one
    positive whole number.}
}
\details{
  The callback is a C function, or a C++ one, of the type
  \code{stan4bart_callback} declared in \file{stan4bart/callback.h}:
  \preformatted{int callback(void* context, const stan4bart_draw* draw,
             double* result, size_t resultLength)}
  \code{draw} holds what a callback written in R is passed (see the Callbacks
  section of \code{\link{stan4bart}}): \code{yhatTrain} and \code{yhatTest}, the
  BART component's training and test fits, \code{yhatTest} \code{NULL} without
  test rows; \code{parameters} and \code{parameterNames}, the parametric values
  and their names; \code{chain} and \code{iteration}, both counted from 1, the
  iteration from the first warmup draw; \code{isWarmup}; and the lengths
  \code{numObservations}, \code{numTestObservations} and \code{numParameters}.
  It is valid only during the call. The callback writes its \code{length}
  values to \code{result} and returns 0. Any other value stops the fit with an
  error naming the chain, the iteration and the value.

  The callback runs on one of \pkg{stan4bart}'s threads whenever several chains
  run at once, so it must not call R in any way: it allocates no R object,
  prints nothing, raises no R error and draws no random numbers, and in C++ uses
  no \pkg{Rcpp} type that holds an R object, such as \code{NumericVector}. The
  same rule holds with one thread. Calls for different chains can run at the
  same time, and a callback that writes to shared memory through its
  \code{context} must synchronize those writes itself. No C++ exception should
  leave the callback; one that does stops the fit with its message, but an
  exception cannot cross between separately built libraries on every
  platform.

  \code{stan4bart_makeCallbackPointer(callback, context)} builds the pointer:
  \code{context} is an external pointer, whose held address the callback
  receives as its \code{context}, or \code{R_NilValue}. Include R's headers, for instance
  through \file{Rcpp.h}, before \file{stan4bart/callback.h}. The pointer
  holds the address of a function in the library that defines it, so it is
  valid only while that library stays loaded: create it in the session that
  fits the model, right before the fit, and do not keep it. One restored from a
  saved session is refused.

  The results are kept in \code{fit$callback}, an array of \code{length}
  values, then the sampling iterations, then the chains, and with
  \code{save_warmup = TRUE} the warmup draws' in \code{fit$warmup$callback}. A
  value the callback does not write is \code{NA}. The draws are those of a fit
  without a callback.
}
\value{
  An object of class \code{"stan4bartCompiledCallback"}, to be given as the
  \code{callback} argument of \code{\link{stan4bart}}. The pointer is checked
  when it is given: one built against another major version of
  \file{stan4bart/callback.h} is refused.
}
\seealso{
  \code{\link{stan4bart}}
}
\examples{
\dontrun{
# compiled with Rcpp in this session, right before the fit
code <- '
// [[Rcpp::depends(stan4bart)]]
#include <Rcpp.h>
#include <stan4bart/callback.h>

// The mean of the test fits; nothing here may call R.
static int testMean(void* context, const stan4bart_draw* draw,
                    double* result, size_t resultLength) noexcept
{
  double sum = 0.0;
  for (size_t i = 0; i < draw->numTestObservations; ++i)
    sum += draw->yhatTest[i];
  result[0] = sum / draw->numTestObservations;
  return 0;
}

// [[Rcpp::export]]
SEXP test_mean_callback()
{
  return stan4bart_makeCallbackPointer(testMean, R_NilValue);
}
'
Rcpp::sourceCpp(code = code)

set.seed(1)
n <- 120
df <- data.frame(x1 = runif(n), x2 = runif(n), g = factor(sample(5, n, TRUE)))
df$y <- sin(pi * df$x1) + df$x2 + rnorm(5)[df$g] + rnorm(n, 0, 0.5)
fit <- stan4bart(y ~ bart(x1 + x2) + (1 | g), df[1:100, ],
                 test = df[101:120, ], chains = 2, seed = 0,
                 callback = compiled_callback(test_mean_callback()))
dim(fit$callback) # 1 x iterations x chains
}
}
\keyword{models}
