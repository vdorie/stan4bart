\name{mvbart}

\alias{mvbart}
\alias{print.mvbartFit}
\alias{summary.mvbartFit}
\alias{print.summary.mvbartFit}
\alias{mvbartFit}
\concept{suBART}
\concept{seemingly unrelated BART}

\title{Multivariate BART for Correlated Continuous Outcomes}
\description{
  Fits Bayesian additive regression trees (BART) to two or more continuous
  outcomes that share a predictor set and have correlated errors. Each outcome
  has a sum-of-trees model of its own: the outcomes do not share trees, and are
  tied only through the covariance matrix \eqn{\Sigma} of their errors. This is
  the seemingly unrelated BART (suBART) of Esser et al. (2025) for continuous
  outcomes.

  For \eqn{q} outcomes, \code{mvbart} fits
  \deqn{Y_{ik} = f_k(x_i) + e_{ik}, \quad e_i = (e_{i1}, \ldots, e_{iq}) \sim
    \mathrm{N}_q(0, \Sigma),}{Y_ik = f_k(x_i) + e_ik, e_i ~ N_q(0, Sigma),}
  where each \eqn{f_k} is a BART \link[dbarts:bart]{model}.
}
\usage{
mvbart(formula,
       data = NULL,
       subset,
       na.action = dbarts::na.keepPredictors,
       test = NULL,
       n.samples = 1000L,
       n.burn = 1000L,
       n.chains = 4L,
       n.trees = 75L,
       prior = half_t(),
       sigest = NULL,
       seed = NULL,
       verbose = FALSE,
       bart_args = list())
}
\arguments{
  \item{formula}{a \code{\link{formula}} whose left-hand side is a multivariate
  response with at least two columns, e.g. \code{cbind(y1, y2) ~ x1 + x2}. The
  right-hand side gives the predictors every outcome's trees use; factors are
  split by level subsets, as in \code{\link[dbarts]{dbarts}}. Interaction terms,
  such as \code{x1:x2}, are refused: the trees find interactions themselves. A
  formula given as a string is read where the call is made.}
  \item{data}{an optional data frame containing the variables in the formula.}
  \item{subset}{an optional vector selecting rows; see
  \code{\link{model.frame}}.}
  \item{na.action}{a function handling missing values. The default,
  \code{\link[dbarts]{na.keepPredictors}}, keeps a row missing a predictor, as
  \code{\link[dbarts]{bart}} does: each outcome's trees model the missing
  value. A row missing any outcome is dropped, and recorded so that
  \code{fitted} and \code{residuals} return a row of \code{NA} for it.
  \code{\link{na.omit}} and \code{\link{na.exclude}} drop every row with a
  missing value. The same function frames \code{test}; a test row
  \code{na.exclude} drops is returned as a row of \code{NA}.}
  \item{test}{an optional data frame of predictors at which each outcome's
  trees are evaluated for every kept draw. A variable of the formula
  that is not a column of the fit's data is read from the new rows if they have
  a column of its name. If they do not, a variable with one value for all rows,
  as \code{k} in \code{I(x * k)}, and a table that a column indexes, as in
  \code{tab[g]}, keep their values from the fit. A variable with one value for
  each training row has none for new rows, however many there are, so
  the fit stops and names it: add it to \code{test} as a column. A missing value is predicted in a
  column that had missing values in the training rows, and refused, naming
  the column, in one that had none, unless \code{na.action} drops the row.}
  \item{n.samples}{positive integer; the number of kept draws per chain.}
  \item{n.burn}{non-negative integer; the number of burn-in sweeps per chain,
  whose draws are not kept.}
  \item{n.chains}{positive integer; the number of independent chains, run one
  after another.}
  \item{n.trees}{positive integer; the number of trees in each outcome's
  model.}
  \item{prior}{the prior on \eqn{\Sigma}: \code{\link{half_t}(df = 2, quant =
  0.9)}, the default, which \code{NULL}, read as absent, also gives, or
  \code{\link{inv_wishart}(df = 3, quant = 0.9)}. Each is read inside the
  argument, with nothing attached; a list of settings is refused. Under
  \code{half_t} each error standard deviation has a half-\eqn{t} prior with
  \code{df} degrees of freedom; under \code{inv_wishart} each error variance
  has \code{\link[dbarts]{bart}}'s prior, a scaled inverse chi-square with
  \code{df} degrees of freedom, \code{df} and \code{quant} taking the meaning
  of \code{bart}'s \code{sigdf} and \code{sigquant}. Either way each standard
  deviation lies below the outcome's \code{sigest} with probability
  \code{quant}. See Details.}
  \item{sigest}{\code{NULL}, or \eqn{q} positive numbers, a rough estimate of
  each outcome's error standard deviation, at which the prior is
  calibrated. \code{NULL} takes the estimate \code{\link[dbarts]{bart}} would
  take for each outcome on the rows the fit keeps: the residual standard
  deviation of a linear regression on the predictors or, where that leaves no
  residual degrees of freedom, the outcome's standard deviation, which
  \code{prior$sigest.fallback} records.}
  \item{seed}{\code{NULL}, the default, or one integer. \code{NULL} draws from
  R's generator, so calling \code{\link{set.seed}} before \code{mvbart}
  reproduces a fit. An integer seeds each chain and outcome and leaves the
  caller's generator as it was.}
  \item{verbose}{logical or integer; if a positive number, prints progress every
  \code{verbose} sweeps.}
  \item{bart_args}{an optional named list of further arguments for each
  outcome's BART sampler. Recognized \code{\link[dbarts]{dbartsControl}}
  arguments are applied to the shared control;
  \code{keepTrees = TRUE} keeps every kept draw's trees, which
  \code{predict} and \code{extract(type = "trees")} need. \code{n.cuts} and
  \code{useQuantiles} are passed to each outcome's
  \code{\link[dbarts]{dbarts}} call, as are the forest settings, each applied
  to every outcome's forest: the tree prior (\code{power}, \code{base},
  \code{split.probs}), the leaf prior (\code{leaf.prior}, or its scale
  \code{k}, which is refused together with \code{leaf.prior}),
  \code{monotone}, and the forest structure (\code{interactions},
  \code{blocks}), written as in \code{\link[dbarts]{dbarts}}. Any other name
  is an error rather than being dropped, as is a
  name \code{mvbart} sets itself or that could not apply, the message naming
  where the setting is made: \code{n.samples}, \code{n.burn},
  \code{n.chains}, \code{n.trees}, \code{verbose} and the seed are its own
  arguments; \code{n.thin} would run several forest sweeps per covariance
  draw, where \code{mvbart} runs one; \code{printEvery} and
  \code{printCutoffs} read a verbose control that \code{mvbart} never sets;
  each sampler runs on one thread with its state kept by \code{mvbart}, so
  \code{n.threads}, \code{updateState}, \code{testFitParallelCutoff} and
  \code{predictParallelCutoff} are refused; \code{keepTrainingFits} and
  \code{keepFits} are refused because \code{mvbart} reads every fit; and
  \code{categoricalExhaustiveCap} and \code{sparseDensityThreshold} are
  refused because they belong to a grow-from-root scan and sparse designs, which
  \code{mvbart} does not use.}
}
\details{
  \subsection{The prior on the error covariance}{
    By default, \code{half_t()}, \eqn{\Sigma} takes the prior of Huang and Wand (2013), as Esser
    et al. (2025) use it, following their argument for it: with \eqn{\nu} =
    \code{df},
    \deqn{\Sigma \mid a \sim \mathrm{IW}(\nu + q - 1,\ 2\nu\,
      \mathrm{diag}(1/a_1, \ldots, 1/a_q)), \quad
      a_k \sim \mathrm{IG}(1/2, 1/A_k^2).}{Sigma | a ~ IW(df + q - 1, 2 df
      diag(1 / a)), a_k ~ IG(1/2, 1 / A_k^2).}
    Marginally each error standard deviation is half-\eqn{t} with \eqn{\nu}
    degrees of freedom and scale \eqn{A_k}, and at \eqn{\nu = 2}, the default,
    each correlation is uniform on \eqn{(-1, 1)}. \eqn{A_k} is set so that the
    standard deviation lies below \code{sigest} with probability \code{quant},
    as \code{\link[dbarts]{bart}} calibrates its prior on \eqn{\sigma}; that
    is, \eqn{A_k} = \code{sigest / qt((1 + quant) / 2, df)}.

    An inverse-Wishart prior whose scale is large against the error variances
    pulls the variances up and the correlations toward 0 (Alvarez et al.,
    2014). That happens when the predictors explain most of an outcome, so
    that its error is small against its total variation; calibrating each
    standard deviation at \code{sigest} keeps the prior on the scale of the
    errors.

    \code{prior = inv_wishart()} takes, with \eqn{\nu} =
    \code{df},
    \deqn{\Sigma \sim \mathrm{IW}(\nu + q - 1,\ c\, \mathrm{diag}(s_1^2,
      \ldots, s_q^2)), \quad c = F^{-1}_{\chi^2_\nu}(1 - \mathit{quant}),}{
      Sigma ~ IW(df + q - 1, c diag(s_1^2, ..., s_q^2)), c = qchisq(1 - quant, df),}
    \eqn{s_k} outcome \eqn{k}'s \code{sigest}, so that each error variance has
    \code{\link[dbarts]{bart}}'s prior on \eqn{\sigma^2} and, with one
    outcome, \eqn{\Sigma} would have that prior exactly. Each correlation has
    density proportional to \eqn{(1 - r^2)^{(\nu - 2) / 2}}{(1 - r^2)^((df -
    2) / 2)} (Barnard et al., 2000). Against the half-\eqn{t}, it puts far less
    mass on standard deviations well below \code{sigest}.

    The package authors recommend \code{prior = inv_wishart()}. The recommendation rests on their own simulations, not
    on published work. On simulated data, in the designs of Esser et al. (2025)
    and in a grid of their own, it estimated the outcomes' means clearly more
    accurately than the default in 11 of 39 comparisons, clearly less
    accurately in 1 and alike in the rest, and with 250 and 500 rows its
    intervals for the error correlation covered the true value more often. Its
    limit is outcomes the predictors explain almost entirely, about 99
    percent, where it overstated the error standard deviations and pulled a
    strong error correlation toward 0; there the default estimated the error
    standard deviations and correlation better with 1000 rows, though not the
    outcomes' means.
  }
  \subsection{The sampler}{
    Given the other outcomes' current errors, one outcome's step is an
    ordinary univariate BART step: the outcome is Gaussian with a per-row
    offset, the conditional mean that \eqn{\Sigma} implies, and a scalar
    conditional variance. These are set on the outcome's
    \code{\link[dbarts]{dbarts}} sampler through its \code{setOffset} and
    \code{setSigma} methods. After every outcome has been updated,
    \eqn{\Sigma} and, under the half-\eqn{t}, the \eqn{a_k} are drawn from
    their conditionals (Huang and Wand, 2013, section 4.1) given the errors. The routine is built
    on the public \code{dbarts} R interface and adds no compiled code.
  }
  \subsection{Diagnostics}{
    The response given to each sampler is fixed (only the offset moves), so
    the internal \eqn{[-0.5, 0.5]} response scale set when a sampler is
    created stays anchored across sweeps. \code{mMax} records, per kept draw,
    the largest \eqn{\max_i |m_{ik}| / \mathrm{range}(Y_k)}{max_i |m_ik| /
    range(Y_k)} over the outcomes; values well below 1 mean the scale is
    anchored. Above 1 a warning is issued; a longer burn-in may help.
  }
  \subsection{Correlated misfit}{
    The outcomes' trees are fit to the same rows, so where they miss the
    truth they tend to miss it together, and the errors they leave correlate
    beyond the true errors. This moves the estimated correlation, most where
    the predictors explain nearly all of each outcome.
  }
  \subsection{Not built}{
    \code{mvbart} has no random-effect component, no weights or offsets, and
    does not impute a missing outcome.
  }
}
\value{
  Returns a list of class \code{mvbartFit} with components:
  \item{\code{Sigma}}{a \eqn{q \times q \times}{q x q x} \code{n.samples}
  \eqn{\times}{x} \code{n.chains} array of error covariance draws, with the
  outcome names on the first two dimensions.}
  \item{\code{train}}{an \eqn{n \times q \times}{n x q x} \code{n.samples}
  \eqn{\times}{x} \code{n.chains} array of each outcome's trees' fit
  \eqn{f_k(x_i)} on the rows the fit keeps.}
  \item{\code{test}}{when \code{test} was given, a \code{n.test}
  \eqn{\times q \times}{x q x} \code{n.samples} \eqn{\times}{x}
  \code{n.chains} array of \eqn{f_k(x^*)}; otherwise \code{NULL}.}
  \item{\code{varcount}}{a predictors \eqn{\times q \times}{x q x}
  \code{n.samples} \eqn{\times}{x} \code{n.chains} array of the number of
  splits on each predictor in each outcome's trees.}
  \item{\code{samplers}}{under \code{bart_args = list(keepTrees = TRUE)}, a
  \eqn{q \times}{q x} \code{n.chains} list matrix of the outcomes' samplers,
  holding the kept trees, their states stored so that a saved and reloaded
  fit predicts; otherwise \code{NULL}.}
  \item{\code{mMax}}{a \code{n.samples} \eqn{\times}{x} \code{n.chains} matrix of
  the scale-drift diagnostic.}
  \item{\code{y}}{the response matrix, on the rows the fit keeps.}
  \item{\code{outcome.names}}{character vector of outcome names.}
  \item{\code{na.action}}{the rows \code{na.action} dropped, if any, as
  \code{\link{model.frame}} records them.}
  \item{\code{xlevels}}{the levels of each factor predictor, which new rows
  are framed with.}
  \item{\code{n.samples}, \code{n.burn}, \code{n.chains}}{sampler settings.}
  \item{\code{prior}}{the prior in force: \code{dist} (\code{"half_t"} or
  \code{"inv_wishart"}), \code{df},
  \code{quant}, and per outcome \code{sigest}, \code{sigest.fallback}
  (whether the outcome's standard deviation stood in for the regression's) and
  either the half-\eqn{t} scales \code{A} or the inverse-Wishart scale's
  diagonal \code{scale}.}
  \item{\code{mixing}}{named vector of the split rank-normalized R-hats (Vehtari
  et al., 2021) of each outcome's error standard deviation, \dQuote{\var{y} sd},
  and of its in-sample fit, \dQuote{\var{y} fit}, the draw-by-draw root mean
  squared difference between the trees' fit and the response. A single chain
  is checked by comparing its halves. \code{summary} prints them on one line,
  as values with no flag.}
  \item{\code{call}, \code{formula}, \code{terms}}{the matched call, formula, and
  model terms.}

  \code{\link[=mvbart-generics]{extract}}, \code{fitted}, \code{residuals} and
  \code{predict} read the fit.
}
\references{
  Alvarez, I., Niemi, J. and Simpson, M. (2014). Bayesian inference for a
  covariance matrix. \emph{Annual Conference on Applied Statistics in
  Agriculture}, 71--82.

  Barnard, J., McCulloch, R. and Meng, X.-L. (2000). Modeling covariance
  matrices in terms of standard deviations and correlations, with application
  to shrinkage. \emph{Statistica Sinica} \bold{10}(4), 1281--1311.

  Esser, J., Maia, M., Parnell, A. C., Bosmans, J. E., van Dongen, J. M.,
  Klausch, T. and Murphy, K. (2025). Seemingly unrelated Bayesian additive
  regression trees for cost-effectiveness analyses in healthcare. \emph{Annals
  of Applied Statistics}; arXiv:2404.02228.

  Huang, A. and Wand, M. P. (2013). Simple marginally noninformative prior
  distributions for covariance matrices. \emph{Bayesian Analysis}
  \bold{8}(2), 439--452.

  Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and Buerkner, P.-C.
  (2021). Rank-normalization, folding, and localization: an improved
  \eqn{\widehat{R}}{R-hat} for assessing convergence of MCMC. \emph{Bayesian
  Analysis} \bold{16}(2), 667--718.
}
\author{
  Vincent Dorie: \email{vdorie@gmail.com}.
}
\seealso{
  \code{\link{half_t}}, \code{\link{inv_wishart}},
  \code{\link[=mvbart-generics]{extract}}, \code{\link{stan4bart}},
  \code{\link[dbarts]{bart}}, \code{\link[dbarts]{dbarts}}
}
\examples{
# two correlated outcomes sharing three predictors
set.seed(99)
n <- 200L
x <- matrix(runif(n * 3L), n, 3L)
colnames(x) <- paste0("x", 1:3)
B <- matrix(c(1.5, -1.0, 0.7, -0.6, 1.1, -0.9), 3L, 2L)
rho <- 0.7; s1 <- 1.0; s2 <- 1.3
Sigma <- matrix(c(s1^2, rho * s1 * s2, rho * s1 * s2, s2^2), 2L, 2L)
Y <- x \%*\% B + matrix(rnorm(n * 2L), n, 2L) \%*\% chol(Sigma)
df <- data.frame(y1 = Y[, 1L], y2 = Y[, 2L], x)

fit <- mvbart(cbind(y1, y2) ~ x1 + x2 + x3, data = df,
              n.samples = 200L, n.burn = 100L, n.chains = 1L,
              n.trees = 50L, seed = 1L)

# posterior mean and interval of the error correlation
rho.draws <- extract(fit, "cor")[1L, 2L, ]
c(mean = mean(rho.draws), quantile(rho.draws, c(0.025, 0.975)))

# each outcome's error sd
fitted(fit, "sigma")
}
\keyword{models}
\keyword{regression}
