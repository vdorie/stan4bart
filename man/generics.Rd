\name{stan4bart-generics}

\alias{extract}
\alias{stan4bart-generics}
\alias{extract.stan4bartFit}
\alias{fitted.stan4bartFit}
\alias{residuals.stan4bartFit}
\alias{predict.stan4bartFit}
\alias{formula.stan4bartFit}
\alias{terms.stan4bartFit}
\alias{model.frame.stan4bartFit}
\alias{model.matrix.stan4bartFit}

\title{Generic Functions for stan4bart Model Fits}
\description{
  Commonly expected utility functions to derive useful quantities from fitted
  models.
}
\usage{
\method{extract}{stan4bartFit}(
  object,
  type = c("ev", "ppd", "fixef", "indiv.fixef", "ranef", "indiv.ranef",
           "indiv.bart", "sigma", "Sigma", "k", "varcount", "parametric",
           "trees", "callback"),
  sample = c("train", "test"),
  combine_chains = TRUE,
  sample_new_levels = TRUE,
  include_warmup = FALSE,
  \dots)
  
\method{fitted}{stan4bartFit}(
  object,
  type = c("ev", "ppd", "fixef", "indiv.fixef", "ranef", "indiv.ranef",
           "indiv.bart", "sigma", "Sigma", "k", "varcount", "parametric",
           "callback"),
  sample = c("train", "test"),
  sample_new_levels = TRUE,
  \dots)

\method{residuals}{stan4bartFit}(object, \dots)

\method{predict}{stan4bartFit}(
  object, newdata,
  type = c("ev", "ppd", "indiv.fixef", "indiv.ranef", "indiv.bart"),
  combine_chains = TRUE,
  sample_new_levels = TRUE,
  offset,
  weights = NULL,
  na.action = dbarts::na.keepPredictors,
  \dots)

\method{formula}{stan4bartFit}(x, type = c("all", "fixed", "random", "bart"), \dots)

\method{terms}{stan4bartFit}(x, type = c("fixed", "random", "bart", "all"), \dots)

\method{model.frame}{stan4bartFit}(
  formula, type = c("all", "fixed", "random", "bart"), \dots)

\method{model.matrix}{stan4bartFit}(object, type = "fixed", \dots)
}
\arguments{
  \item{object}{a fitted model resulting from a call to
  \code{\link{stan4bart}}.}
  \item{type}{a character vector; one of the options listed below. For
  \code{formula}, \code{terms} and \code{model.frame}, the part of the model:
  see \dQuote{Formula and data}. \code{model.matrix} takes only
  \code{"fixed"}.}
  \item{x, formula}{a fitted model, as \code{object}.}
  \item{sample}{one of \code{"train"} or \code{"test"}, indicating if the
  training or test data frames should be used.}
  \item{combine_chains}{logical controlling if chain information should be
  discarded and the result returned as a matrix instead of an array.}
  \item{sample_new_levels}{logical; if \code{TRUE}, levels out of the training
  sample will have random effects drawn from their posterior predictive
  distribution. If \code{FALSE}, their random effects will be fixed to 0. A
  level of the data's grouping factor that no fitted row holds, such as one
  held only by rows missing the response, is out of the training sample.}
  \item{include_warmup}{logical or \code{"only"}; when \code{TRUE}/\code{FALSE},
  warmup samples will or will not be included in the result respectively. When
  \code{"only"}, only the warmup samples will be returned.}
  \item{newdata}{data frame for making out of sample predictions. A variable of
  the formula
  that is not a column of the fit's data is read from the new rows if they have
  a column of its name. If they do not, a variable with one value for all rows,
  as \code{k} in \code{I(x * k)}, and a table that a column indexes, as in
  \code{tab[g]}, keep their values from the fit. A function of your own is run
  on the new rows, with what else it is given. What an environment, a
  reference object or a function's own variables hold is read when
  \code{predict} is called. A variable with one value for
  each training row has none for new rows, however many there are, so
  \code{predict} stops and names it: add it to \code{newdata} as a column, or
  use \code{fitted} for the training rows. It also stops where a term makes
  values for the training rows itself, as \code{x + rep(0:1, each = 30)} does,
  or its value in a row depends on the other rows, as those of
  \code{x - mean(x)} and \code{cut(x, 4)} do: add it to the data as a column
  and fit again. A fit that keeps its trees warns of a term that new
  rows can have no value for before it runs.
  The rule, and the few uses that it cannot tell apart, are those of
  \code{\link[dbarts]{bart}}, under \code{newdata}. A type that is one part of
  the model needs the variables of that part alone.}
  \item{offset}{optional vector added to the predictions at \code{newdata}:
  one number, or one per row of \code{newdata}, none missing; a one-column
  matrix or \pkg{Matrix} value is read as its vector, as are \code{weights}.
  The fit's
  \code{offset()} terms and \code{offset} argument are evaluated on
  \code{newdata} as well, and this adds to them. In a fit whose offset
  replaces a part of the model, by \code{\link{stan4bart}}'s
  \code{offset_type}, their sum replaces it here too. Only \code{"ev"} and
  \code{"ppd"} add it: the other types are one part of the model, and warn that
  it is not used. An \code{offset} argument
  given as a vector has values for the training rows only: unless
  \code{newdata} has a column of the variable's name, this must be given,
  however many rows \code{newdata} has, and it is used in place of the fit's
  vector. The same holds for an
  \code{offset} argument whose value in a row depends on the other rows, as
  \code{x - mean(x)}, or that cannot be evaluated on \code{newdata}. This is
  refused without \code{newdata}, where the draws are at the training rows and
  the fit's offset.}
  \item{weights}{optional weights for the \code{"ppd"} draws: one number, or one
  per row of \code{newdata} or, with no \code{newdata}, of the training sample,
  in place of the fit's; a logical is read as 1 and 0, as in
  \code{\link[stats]{predict.lm}}. They mean what the fit's weights mean: a precision, a
  row of weight \eqn{w} drawing its noise at \eqn{\sigma / \sqrt{w}}{sigma /
  sqrt(w)}, and for a binary response a 0 or 1. With none given and the fit's
  \code{weights} naming variables, whether columns of its data or not, the
  weights are read from \code{newdata} where it has columns of those names, by
  the fit's expression and never from a variable of the same name elsewhere;
  otherwise new rows draw at weight 1, and \code{type = "ppd"} warns once per
  call that they do, naming the column to add. A function of your own in the
  fit's \code{weights} is run once on \code{newdata} and what it returns is
  used, even where it reads the training rows' values inside itself. A missing
  weight is refused, naming its rows, unless \code{na.action} answers it. Other types read no
  weights, but the form of \code{weights} is checked at every type. A
  variable in the fit's \code{weights} that is not a column of its data and has
  one value for all rows keeps its value from the fit where \code{newdata} has
  no column of its name. What an environment, a reference object or a function's
  own variables hold is read when \code{predict} is called.}
  \item{na.action}{what to do with the rows of \code{newdata} that have a missing
  value, as for \code{predict} of a \code{\link[dbarts]{bart}} fit. By default,
  and with \code{NULL}, a row missing a value of the fixed effects is \code{NA}, a
  row missing its group is drawn as one of a new group, and a missing
  \code{bart()} predictor is routed by the trees where it had missing values in
  the fit and refused where it had none, as are a missing offset and a missing
  weight. \code{na.pass} gives \code{NA} for the rows that would be refused.
  \code{na.omit} leaves out every row with a missing value, \code{na.exclude}
  gives \code{NA} for it and \code{na.fail} stops. A function of your own is called
  once, and what it returns is predicted, as in \code{\link{predict.lm}}: it may
  fill in or change values, and leave out or sort rows. It is given a data frame of
  the variables that \code{type} reads, as the model has them, a column
  \code{log(x)} for \code{log(x)}, and \code{(offset)} and \code{(weights)} where
  those have a value for each row. Not used without \code{newdata}.}
  \item{\dots}{not currently in use, but provided to match signatures of
  other generics.}
}
\details{
  \code{extract} is used to obtain raw samples using the training or test data,
  \code{fitted} averages those samples, and \code{predict} operates on data
  not available at the time of fitting. Note: \code{predict} requires that the
  model be fit with \code{bart_args = list(keepTrees = TRUE)}.

  Predictions from the kept trees, and the BART fits a \code{store = "trees"}
  fit recomputes, run across the chains on threads. Their number is read when
  the call runs, not from the fit, so a fit saved on one machine does not bring
  its count to another: it is \code{getOption("mc.cores")} when that is set,
  and otherwise the number of cores on the machine, no more than the fit's
  chains, as for the default \code{cores} of \code{\link{stan4bart}}; a stated
  \code{mc.cores} is used as given, even above the fit's chains, since a
  prediction also splits by draw. The result does not depend on it.
  
  \subsection{Formula and data}{
    With \code{type = "all"}, its default, \code{formula} gives the fit's
    formula, with every \code{offset()} term written outside \code{bart()}.
    \code{"fixed"} gives the response on the fixed effects and \code{offset()}
    terms, \code{"random"} on the group terms, and \code{"bart"} on the
    predictors of the trees. \code{model.frame} gives the fit's data for that
    part: all its columns with \code{"all"}, the default. It has every row,
    including any that \code{na.action} left out of the fit.

    \code{terms} gives the terms of the same parts, but by default those of
    the fixed effects alone, as \pkg{lme4}'s does: they go with the fit's
    coefficients and with \code{model.matrix}. \code{terms(object, "all")}
    gives the whole model's, with the predictors of every part in them, a
    group term as a sum.

    \code{model.matrix} gives the fixed-effect design on the rows that were
    fit, one column for each fixed-effect coefficient and no intercept, since
    the trees carry the level. A fit whose offset replaces the fixed effects
    has the columns and no coefficients. As with \code{lm}, its
    \code{"assign"} attribute says which term of \code{terms(object)} each
    column comes from, and \code{"contrasts"} how factors are coded.

    For a design at new rows, use
    \code{model.matrix(delete.response(terms(object)), newdata)} and keep the
    columns that \code{model.matrix(object)} has, by name. For how the fixed
    effects that \code{predict} gives come from such a design, see
    \code{"indiv.fixef"} below.
  }

  \subsection{Return type}{
    The type argument accepts:
    \itemize{
      \item \code{"ev"} - the individual level expected value, that is draws
      from \eqn{E[Y \mid X^b, X^f, Z] \mid Y = f(X^b) + X^f\beta + Zb
      \mid Y}{E[Y | X^b, X^f, Z] | Y = f(X^b) + X^f \beta + Zb
      \mid Y} where the expectation is with respect to the posterior
      distribution of the parameters given the data
      \item \code{"ppd"} - draws from the individual level posterior predictive
      distribution, generally speaking adding noise to the result for
      \code{"ev"} or simulating new Bernoulli trials. A row's weight scales its
      noise as in the fit, and a row of weight 0, training, test, a treatment
      fit's counterfactual or new, has \code{NA} draws: it is drawn as at
      weight 1 and then set missing, so every other row draws what it would
      otherwise. A weighted fit's test rows that have no weights draw at weight
      1, with a warning once per call. The mean of these draws
      estimates the same quantity as the mean of the \code{"ev"} draws, so if only the
      posterior-predictive mean is needed, \code{fitted(type = "ev")} computes
      it exactly and faster; \code{fitted(type = "ppd")} notes this once per
      session. \code{fitted(type = "ppd")} averages freshly drawn samples, so
      under a fixed seed it reproduces an average of
      \code{extract(type = "ppd")} bitwise.
      \item \code{"fixef"} - draws from the posterior of the fixed effects
      (also known as the \dQuote{unmodeled} coefficients),
      \eqn{\beta \mid Y}{\beta | Y}
      \item \code{"indiv.fixef"} - draws from the posterior distribution of the
      individual level mean component deriving from the fixed effects: the fixed
      effects' part of each row's mean, each column of
      \code{model.matrix(object)} less its mean over the rows fit, times the
      coefficients. The level is in \code{"indiv.bart"}, at those means
      \item \code{"ranef"} - the random effects, varying intercepts and slopes,
      or \dQuote{modeled} coefficients, \eqn{b}: a named list with one array for
      each grouping factor, of predictors by groups by samples (by chains too
      when \code{combine_chains} is \code{FALSE}). \code{fitted} gives
      the predictors by groups matrix of their means. A factor used in several
      terms, as \code{g} is in \code{(x || g)}, which means
      \code{(1 | g) + (0 + x | g)}, has one array with the predictors of all of
      them, as in \code{lme4::ranef()}
      \item \code{"indiv.ranef"} - individual level mean component deriving
      from the random effects, \eqn{Zb}
      \item \code{"indiv.bart"} - individual level mean component deriving
      from the BART model, \eqn{f(X^b)}. A fit with
      \code{offset_type = "bart"} has none, and asking for it stops
      \item \code{"sigma"} - for continuous responses, the residual standard
      error
      \item \code{"Sigma"} - when applicable, the covariance matrices of the
      random effects: a named list with one array for each group term, of
      predictors by predictors by samples (by chains too when
      \code{combine_chains} is \code{FALSE}). Several terms on one grouping factor are independent, so each has its own; they
      are named as in \code{lme4::VarCorr()}, \code{g} and \code{g.1} for
      \code{(x || g)}. \code{diag(x | g)} is one term, its matrix zero off the
      diagonal
      \item \code{"parametric"} - raw matrix or array of the parametric
      part's draws, one row for each parameter: the \code{parametric}
      component of the fit. Until 0.0-13 this type was \code{"stan"}, which
      still works, with a warning once per session, and will be removed in a
      future release
      \item \code{"trees"} - a data frame of flatted trees; see the subsection
      on extracted trees in \code{\link[dbarts]{bart}} and note that stan4bart variable
      names can be found in the \code{bartData@x} element of a fitted stan4bart
      model. The \code{chain} column names each tree's chain, at one chain as at
      several. For a continuous response a leaf's \code{value} is in the
      one internal unit every chain shares, set by the fit's
      \code{range.bart}: at an observation, the values of the leaves it falls
      in, summed over a draw's trees, times the width of that range, plus its
      middle, are that draw's BART fit. A fit saved by a version that fixed no
      range has none, and its leaf values are in each chain's own unit
      \item \code{"callback"} - if a callback function was provided while
      fitting, the results of that for each sample
    }
  }
}
\value{
  \code{extract} and \code{predict} return either arrays of dimensions equal to
  \code{n.observations x n.samples x n.chains} when \code{combine_chains} is
  \code{FALSE}, or matrices of dimensions equal to
  \code{n.observations x (n.samples * n.chains)} when \code{combine_chains} is
  \code{TRUE}.
  
  \code{fitted} returns a vector of the appropriate length by averaging the
  result of a call to \code{extract}.

  \code{residuals} returns the response residuals on the training rows: the
  observed response less \code{fitted(object, type = "ev")}, the posterior
  mean of its expected value. For a binary response that expected value is
  the probability of a 1.
}
\author{
  Vincent Dorie: \email{vdorie@gmail.com}.
}

