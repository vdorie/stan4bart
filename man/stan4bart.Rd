\name{stan4bart}

\alias{stan4bart}

\title{Semiparametric Models Using a Gradient-Based Sampler and BART}
\description{
  This function fits semi-parametric linear, probit and logistic models that have a
  non-parametric, BART component and one or more of a parametric fixed
  effect (unmodeled coefficients), or a parametric random effect
  (modeled coefficients). If
  \eqn{f(x)} is a BART \dQuote{sum-of-trees} \link[dbarts:bart]{model}, fits:
\itemize{
  \item For continuous response variables:
  \deqn{Y \mid b \sim \mathrm{N}\left(f(X^b) + X^f\beta + Zb, \sigma^2\right) \\
  b \sim \mathrm{N}(0, \Sigma_b)}{Y | b ~ N(f(X^b) + X^f beta + Zb, sigma^2)
  b ~ N(0, Sigma_b) }
  \item For binary response variables, with \eqn{g} the normal distribution
  function (probit) or the logistic one (logit):
  \deqn{P(Y = 1 \mid b) = g\left(f(X^b) + X^f\beta + Zb\right) \\
  b \sim \mathrm{N}(0, \Sigma_b)}{P(Y = 1 | b) = g(f(X^b) + X^f beta + Zb)
  b ~ N(0, Sigma_b) }
}}
\usage{
stan4bart(formula,
          data = NULL,
          family = NULL,
          subset,
          weights,
          na.action = dbarts::na.keepPredictors,
          offset,
          contrasts = NULL,
          test = NULL,
          treatment = NULL,
          offset_test = NULL,
          verbose = FALSE,
          iter = 2000L,
          warmup = iter \%/\% 2L,
          skip = 1L,
          chains = 4L,
          cores = getOption("mc.cores", default_threads(chains)),
          refresh = max(iter \%/\% 10L, 1L),
          offset_type = c("default", "fixef", "ranef", "bart", "parametric"),
          seed = NULL,
          keep_fits = TRUE,
          save_warmup = FALSE,
          store = c("fits", "trees"),
          callback = NULL,
          n.callback.values = NULL,
          stan_args = NULL,
          bart_args = NULL,
          bart_range = c("mixed", "lm", "response"),
          prior = normal(0, 2.5, autoscale = TRUE),
          prior_aux = exponential(),
          prior_covariance = decov(1, 1, 1, 1),
          QR = FALSE,
          adapt_delta = 0.8,
          max_energy_error = 1,
          init_r = 2)
}
\arguments{
  \item{formula}{a \code{\link{formula}} object, or one that can be coerced to
  that type. Terms on the right-hand-side of the formula that are encased in
  a symbolic call to \code{bart()} will be used to create the non-parametric
  component. \code{bart()} takes only the predictors; settings for its trees go
  in \code{bart_args}. It is a term of its own, added to the others: inside
  another function, as in \code{log(bart(x))}, beside \code{:}, \code{*},
  \code{/} or \code{^}, or in a group term it stops
  the fit, and so does subtracting it. To transform a
  predictor write \code{bart(log(x))}, and for an interaction put both
  predictors in one \code{bart(x + u)}, whose trees can split on either. An
  \code{\link{offset}()} term may be written inside \code{bart()} or outside
  it: it is the same offset, added with coefficient 1, and the fit's formula
  shows it outside. A
  column of the data named \code{bart} is a term like any other. \code{dbarts::bart()} is \code{bart()}; another fitting
  function of \pkg{dbarts}, such as \code{bart2()}, stops the fit. A call that
  is not a formula operator, such as \code{x[i]}, \code{m[, 1]} or
  \code{ifelse(a, b, c)}, is one term. A formula given as a string is read where the call is
  made. Terms that use the \code{\link[lme4]{lmer}}-style grouping syntax
  will be added as parametric, hierarchical varying intercepts and slopes. A
  function can make the groups, as in \code{(1 | interaction(a, b))}. It is run
  again on new rows, so give \code{cut()} its breaks if you will predict; without them
  \code{predict} stops. All
  other terms will be added as fixed effects. A \code{|} inside a function
  other than \code{bart()}, as in \code{I(u | v)} or \code{as.numeric(u | v)},
  is R's \dQuote{or} and makes no group term. Of \pkg{lme4}'s
  covariance functions, \code{us(x | g)} is \code{(x | g)}, and
  \code{diag(x | g)} gives each column of the term, the intercept and each
  column of a factor or of \code{poly()} included, a variance of its own and
  no correlation; neither needs a version of \pkg{lme4} that has them. \code{(x || g)}
  is the same model where each predictor is a single column of numbers, but
  keeps the columns of a factor correlated. \code{cs(x | g)},
  \code{ar1(x | g)} and \code{diag(x | g, hom = TRUE)} have no counterpart
  and stop the fit, as does a group term without a predictor, such as
  \code{(0 | g)}. A fixed-effect formula without an
  intercept that holds a factor as a main effect, as in \code{0 + f}, is fit as
  if it had one, with the intercept column dropped: the BART component carries
  the overall level, so \code{0 + f} and \code{f} give the same fit. For the same
  reason, a fixed-effect column the overall level makes redundant, such as the last
  cell of \code{f:h}, is dropped with a message, as \code{\link[lme4]{lmer}} drops it
  from a design with an intercept. A formula whose
  \code{bart()} columns each hold one value on the rows kept, those of weight 0
  left out, has no non-parametric
  component and is refused, naming the columns: no tree can split on them.}
  \item{data}{an optional data frame containing the variables in the formula.
  Its use is strongly encouraged.}
  \item{family}{the response family: \code{gaussian}, or \code{binomial} with
  the \code{"logit"} or the \code{"probit"} link, given as in
  \code{\link{glm}}: \code{binomial}, \code{binomial()},
  \code{binomial(link = "probit")} or \code{"gaussian"}. \code{"logistic"}
  and \code{"probit"}, and \code{logistic()} and \code{probit()}, are
  binomial with those links, as \code{\link[dbarts]{bart}} spells them; the
  argument is read as written, so these need nothing attached. With
  \code{NULL}, the default, the family follows the response: binomial with the
  probit link for a response of 0 and 1, a logical one or a factor of two
  levels, and gaussian otherwise. \code{"auto"}, as
  \code{\link[dbarts]{bart}} takes it, is the same as \code{NULL}. Under
  binomial the response must be one of those; a factor's first level is 0, as
  in \code{glm}. A gaussian family fits a response of 0 and 1 as a linear
  probability model, and refuses a factor response. Other families and links, binomial counts given as
  \code{cbind(successes, failures)}, and a gaussian family with a residual
  prior of its own, such as \code{gaussian(sigma = fixed(1))}, are refused:
  the residual standard deviation's prior is \code{prior_aux}. A logit fit
  takes \code{\link[dbarts]{bart}}'s logistic model for its BART component,
  with that model's leaf prior scale.}
  \item{subset, weights, na.action, offset, contrasts}{optional components
  adjusting the constructed model matrices and otherwise changing the linear
  predictor. Each has one value throughout the fit, as in \code{\link{lm}}, so
  \code{subset = runif(n) < 0.8} takes one random subset. An offset or weights given as a one-column matrix, or as a value
  of the \pkg{Matrix} package, is read as its vector. Passed through a
  function's \code{...}, \code{offset}, \code{weights} and \code{subset} are
  read where they were written, as with \code{lm}: a column of \code{data} is
  not found by its name. \code{na.action} cannot be \code{"na.pass"}. See
  \code{\link{lm}} and \code{\link{model.matrix.default}}. The default,
  \code{\link[dbarts]{na.keepPredictors}}, keeps a row missing only a BART
  predictor, as \code{\link[dbarts]{bart}} does: the trees route its missing
  value down a learned side of each split rule. A row missing the response, a
  fixed effect, a variable of a random term or a group is dropped from every
  part, so those parts are fitted to the rows complete in them, and the dropped
  rows are missing in what \code{extract}, \code{fitted} and
  \code{residuals} report. Under the default, a missing weight or offset stops
  the fit when its row is one the fit keeps; a row dropped for its response, a
  fixed effect, a variable of a random term or a group drops with it, missing
  weight or offset and all. Under \code{na.omit} a row with a missing value
  anywhere, the BART predictors included, is dropped and not reported; under
  \code{na.exclude} it is dropped and reported as missing. A
  \code{na.action} of your own is called once, on a data frame of every
  variable the model reads, with the weights and offset and with text as text,
  and the model is fit to what it returns, as \code{lm} fits it. It may drop rows or change values.
  It may leave missing values only in \code{bart()} predictors. Its rows are
  matched to those of the data by their row names, so it should keep the names,
  leave rows out with \code{na.omit}, and not repeat rows. Row names
  set anew as text are read as the names of the data's rows. If the rows were
  numbered again with whole numbers, they are taken to be the ones that its
  record leaves, as \code{na.omit} makes one, or all of them if none is gone, in
  the order of the data, if every value in them that was not missing is unchanged. Results have the
  order of the rows returned, and are padded as in \code{lm} if its record is
  that of \code{na.exclude}. Where rows cannot be matched, a fit that needs them
  matched stops. In a \code{treatment} fit it is not called again. An offset written with the treatment is not
  given to it: it gets the variables that the offset reads, and the offset is
  computed from what it returns. The
  same holds for \code{test} and \code{treatment} data; a missing BART
  predictor value in a test row is routed only for a predictor that had
  missing values in the training rows, and is otherwise refused. Your own
  \code{na.action} is also called once on the test rows. There it may drop rows
  or change values, and must keep the other rows in order. A test row's
  missing weight or \code{offset_test} stops the fit under the default unless a
  missing predictor drops the row; under \code{na.omit} and \code{na.exclude}
  the row drops from the test sample, as in training. Test rows read the
  weights by the fit's \code{weights} expression where they have the
  columns it needs: those of \code{data} that it names, and one for any other
  variable in it that has a value for each training row. The fit stops where
  the expression gives an error on the test rows. Weights given as a vector, or read from an
  object as \code{d$w}, are the training rows' alone, as are those that depend
  on the other rows, \code{w / mean(w)}. A function of your own in
  \code{weights} is run once on the test rows and what it returns is used, even
  where it reads the training rows' values inside itself. Without weights of
  their own the test rows draw at weight 1. The fit does not warn of this; \code{extract} and
  \code{fitted} of
  \code{type = "ppd"} at such test rows, and \code{predict} at new data given
  no weights, warn once per call that the draws assume weight 1, naming the
  column to add where the weights name one. A treatment fit's
  counterfactual rows draw at the fit's weights, those written with the
  treatment worked out again, and do not warn. Where those cannot be worked
  out, or are missing, the fit runs, since only \code{type = "ppd"} reads
  them, and \code{extract} stops when asked for it. Test weights
  must be non-negative and finite, and 0 or 1 for a binary
  response. The initial fit
  for \code{bart_range} reads the rows complete in the BART predictors.
  \code{weights} and \code{offset} are used as double precision numbers
  whatever type they are given in. A continuous row of weight \eqn{w} has
  residual variance \eqn{\sigma^2 / w}{sigma^2 / w}. A row of weight 0 is left
  out of the likelihood and does not count toward \eqn{\sigma}{sigma}, so its
  response changes no other row's draws and no parameter's; its predictors still
  help set the splits and the scales of the priors, and it still receives
  a fitted value. Where the rows of positive weight hold fewer than two
  distinct responses, every row's response is read to scale the priors, as in
  \code{\link[dbarts]{dbarts}}, with a warning. For a binary
  response, under either link, \code{weights} follow \code{\link[dbarts]{dbarts}}'s probit rule:
  weights identically 1 are treated as absent, weights that are all 0 and 1
  name the rows in the data set, which the BART component's engine reads as
  its active rows (a 0 row leaves both components' likelihoods but keeps its
  leaf occupancy, its latent and its fitted value), and any other weights are
  refused. In a binary fit the response of a row of weight 0 may be any finite
  number, as in \code{\link{glm}}. With no \code{family}, a response of 0 and 1
  on the other rows is binary.}
  \item{test}{an optional data frame to be used as test data. If present, the
  test predictions will be stored as the sampler runs and can be extracted
  later. A variable of the formula that is not a column of \code{data} is read as
  \code{\link{predict.stan4bartFit}} describes at \code{newdata}.}
  \item{treatment}{an optional symbol, that when present and refers to a binary
  variable, will be used to create a test data frame with the treatment variable
  set to its counterfactual. The variable holds two values: 0 and 1,
  \code{TRUE} and \code{FALSE}, or any other two, as a factor, an ordered
  factor, text or numbers such as 1 and 2. It is used in the formula as it is,
  as \code{\link[stats]{lm}} would use it, and the counterfactual of a row is
  the other value. Only the values in the rows that are fit count, and
  the fit stops where those are not two. The predictions for the counterfactual rows are those that
  \code{predict} gives for the fit's rows with the treatment changed. Whatever
  is written with the treatment is worked out again at the other one: a term
  such as \code{I(tr * x)}, \code{factor(tr)} or \code{scale(tr * x)}, which
  keeps the center and scale of the training rows, in the fixed effects, the
  group terms and \code{bart()}, and an \code{offset} or \code{weights}.
  Everything else is used as given, wherever it comes from: a follow-up time
  that goes with the treatment, or a copy of the treatment under another name,
  is the same at both, so the effect leaves out what such a copy does. Make the
  treatment a column of \code{data} and write terms with
  its name, in any wording. A term that has the name in it but is
  the same at both treatments, as \code{I(d$tr * x)} is, stops the fit; write
  \code{I(tr * x)}. An offset or weights that read \code{d$tr} are used as
  given. The fit also stops where a term or an offset cannot be
  worked out at the other treatment, as where its value in a row depends on the
  treatment of other rows, which \code{I(tr - mean(tr))}, \code{ave(x, tr)} and
  \code{rank(tr * x)} do: a row's counterfactual changes its own treatment
  alone. Use \code{scale(tr, scale = FALSE)} as a term by itself, or work the
  center out before the fit. Weights may be written so. The counterfactual
  rows follow the fit's own: a row the fit drops is omitted under
  \code{na.omit} and missing under \code{na.exclude} and the default. Where a
  term is missing only at the other treatment, the row's prediction is missing
  under \code{na.exclude} and the default, and the fit stops under
  \code{na.omit}. For a term in \code{bart()} it also stops under the
  default, unless the term is missing in some training rows. An
  offset that replaces a part of the model (see \code{offset_type}) replaces
  it in the counterfactual rows as well. The counterfactual rows read the formula's \code{offset()} terms, and an
  \code{offset} argument given as an expression, on the data with the
  treatment flipped, so that \code{treatment} reads as \code{test} given those
  data, whether or not an offset names the treatment in so many words; an
  \code{offset} given as a vector is the fit's. An offset that does not
  depend on the treatment keeps the values it has in the fit. Under a
  \code{na.action} of your own, what depends on the treatment is worked out
  from the values the function returned. \code{offset_test} adds to the
  terms so read and replaces the argument's. \code{treatment} is a column of
  \code{data} given as a symbol or a string, not an expression. Through a
  function's \code{...}, a variable that holds the column's name is read too,
  unless the variable's own name is a column of \code{data}. Only
  one of \code{test} and \code{treatment} can be supplied.}
  \item{offset_test}{optional vector which will be added to the test
  predictions: one number, or one per row of \code{test}. A missing value on
  a test row the fit keeps is refused under the default, and in a
  \code{treatment} fit; under \code{na.omit} and \code{na.exclude} the row is
  dropped from the test sample. Without it, the formula's \code{offset()}
  terms and the \code{offset} argument are evaluated on the test rows, as
  \code{\link[dbarts]{bart}} reads them. An \code{offset} given as a
  vector, or one that depends on the other rows, as \code{x - mean(x)}, has
  values for the training rows only and is never copied onto the
  test rows, however many there are: unless \code{test} has a column of the
  variable's name, the fit stops and asks for \code{offset_test}, as it does
  for an \code{offset} that names a column
  \code{test} lacks. If the test rows are the training rows, give the same
  vector as \code{offset_test}. Given, it adds to the formula's
  \code{offset()} terms at the test rows, as \code{predict}'s \code{offset}
  does, and takes the place of what the \code{offset} argument would give
  there. For a \code{treatment} fit it defaults to the fit's own
  \code{offset} read at the counterfactual rows, as \code{treatment}
  describes.}
  \item{verbose}{a logical or integer. If \code{FALSE} or non-positive, runs
  quietly. Additional levels of information may be displayed for increasingly
  positive numbers. If negative, all diagnostic information is ignored.
  A positive value also prints, before the chains start, lines about the
  initial fit. For a continuous response: one saying how the BART response
  range is being estimated, one where no BART predictor enters that estimate,
  and one where the range is the response's own because the initial fit is
  not defined on the data, because the fitted range has no width, or because
  it was wider than the response's own; see \code{bart_range}. For a binary
  response: one where the initial probit or logistic regression did not converge, or
  fits a probability of 0 or 1, and the fit starts from zero. That
  \pkg{lme4} is not installed, and that an initial fit failed, are warnings
  and do not depend on \code{verbose}.}
  \item{iter}{positive integer indicating the number of posterior samples to
  draw and return. Includes warmup samples.}
  \item{warmup}{non-negative integer indicating number of posterior samples to
  draw and throw away. Also controls the number of iterations for which
  adaptation is run. The default (half of \code{iter}) is ample for the
  parametric sampler's step size and mass tuning to converge. If \code{iter}
  is shortened, keep \code{warmup} at or above roughly 100 for large-\eqn{n}
  fits with many random-effect levels: under-warming leaves the tuning poor
  and can roughly double the per-iteration cost of the parametric step. The
  diagnostic is \code{fit$adaptation$mean_leapfrog} (mean leapfrog steps per
  transition during sampling; see \sQuote{Value} below) - a high value
  relative to a well-tuned fit indicates under-warming, and \code{print} and
  \code{summary} say so when it is above 30.}
  \item{skip}{one or two positive integers. Every \code{skip} sample will be
  kept, while every other sample will be discarded. The default is 1: an
  iteration draws each part once. A single number is used for both parts of the
  model. In a pair without
  names the first is for BART and the second for the parametric part. The two
  can be named, in either order, as in \code{skip = c(bart = 1, parametric =
  3)}; one that is left out is 1. Any other name is an
  error, and so is a pair with a name for one of the two. Until 0.0-13
  \code{parametric} was named \code{stan}, which still works, with a warning
  once per session, and will be removed in a future release. This argument does
  not impact the number of \code{iter}s returned, unlike a conventional \dQuote{thinning} parameter. The parametric
  element applies to the sampling phase only; warmup keeps one parametric
  transition per sweep so that the parametric block cannot outrun the
  still-growing forest and park the response mean in the random intercepts.
  \sQuote{Tuning the sampler} says when to raise either.}
  \item{chains}{positive integer giving the number of Markov Chains to sample.}
  \item{cores}{positive integer giving the number of threads on which the
  chains run; \code{min(cores, chains)} threads are used. The default is
  \code{getOption("mc.cores")} when that is set, and otherwise the number of
  cores on the machine, no more than \code{chains}, and no more than 2 when
  \command{R CMD check} sets \env{_R_CHECK_LIMIT_CORES_}. Where the cores
  cannot be counted it is 1. A stated value is never capped.
  Draws do not depend on \code{cores}. A fit does not keep it: predictions
  read their own count when they run (see \code{\link{predict.stan4bartFit}}).}
  \item{refresh}{positive integer giving the frequency, in iterations, with
  which progress is printed as the sampler runs when \code{verbose} is above
  1. One line counts every chain.}
  \item{offset_type}{character, experimental; what \code{offset} stands for.
  Under \code{"default"} it is added to the linear predictor. Under the others
  it takes the place of a part of the model, as if that part were known, and
  what is fitted is the model that is left:
  \itemize{
    \item \code{"fixef"} - the fixed effects. The offset, the random effects
    and the BART part are left. The fit is the one of a formula without its
    fixed effects, with the same \code{offset}.
    \item \code{"ranef"} - the random effects. The offset, the fixed effects
    and the BART part are left, as in the fit of a formula without its random
    terms.
    \item \code{"parametric"} - both. The offset and the BART part are left.
    \item \code{"bart"} - the BART part. The offset, the fixed effects and
    the random effects are left. The offset stands for what \code{extract}
    gives as \code{"indiv.bart"} in other fits: the BART part, with the overall
    level at the means of the fixed effects' predictors. A function that goes
    with the predictors as given has its level where they are zero; center
    the predictors first, and use the function that goes with those. For a
    continuous response the fit warns when the response less the offset averages
    more than one standard deviation from 0, a sign that the level is left out.
    Trees are still drawn, and \code{extract} gives them as \code{"trees"}, but
    nothing else depends on them, and \code{"indiv.bart"} stops.
  }
  The residual standard deviation of a continuous response is that of the model
  that is left. An offset that is zero on every row replaces the part as any
  other does: the part is known to be zero. The expected value is the offset
  plus the parts that are left, and so it is on test and counterfactual rows
  and in \code{predict}, each with its own offset. Fixed or random effects
  that are replaced have no draws, asking for them is an error, and their prior
  is not used, with a warning if one was given. Without an offset \code{offset_type} does nothing.}
  \item{seed}{optional integer specifying the desired pRNG
  \link[=set.seed]{seed}; \code{NULL}, the default, sets none.
  \code{NA}, which sets none in 0.0-13, is read as \code{NULL} with a warning
  and is refused from 0.0-15 on.
  Calling \code{\link{set.seed}} beforehand does the
  same, except that a fit given \code{seed} leaves R's generator as it found
  it. See the Reproducibility section below.}
  \item{keep_fits}{Logical that, when false, prevents the sampler from
  storing each draw. Intended to be used with \code{callback}. The fit still
  keeps, for every draw, its in-sample error, \code{sigma}, the fixed effect
  coefficients and the random effects' covariance factor, so that it is checked
  as any other fit is (see \dQuote{Mixing check}) and \code{extract} gives
  \code{sigma}, \code{Sigma}, \code{fixef} and \code{indiv.fixef}. Each value kept takes 8 bytes
  a draw, about 32 KB at 1000 draws in each of 4 chains, so 200 coefficients
  take about 6 MB.}
  \item{save_warmup}{Logical; when \code{FALSE} (the default) the warmup draws
  are not stored. In their place, per chain, the frozen sampler tuning (step
  size and diagonal inverse mass), a warmup-end position snapshot, and a
  thinned trace of the monitored scalars are recorded in the \code{adaptation}
  component of the fit; this is what the 2026 Stan/mixed-model toolchain does
  and cuts the fit object roughly in half at scale (see the storage-policy
  note in \code{docs/design/walnuts.md}). When \code{TRUE}, the full per-draw
  warmup is stored under \code{warmup} as before, and
  \code{include_warmup = TRUE} accessors work; on a default fit those
  accessors raise an informative error.}
  \item{store}{character; how the fitted BART component is retained.
  \code{"fits"} (the default) stores the full \eqn{n \times}{n x}
  draws \eqn{\times}{x} chains \code{bart_train} (and \code{bart_test})
  blocks, as in prior releases. \code{"trees"} instead stores only the kept
  trees and recomputes those blocks on demand through the \code{dbarts}
  predict path; it implies \code{keepTrees} (and errors if \code{bart_args}
  contradicts it with \code{keepTrees = FALSE}). This is an opt-in memory/time
  trade: at rest the fit no longer carries the \code{bart_train} block, which is
  94-98\% of a large fit object (\code{n >= 10000}); in exchange every reader of
  the BART fits pays a recompute cost on access. \code{fitted} streams the
  posterior mean in row blocks, so its peak memory stays bounded, but
  \code{extract} must materialize the whole block (unavoidable) - roughly 15 s
  per call at \code{n = 10000} with 4 chains x 1000 draws, and over a minute at
  \code{n = 50000}. Storing trees costs essentially nothing during sampling,
  and the mixing check reads no fits. The
  saving only exists above a crossover near \code{n = 550}: below it the kept
  trees cost as much as the fits they replace and add latency, so \code{"fits"}
  remains the default and the recommended choice at small \code{n}. Under
  \code{"trees"} the \code{bart_train}/\code{bart_test} components are absent;
  read the BART fits through \code{\link[=stan4bart-generics]{extract}},
  \code{\link[=stan4bart-generics]{fitted}}, or
  \code{\link[=stan4bart-generics]{predict}} instead - those generics work
  unchanged under either setting. A \code{"fits"} fit retaining more than a
  gigabyte of per-draw blocks notes this alternative once per session.}
  \item{callback}{A function of one argument, called at each draw with the
  draw, or an external pointer to a compiled callback written in C++. See the
  Callbacks section below.}
  \item{n.callback.values}{The number of values a compiled callback writes at
  each draw: one positive whole number, required with a compiled callback
  and given with no other.}
  \item{stan_args}{deprecated; its entries are now arguments of
  \code{stan4bart} of the same names (\code{prior}, \code{prior_aux},
  \code{prior_covariance}, \code{QR}, \code{adapt_delta}, \code{init_r}).
  Given, each entry is used as the argument and a warning, once per session,
  names the arguments; an entry also given as an argument is an error, and a
  name that was never one is refused. It will be removed in a future release.}
  \item{bart_args}{optional list, specifying further arguments to BART. See
  details below.}
  \item{prior}{the prior on the fixed effect coefficients, as in
  \code{stan_glmer} of the \code{rstanarm} package; the default is
  \code{normal()}. One of
  \itemize{
    \item \code{normal(location = 0, scale = NULL, autoscale = is.null(scale))}
    \item \code{student_t(df = 1, location = 0, scale = NULL,
    autoscale = is.null(scale))},
    which needs \code{df} of at least 1, since its coefficients are drawn
    through \code{rstanarm}'s approximation to the t distribution, which below
    1 is no longer close to the t
    \item \code{cauchy(location = 0, scale = NULL, autoscale = is.null(scale))}
    \item \code{hs(df = 1, global_df = 1, global_scale = 0.01, slab_df = 4,
    slab_scale = NULL, autoscale = is.null(slab_scale) ||
    isTRUE(is.infinite(slab_scale)))}, the horseshoe: it pulls most coefficients
    close to zero and leaves a few large ones nearly as they are, as long as
    those are not large beside \code{slab_scale}. A smaller
    \code{global_scale} pulls all of them harder, and the slab, a t
    distribution with \code{slab_df} degrees of freedom and scale
    \code{slab_scale}, limits how large one can be. \code{slab_scale = Inf}
    is the horseshoe without a slab
    \item \code{hs_plus(df1 = 1, df2 = 1, global_df = 1, global_scale = 0.01,
    slab_df = 4, slab_scale = NULL, autoscale = is.null(slab_scale) ||
    isTRUE(is.infinite(slab_scale)))}, the horseshoe with a second scale for
    each coefficient, which separates small from large more sharply
    \item \code{laplace(location = 0, scale = NULL,
    autoscale = is.null(scale))}, the
    double exponential distribution, with more mass near its location and in its
    tails than the normal
    \item \code{lasso(df = 1, location = 0, scale = NULL,
    autoscale = is.null(scale))},
    the Laplace prior with one more factor in the scale of every coefficient,
    which is estimated; its prior is chi-square with \code{df} degrees of
    freedom
    \item \code{product_normal(df = 2, location = 0, scale = NULL,
    autoscale = is.null(scale))}, the
    distribution of a product of \code{df} normal variables, a whole number;
    a \code{df} of 1 is the normal prior. Each has standard deviation
    \code{scale}, so the coefficient's is \code{scale^df}, and each is one
    more parameter to sample
  }
  Under \code{hs}, \code{hs_plus} and \code{lasso} the coefficients and their
  scales are also drawn directly, once an iteration, so these priors do not by
  themselves ask for a higher \code{adapt_delta}.

  \code{NULL} is a flat (improper) prior, as in \code{rstanarm}. An argument
  that applies to each coefficient,
  \code{location}, \code{scale}, \code{df}, \code{df1} or \code{df2}, takes one
  value or one for each; the \code{df} of \code{lasso} and the global and slab
  arguments take one.

  A prior written without a \code{scale}, or for \code{hs} and
  \code{hs_plus} without a \code{slab_scale}, follows the data. Its scale is
  2.5, or 1 for \code{product_normal}, times the standard deviation of a
  continuous response over that of the predictor, so the units of neither
  matter; for a binary response it is over that of the predictor alone. The
  response's is taken over the rows of positive weight.

  To give a prior in the response's own units, write its scale: with a response
  in dollars, \code{prior = normal(0, 5000)} has a standard deviation of 5,000
  dollars per unit of the predictor. A scale you write is never rescaled unless
  you add \code{autoscale = TRUE}.

  To keep the scaling and change the number, write the scale and add
  \code{autoscale = TRUE}: \code{prior = normal(0, 1, autoscale = TRUE)} has a
  standard deviation of 1, in place of 2.5, standard deviations of the response
  per standard deviation of the predictor. \code{autoscale = FALSE} with no
  scale takes 2.5 or 1 as it is. For \code{hs} and \code{hs_plus} the scale to
  write is \code{slab_scale}, which alone turns the scaling off:
  \code{hs(global_scale = 0.1)} keeps it. A \code{location} is always read as
  written. \code{print} and \code{summary} of the fit show
  the prior and the scales used.

  Under \code{hs} and \code{hs_plus} it is \code{slab_scale} that is
  multiplied so; \code{Inf}, which has no units, counts as none written.
  \code{global_scale}, a multiple of the residual standard
  deviation in units of the response already, is divided by the predictor's
  standard deviation. With a \code{slab_scale} written, \code{global_scale} is
  not divided either, so put the predictors on one scale first, with
  \code{scale()}, or add \code{autoscale = TRUE}. Under \code{product_normal} the coefficient's standard
  deviation, \code{scale^df}, is what is multiplied, whatever \code{df} is.

  So a prior written without a scale can differ from the one the same call has
  in \code{rstanarm}, which takes 2.5 or 1 as it is; add
  \code{autoscale = FALSE} for that prior. The names above are
  \code{stan4bart}'s own functions also where \code{rstanarm} is attached; a
  prior written \code{rstanarm::normal()} is read as \code{rstanarm} reads it.

  The constructor is written in the
  argument and needs nothing attached, as \code{k = chi(2, Inf)} does in
  \code{bart_args}; a name is bound only where it is called. Passed on through
  a wrapper's \code{...}, it is read where the wrapper's caller wrote it, so a
  local variable there is found, as it is for \code{prior_aux},
  \code{prior_covariance} and \code{bart_args}.

  For a binary response a prior whose scale is written, or that has
  \code{autoscale = FALSE}, is \code{rstanarm}'s under the logit link. Under
  the probit link \code{stan4bart} does not apply \code{rstanarm}'s probit
  factor (\code{dnorm(0) / dlogis(0) = 1.596}), so such a prior has a scale
  about 1.6 times smaller than in \code{rstanarm}; \code{hs} and
  \code{hs_plus}, to which \code{rstanarm} does not apply it either, are the
  same in both.}
  \item{prior_aux}{the prior on the residual standard deviation (continuous
  responses only): \code{exponential(rate = NULL, autoscale = is.null(rate))},
  the default, or \code{normal}, \code{student_t} or \code{cauchy};
  \code{NULL} is a flat (improper) prior, as in \code{rstanarm}. The prior is
  cut off at zero. With location 0 it is a half-normal; with location 5 it is
  centered near 5, and sigma can still be smaller. \code{rstanarm} instead
  keeps sigma above the location. This holds for a prior written
  \code{rstanarm::normal()} too: here sigma can be below its location, in
  \code{rstanarm} itself it cannot. If the
  location is far from what the data say and the scale is small beside it, all
  the chains can stay near the location, with R-hat values near 1; to check,
  fit again with a wider scale. As for
  \code{prior}, one written without a scale follows the data: its scale is the
  standard deviation of the response over the rows of positive weight, and for
  \code{exponential} the rate is 1 over it. To give a prior in the response's
  own units, write its scale or rate: with a response in dollars,
  \code{prior_aux = exponential(1 / 5000)} has a mean of 5,000 dollars. A scale
  or rate you write is never rescaled unless you add \code{autoscale = TRUE},
  which multiplies the scale, or divides the rate, by that standard deviation.
  So to keep the scaling and change the number, write
  \code{prior_aux = exponential(2, autoscale = TRUE)}, whose mean is half the
  standard deviation of the response. In \code{rstanarm} a scale or rate that is not
  written is 1 as it is; \code{autoscale = FALSE} gives that prior.}
  \item{prior_covariance}{the prior on the random effect covariance matrices:
  \code{decov(regularization = 1, concentration = 1, shape = 1, scale = 1,
  autoscale = TRUE)}, the default and the only choice; a prior of another kind,
  such as \code{student_t()} or \code{lkj()}, is refused. \code{shape},
  \code{scale} and \code{autoscale} take one value, or one for each group term,
  where \code{(x || g)} counts as a term for each of its parts and
  \code{diag(x | g)} as one for each of its columns.
  Of the terms with correlated columns, \code{(x | g)} but not
  \code{diag(x | g)}, \code{regularization} takes one value or
  one for each, and \code{concentration} one or one for each column. The terms
  are in the order in which \code{print} of the fit shows them.

  \code{regularization} and \code{concentration} are for a term with correlated
  columns, such as \code{(1 + age | clinic)}, whose columns are the intercepts
  and the slopes. \code{regularization} is about the correlations. At 1, every
  correlation matrix is equally likely. A larger value pulls the correlations
  toward 0, and a value under 1 favors strong ones. \code{concentration} is
  about how the variance of the term is shared between its columns. At 1, every
  split is equally likely. A larger value pulls toward equal shares, and a value
  under 1 favors a split in which one column has most of the variance. With one
  value for each column, a column's share is on average its value over their sum.
  For example, \code{decov(regularization = 2, concentration = c(3, 1))} expects
  a weaker correlation than the default does, and gives the intercepts three
  quarters of the variance on average.

  The order in which you write the columns of a term does not matter:
  \code{(age + dose | clinic)} and \code{(dose + age | clinic)} have the same
  prior. If you give \code{concentration} a value for each column, give them in
  the order of the columns, the intercepts first.

  With \code{autoscale = TRUE} the prior does not depend on the units of the
  predictors in a group term, or on where their zero is. In
  \code{(1 + age | clinic)} the prior reads \code{age} from its mean and in
  standard deviations: the slopes' prior is for a change of one standard
  deviation of \code{age}, and the intercepts' prior is for a clinic at the
  mean \code{age}. A predictor with two values is read as 0 and 1, so a 0/1
  predictor stays as it is, and so do factors. This differs from \code{prior},
  which divides a predictor with two values by its standard deviation too. All results are in the units of
  your data, whatever the prior reads. \code{print} and \code{summary} of the
  fit show the prior of each term and how it read the predictors.

  A term with no intercept, such as \code{(0 + age | clinic)}, or the slope of
  \code{(age || clinic)}, is divided by its standard deviation, or with two values
  by the difference between them, but not centered, since centering would change
  the model. There, and in an
  interaction such as \code{year * treated}, whose \code{treated} effect is
  the effect in year 0, the zero still matters: center such a predictor
  yourself, as in \code{year - 2020}.

  A \code{scale} you write is read in the same way, unlike that of \code{prior}.
  \code{prior = normal(0, 2)} is in the units of the data, but
  \code{decov(scale = 2)} is still for one standard deviation of a predictor,
  unless you add \code{autoscale = FALSE}. This is because \code{scale} is a
  multiple of the residual standard deviation, and one number serves the
  intercepts and the slopes. A prior written \code{rstanarm::decov()} is read
  with each predictor as written, as \code{rstanarm} does. The fit then warns of
  a predictor in a group term whose standard deviation is under 0.001 or over
  1000, and of a slope's predictor, in a term with an intercept, where 0 is
  farther from the data than the data are wide, as for a calendar year.

  With \code{autoscale = FALSE} the prior applies to each predictor exactly as
  written. Use it when you know the size of the slopes in the units of the
  predictor. If \code{dose} is in units where slopes near 0.2 residual standard
  deviations are likely, write
  \code{(1 + dose | clinic)} with
  \code{prior_covariance = decov(scale = 0.2, autoscale = FALSE)}. The same
  \code{scale} is then used for the intercepts, which are for a clinic at
  \code{dose} 0. With \code{autoscale = FALSE}, a predictor whose mean is far
  from 0, or whose standard deviation is far from 1, can give wrong slopes with
  no message.}
  \item{QR}{logical, default \code{FALSE}: whether to fit the fixed effects on
  a QR decomposition of their design matrix, with the coefficients given
  back for your predictors, in the fit and to a \code{callback}. It
  needs two or more fixed predictors. As in \code{rstanarm}, the \code{prior}
  then applies to the coefficients of the rotated predictors. Where the prior
  follows the data, each of these predictors has a standard deviation of 1. The
  coefficients are not easy to interpret, so \code{QR = TRUE} is recommended
  only without an informative prior.}
  \item{adapt_delta}{the acceptance rate the parametric sampler's step size is
  tuned to, a value in \eqn{(0, 1)}, default \code{0.8}. A higher value
  gives a smaller step size and more gradient evaluations per transition; a
  lower value takes larger, cheaper steps. See \sQuote{Tuning the sampler}.}
  \item{max_energy_error}{how large an error one step of the parametric sampler
  may make before it is taken again as several smaller ones, in warmup and in
  sampling: a positive, finite number, default \code{1}. The error is the change
  in the energy of Hamiltonian Monte Carlo, which infinitely small steps would
  leave as it is. The posterior is the same at any value, but a very small one,
  under 0.01, can leave the chain hardly moving. Few models need another than
  the default; see \sQuote{Tuning the sampler}.}
  \item{init_r}{half-width of the interval, centered at zero, that the
  parametric sampler's initial position is drawn from uniformly, on the
  unconstrained scale; at least zero, default \code{2}. The group effects
  start centered: each coefficient's effects have mean zero over the levels
  of its grouping factor.}
  \item{bart_range}{for a continuous response, the range of values the BART
  component is calibrated to: a pair of numbers \code{c(lower, upper)}, or
  the name of an estimate, one of \code{"mixed"}, \code{"lm"}, or
  \code{"response"}. BART states its prior between the two numbers: the prior
  on the sum-of-trees function at any point has its mean at the middle of the
  range and, at the default \code{k = 2}, a standard deviation of a quarter of
  its width. The range is fixed before sampling and is the same for every
  chain.
  \itemize{
    \item \code{"mixed"}, the default - a linear mixed model is fitted first
    to the observations of positive weight: the model's fixed and random terms
    as written, with the BART predictors added as linear terms (an unordered
    factor as indicators of its levels). The range is the smallest and largest
    value of the response, less any offset, less the fixed and random part of
    that fit that belongs to the model as written; the part that belongs to
    the BART predictors is left in. The mixed model is fitted by \pkg{lme4};
    see the subsection on the initial fit below. A model with no random term
    is fitted as a linear model. Where the offset replaces a part of the model
    (see \code{offset_type}), the fit is of the model that is left; where that
    has no effects beside the BART part, or no BART part, nothing is fitted.
    \item \code{"lm"} - the same fit without the random terms. It is the
    choice for large crossed grouping factors, where the mixed model can take
    longer than the sampler itself; in small samples it gives a wider range
    than \code{"mixed"} and a less accurate fit.
    \item \code{"response"} - the range of the response less any offset.
    Nothing is fitted.
  }
  Under \code{"response"} and under a pair, BART's first sweep is fitted to
  the response less any offset, with no part of it assigned to the model's
  own terms.
  An estimated range is never wider than the response's own: where the fit
  would give a wider one, and where the fit cannot be computed, the response's
  own range is used and the \code{range.fallback} component of the result
  says why. A pair is used as it is given, whatever the data, and is the way
  to ask for any other range, for example \code{range(y)}. Where the response
  less any offset takes one value on the observations of positive weight
  there is no range to fix: none is recorded, and BART's own treatment of
  such a response stands. A response that is constant altogether stops the
  fit under the default prior on the residual standard deviation, which is
  scaled by the response's.

  Where a column of the model's own takes one value in each category of an
  unordered BART factor, as a region's median income beside region inside
  \code{bart()}, the factor's indicators and the intercept span it, and the
  initial fit alone would set its coefficient by which categories are left
  without an indicator, that is by the order of the category names. It is
  given instead the slope of the least-squares line through the fit's
  category totals (the part of its fixed effects constant within the
  categories), each category counted once whatever its number of
  observations or weights; the category totals' deviations from the line
  belong to the BART predictors. Several such columns of one factor take
  one least-squares fit. Where the column is constant within the categories
  of two BART factors, those of one lying each within one of the other's
  (states within regions), the line is the finer factor's, each of its
  categories counted once. The coefficient is left as the fit sets it, so
  that the range can still depend on the order of the category names, for a
  column constant only within the joint categories of two factors, for one
  constant within a factor's categories only in combination with other
  columns, and where some combination of the initial fit's other columns,
  other than a constant, is also constant within the factor's categories,
  as the indicators of a second factor are when the categories of both lie
  within those of a coarser grouping.

  A BART factor with many categories makes the initial fit slow and
  memory-hungry: its indicators are a dense block of observations by
  categories. A pair or \code{"response"} fits nothing and avoids it.

  Too narrow a range leaves group-level signal in the random effects that
  belongs to BART, and too wide a one costs accuracy and mixing in small
  samples. The linear terms that stand in for BART in the initial fit cannot
  follow a strongly curved group-level effect, which is a case for giving a
  pair. A binary response has no range, and a value other than the default is
  ignored with a warning.}
}
\details{
  Fits a Bayesian \dQuote{mixed effect} model with a non-parametric Bayesian
  Additive Regression Trees (BART) component. For continuous responses:

  \itemize{
    \item \eqn{Y_i \mid b \sim \mathrm{N}\left(f(X^b_i) + X^f_i\beta +
    Z_ib_{g[i]}, \sigma^2\right)}{Y_i | b ~ N(f(X^b_i) + X^f_i\beta + Z_ib_{g[i]},
    \sigma^2)}
    \item \eqn{b_j \sim \mathrm{N}(0, \Sigma_b)}{b_j ~ N(0, \Sigma_b)}
  }

  where \eqn{b_j} are the \dQuote{random effects} - random intercepts and
  slopes - that correspond to group \eqn{j}, \eqn{g[i]} is a mapping from
  individual \eqn{i} to its group index,  \eqn{f} - a BART sum-of-trees model,
  \eqn{X^b} are predictors used in the BART model, \eqn{X^f} are predictors
  in a parametric, linear \dQuote{fixed effect} component, \eqn{Z} is the 
  design matrix for the random intercept and slopes, and \eqn{sigma} and
  \eqn{Sigma_b} are variance components.
  
  Binary outcome models are obtained by assuming a latent variable that has
  the above distribution, and that the observed response is 1 when that
  variable is positive and 0 otherwise. The response variable marginally has
  the distribution:
  
  \itemize{
    \item \deqn{P(Y_i = 1 \mid b) = \Phi\left(f(X^b_i) + X^f_i\beta +
    Z_ib_{g[i]}\right)}{P(Y_i = 1 | b) = \Phi(f(X_i^b) + X^f_i\beta +
    Z_ib_{g[i]})}
  }
  
  where \eqn{\Phi} is the cumulative distribution function of the standard
  normal distribution.

  
  \subsection{Terminology}{
    As \code{stan4bart} fits a Bayesian model, essentially all components are
    \dQuote{modeled}. Furthermore, as it has two first-level, non-hierarchical
    components, \dQuote{fixed} effects are ambiguous. Thus we adopt:
    \itemize{
      \item \dQuote{fixed} - refers only to the parametric, linear, individual
      level mean component, \eqn{X^f\beta}; these are \dQuote{unmodeled
      coefficients} in other contexts. The draws of it take each column of
      \eqn{X^f} less its mean; see \code{"indiv.fixef"} in
      \code{\link{extract.stan4bartFit}}
      \item \dQuote{random} - refers only to the parametric, linear,
      hierarchical mean component, \eqn{Zb}; these are \dQuote{modeled
      coefficients} in other contexts
      \item \dQuote{bart} - refers only to the nonparametric, individual level
      mean component, \eqn{f(X^b)}
    }
  }
  \subsection{Model Specification}{
    Model specification occurs in the \code{formula} object, according to the
    following rules:
    
    \itemize{
      \item variables or terms specified inside a pseudo-call to \code{bart}
      are used for the \dQuote{bart} component, e.g. \code{y ~ bart(x_1 + x_2)}
      \item variables or terms specified according to \code{\link[lme4]{lmer}}
      syntax are used for the \dQuote{random} effect component, e.g.
      \code{y ~ (1 | g_1) + (1 + x_3 | g_1)}
      \item remaining variables not inside a \code{bart} or \dQuote{bars}
      construct are used for the \dQuote{fixed} effect component; e.g.
      \code{y ~ x_4}
    }
    
    All three components can be present in a single model, however are
    \code{bart} part must present. If you wish to fit a model without one, use
    \code{stan_glmer} in the \code{rstanarm} package instead.

    Factor variables are handled differently in each component. In the
    \code{fixed} and \code{random} components they use the usual
    \code{\link{model.matrix}} contrasts and \code{lme4} grouping-factor
    machinery, respectively. In the \code{bart} component a factor is encoded
    as \link[dbarts]{dbarts}'s categorical splits: a single column whose tree
    prior chooses level subsets to split on, rather than one indicator column
    per level. Consequently \code{extract(type = "varcount")} reports one row
    per factor, named by the factor's variable name, not one row per level.
    A factor level in \code{newdata} (to \code{predict}) or \code{test} that
    was not observed when fitting is an error for a \code{bart} factor; this
    is unlike the \code{random} component, where an unseen grouping level is
    handled per \code{sample_new_levels} in \code{\link{extract}}.
  }
  \subsection{Additional Arguments}{
    The parametric part of the model is configured by \code{prior},
    \code{prior_aux}, \code{prior_covariance}, \code{QR}, \code{adapt_delta}
    and \code{init_r}, which follow \code{rstanarm}'s names and meanings, and
    by \code{max_energy_error}; the BART part is configured by
    \code{bart_args}. \code{stan4bart} no longer uses Stan:
    the parametric component is sampled by a gradient-based WALNUTS sampler
    driven by a hand-derived analytic log-posterior gradient. The prior
    constructors (\code{normal}, \code{student_t}, \code{cauchy},
    \code{exponential}, \code{decov}) are written inside the argument that
    takes them; see the help page for \code{stan_glmer} in the \code{rstanarm}
    package for what each means. There is no prior on an intercept: BART
    carries it. \code{bart_args} is similar to
    \code{\link[dbarts]{bart}}, but not identical, as \code{stan4bart}
    constructs its own model internally. A name \code{stan4bart} sets itself
    or that could not apply is an error naming where the setting is made,
    rather than being dropped: \code{n.samples}, \code{n.burn},
    \code{n.chains} and \code{n.thin} are \code{iter}, \code{warmup},
    \code{chains} and \code{skip}; \code{seed} and \code{rngSeed} are
    \code{stan4bart}'s own \code{seed} argument, which seeds both components;
    \code{verbose}, \code{printEvery} and
    \code{printCutoffs} are \code{verbose}; each chain runs on one thread,
    \code{cores} setting how many run at once, with the sampler's state kept
    by \code{stan4bart}, so \code{n.threads}, \code{updateState} and
    \code{testFitParallelCutoff} are refused (the last routes a chain's test
    fit to threads beyond one per chain); \code{keepTrainingFits} and \code{keepFits} are refused because
    the fits are always kept, \code{store = "trees"} dropping them from the
    fit and \code{keep_fits = FALSE} storing no fits; and \code{categoricalExhaustiveCap} and
    \code{sparseDensityThreshold} are refused because they belong to a
    grow-from-root scan and sparse designs, which \code{stan4bart} does not
    use. \code{control}, \code{data} and \code{parentEnv} are refused too:
    \code{stan4bart} builds the BART control and data itself, so give the
    control's settings as \code{bart_args} entries.

    Four settings of the sampler are for measurement and debugging and are not
    arguments. The option \code{stan4bart.ridge_move} (default \code{TRUE})
    switches the exact slice move that draws the random-effect scale once per
    sweep along the curve that rescales a grouping factor's standard
    deviation; the option \code{stan4bart.level_move} (default \code{TRUE})
    switches the exact move that draws, once per sampling iteration, the level
    the BART component shares with the intercepts of every random-effect term
    whose design holds a constant, moving the BART component by an amount and
    those intercepts, together, by the same amount in the opposite direction;
    the option \code{stan4bart.coef_move} (default \code{TRUE}) switches the
    exact draws, once per sampling iteration, of the coefficients under
    \code{hs}, \code{hs_plus} and \code{lasso}, of their scales and of the
    residual standard deviation, each given the others;
    the option \code{stan4bart.save_raw_parameters} (default \code{FALSE}),
    when \code{TRUE}, keeps the raw rows of the stored
    parametric draw and its placeholder diagnostic rows. The raw rows of the
    group terms are for their predictors as \code{prior_covariance} reads
    them.

    Until 0.0-13 these entries were given as one list, \code{stan_args}. It is
    deprecated and used as the arguments: each entry named \code{prior},
    \code{prior_aux}, \code{prior_covariance}, \code{QR},
    \code{adapt_delta} or \code{init_r} goes to the argument of that name, with
    one warning a session naming them. \code{prior_intercept},
    \code{adapt_gamma}, \code{adapt_kappa}, \code{adapt_t0},
    \code{adapt_init_buffer}, \code{adapt_term_buffer}, \code{adapt_window},
    \code{stepsize}, \code{stepsize_jitter} and \code{max_treedepth}
    configured Stan and have no analog under WALNUTS; they are accepted so that
    existing scripts do not error, are ignored, and a warning names each one
    supplied. Any other name is an error that names the accepted ones.

    BART arguments include:
    \itemize{
      \item further arguments to \code{\link[dbarts]{dbartsControl}} that are not
      specified by \code{stan4bart}, such as \code{keepTrees}; keeping trees can be costly in terms of memory, but is
      required to use \code{\link[=stan4bart-generics]{predict}}
      \item \code{n.trees}, the number of trees, and \code{n.cuts} and
      \code{useQuantiles}, which place the cut points; each is a setting of
      the model or the data and not of the control. \code{n.cuts} is one
      number, one for each column of the \code{bart} part, or values by name,
      as in \code{n.cuts = c(x1 = 10, .default = 100)}
      \item the prior arguments of \code{\link[dbarts]{dbartsSpec}} -
      \code{leaf.prior} and the tree prior's \code{power}, \code{base} and
      \code{split.probs}. These are \emph{expressions},
      not values: \code{dbarts} resolves them in its own prior vocabulary
      (see \code{\link[dbarts]{dbartsPriors}}), so a bare
      \code{leaf.prior = normal(k = chi(1.25, Inf))} works whether or not
      \code{dbarts} is attached. They must be written literally in the
      \code{stan4bart} call, since \code{bart_args} is read off it
      unevaluated; a prior assembled beforehand has to be built with
      \code{dbarts::dbartsPriors$...} instead
      \item the remaining model-level arguments of
      \code{\link[dbarts]{dbartsSpec}} - \code{proposal.probs}
      and \code{monotone}. Unlike the priors these are ordinary
      values, evaluated in the caller's frame like any other argument
      \item \code{interactions} and \code{blocks}, dbarts's forest vocabulary
      (see \code{\link[dbarts]{dbartsForests}}). Written as a call inside
      \code{bart_args}, such as \code{interactions(max.order = 1)}, they
      resolve to the dbarts constructor whether or not \code{dbarts} is
      attached, and are evaluated in the caller's own frame, so a local
      variable referenced inside the call is found, also where \code{bart_args}
      is passed on through a wrapper's \code{...}. A specification
      assembled beforehand has to be built with
      \code{dbarts::dbartsForests$...} instead
      \item \code{k}, shorthand for \code{leaf.prior = normal(k = k)}. It is a
      value too, not an expression, so it does not see \code{dbarts}'s
      prior-evaluation environment; write the prior out in full when that
      matters. Supplying both \code{k} and \code{leaf.prior} is an error
    }
    \code{sigma}, \code{resid.prior}, \code{resid.dist}, and \code{variance}
    are \emph{not} accepted: the parametric component draws the residual
    standard deviation and the BART component conditions on it, so the forest
    holds its own error scale fixed and has no residual model to configure.
    Neither is \code{family}, whatever its value: the BART family follows
    \code{stan4bart}'s own \code{family} argument (\code{"gaussian"},
    \code{"probit"} or \code{"logistic"}), and the remaining \code{dbarts}
    families are not wired into the two-block sampler.
  }
  \subsection{The initial fit and lme4}{
    Before sampling, the model is fitted once without its BART component: for
    a continuous response whose range is estimated, \code{"mixed"} or
    \code{"lm"}, to fix the range BART is calibrated to (see
    \code{bart_range}) and the values the first sweep starts from, and for a
    binary response to give the first sweep the values it starts from. Where
    the model has random terms this is a mixed model, fitted by \pkg{lme4}
    when it is installed: that of \code{\link[lme4]{lmer}} for a continuous
    response and of \code{\link[lme4]{glmer}} for a binary one.

    lme4 is a suggested package. Without it, a continuous model with random
    terms takes the response's own range and a binary one starts from a probit
    or logistic regression, by its link, on its fixed effects alone, each with
    a warning. The fit is then
    not the one obtained with lme4 installed, including under a fixed seed;
    results can also differ between versions of lme4. What that costs was
    measured on simulated data of 500 rows with a random intercept on groups
    of 4 or of 25, ten data sets each, fitted with four chains of 1000 warmup
    and 1000 kept draws. Without lme4 a continuous response was given a range
    1.3 to 1.4 times as wide. The error of its fitted mean was 1.5 percent
    higher with groups of 4 and 0.5 percent higher with groups of 25, where a
    second seed with lme4 moved it by 1.0 and 0.7 percent, and the fitted
    mean's effective sample size was 20 and 13 percent lower, where a second
    seed moved it by 8 and 1 percent. The error of a binary response's fitted
    probabilities moved by 0.7 percent or less, and by 0.4 percent or less at
    a second seed with lme4.

    A model with no random term never uses lme4. Where lme4's fit stops, or
    returns estimates that are not finite, a warning says so and the fit
    proceeds as it does without lme4, a binary one from a start of zero. The
    initial fits were checked against \code{lmer} and \code{glmer} of lme4
    2.1.0 and 1.1-35.5.
  }
  \subsection{Reproducibility}{
    Every chain runs in one \pkg{dbarts} sampler, which runs the chains on
    \code{min(cores, chains)} threads, and each chain draws from generators
    of its own: its parametric part's and its BART part's. Their seeds are
    drawn from R's generator when the fit starts, after
    \code{\link{set.seed}(seed)} when \code{seed} is given, and each depends
    only on what was drawn and the chain's number. So draws do not depend on
    \code{cores}, and chain \eqn{c} of a fit is the same at the same seed
    whatever the number of chains; chain 1 is the one-chain fit.
    An unseeded fit advances R's generator; a seeded one puts it back
    afterwards.

    A failure in a chain, such as a parametric draw that is not finite, stops
    every chain and is reported as an error naming the chain. An interrupt
    stops every chain within about one iteration.
  }
  \subsection{Callbacks}{
    Callbacks can be used to avoid expensive memory allocation, aggregating
    results as the sampler proceeds instead of waiting until the end. A callback
    function takes one argument, the draw, a list with the same fields and
    names as a compiled callback's draw (below):
    \itemize{
      \item \code{yhatTrain} - BART predictions of the expected value of the
      training data, conditioned on the parametric component's values. They hold
      the level at the means of the fixed effects' predictors, so to add the
      fixed effects by hand, first take from each column its mean over the rows
      fit
      \item \code{yhatTest} - when applicable, the same values as above but
      for the test data; \code{NULL} otherwise
      \item \code{parameters} - named vector of parametric-component samples,
      including fixed and random effects and variance parameters; the fixed
      effects are those of your predictors, as \code{extract} gives them, also
      with \code{QR = TRUE}
      \item \code{chain} - the draw's chain number
      \item \code{iteration} - the draw's iteration, counted from 1 at the
      first warmup draw to \code{iter}
      \item \code{isWarmup} - \code{TRUE} for a warmup draw
    }
    A function of exactly three arguments is read as in \pkg{stan4bart}
    0.0-13, and passed \code{yhatTrain}, \code{yhatTest} and
    \code{parameters} in that order, with a warning. This form is deprecated
    and will be refused from 0.0-15.

    The callback is called on the main R thread at every draw, warmup
    included. It sees each chain's draws in order, with the chains' draws
    interleaved, so a callback that keeps state for each chain reads
    \code{chain}. The chains run on their threads for up to 100 iterations at
    a time, and the callback then reads those draws from storage. With
    \code{keep_fits = FALSE} fewer iterations run at a time when the fits are
    large, so that storage keeps all chains' training and test fits near a
    million numbers (8 MB), and never less than one draw; the draws are the
    same whatever the number.

    The callback returns a numeric vector (integer or logical results are
    converted) or \code{NULL}, of the same length
    at every draw; a result of another length stops the fit. Its results are
    kept in \code{fit$callback}, an array of the result's own dimensions,
    then the sampling iterations, then the chains, named after the first
    result. With \code{save_warmup = TRUE} the warmup draws' results are kept
    in \code{fit$warmup$callback}.

    A compiled callback is a C++ function, given to \code{callback} as an
    external pointer, with the number of values it writes at each draw as
    \code{n.callback.values}. It is called at each draw on the thread that runs
    the chain, so the chains do not stop for it. It has the type
    \code{stan4bart_callback}, declared in the header
    \file{stan4bart/callback.h}:
    \preformatted{int f(const stan4bart_draw& draw, stan4bart_draw_result& result)}
    \code{draw} holds what an R callback is passed, under the same names:
    \code{yhatTrain} and \code{yhatTest}, the BART component's training and
    test fits, \code{yhatTest} \code{NULL} without test rows;
    \code{parameters}, the parametric values, with their names in
    \code{parameterNames}; \code{chain} and \code{iteration}, both counted
    from 0, as C++ counts, the iteration from the first warmup draw (an R
    callback is passed the same two counted from 1, and the error naming a
    failed draw counts from 1 as well); \code{isWarmup}, nonzero
    for a warmup draw; and the lengths \code{numObservations},
    \code{numTestObservations} and \code{numParameters}, which an R vector
    carries itself. The callback writes
    its \code{result.length} values to \code{result.values} and returns 0. A
    negative value reports a failure, and positive values are reserved; any
    value other than 0 stops the fit with an error naming the chain, the
    iteration and the value. Both are valid only during the call. A field
    appended to \code{stan4bart_draw} by a later \pkg{stan4bart} is tested with
    \code{STAN4BART_DRAW_HAS(&draw, field)}, which takes a pointer.

    There are two ways to build the pointer. In an R script,
    \code{RcppXPtrUtils::cppXPtr(code, depends = "stan4bart", includes =
    "#include <stan4bart/callback.h>")} compiles \code{code}, which must start
    with the function's signature, with no comment or helper before it (put
    helpers in \code{includes}), no \code{static}, \code{inline} or
    \code{noexcept}, and references rather than pointers in the argument list;
    otherwise \code{cppXPtr} stops with \code{"isFunction(code) is not TRUE"}.
    In C++ compiled otherwise, such as with \code{Rcpp::sourceCpp} or in a
    package, \code{stan4bart_makeCallbackPointer(f, context)} from the header
    builds the pointer, where \code{context} is an external pointer, whose held
    address the callback reads as \code{result.context}, or
    \code{R_NilValue}; include R's headers, for instance through
    \file{Rcpp.h}, before \file{stan4bart/callback.h}. A pointer is checked
    when given: one that records another signature or was built against
    another major version of the header is refused.

    The callback runs on one of \pkg{stan4bart}'s threads whenever several
    chains run at once, so it must not call R in any way: it allocates no R
    object, prints nothing, raises no R error and draws no random numbers, and
    uses no \pkg{Rcpp} type that holds an R object, such as
    \code{NumericVector}. The same rule holds with one thread. Calls for
    different chains can run at the same time; a callback that writes to
    shared memory through its context synchronizes those writes itself, while
    writes to \code{result.values} need no lock. No C++ exception should
    leave the callback: catch it inside the body and return a negative value.
    One that does leave stops the fit with its message, but an exception
    cannot cross between separately built libraries on every platform.

    A pointer holds the address of a function in the library that defines it,
    so it is valid only while that library stays loaded: create it in the
    session that fits the model, right before the fit, and after reinstalling
    \pkg{stan4bart} restart R before creating it. A fit does not keep it, and
    one restored from a saved session is refused. The results are kept as an R
    callback's, in \code{fit$callback} and \code{fit$warmup$callback}, with
    \code{n.callback.values} values for each draw; a value the callback does
    not write is \code{NA}. The draws are those of a fit without a callback.
  }
  \subsection{Serialization}{
    At present, \code{stan4bart} models cannot be safely \code{\link{save}}d
    and \code{\link{load}ed} in a way that the sampler can be restarted. This
    feature may be added in the future.
  }
  \subsection{Mixing check}{
    After each fit, the split rank-normalized R-hat (Vehtari et al., 2021, as
    \code{posterior::rhat}) is computed for \code{sigma} (not for a binary
    response), for the standard deviations of each grouping factor's random
    effects, for \code{fit} and for each fixed effect coefficient
    (\dQuote{\var{column} coef}). \code{fit} is each draw's in-sample root mean squared
    difference between the expected value and the response (on the probability
    scale for a binary response), weighted by \code{weights} when given, so
    that a row of weight 0 does not count. Individual group effects and trees are
    not checked. No warning is issued; \code{summary} prints all of
    them, as values with no flag (see
    \code{\link{summary.stan4bartFit}} for how to read them). A single chain
    is checked by comparing its halves.
    Only the saved draws are read, never warmup, and a quantity that cannot be
    compared, such as one with fewer than four draws per chain, is not
    checked. \code{fit} is taken in the sampling loop, from each draw as it is
    made, and stored per draw as \code{fit_rmse}, so no block of fits is built
    when the fit ends, whatever the response, \code{store}, offset or missing
    data. A fit made with \code{keep_fits = FALSE} keeps the draws of
    \code{sigma}, of the fixed effect coefficients and of the random effects'
    covariance factor for the check,
    and is checked as the same fit with its draws kept.
  }
}
\section{Tuning the sampler}{
  The defaults suit most models. Of the settings below only the number of
  trees changes the model; the others change how well, and how fast, the same
  posterior is sampled.

  \strong{What to look at first.} \code{summary} prints the R-hat of the
  coefficients, of the standard deviations and of the fit. Values near 1, below
  1.01 say, mean that the chains agree; \code{sigma} and \code{fit} are often
  above it. Then look at the quantity you will report, such as a coefficient, an
  average prediction or a treatment effect.
  \code{\link[=stan4bart-generics]{extract}} with \code{combine_chains = FALSE}
  gives its draws by chain, \code{\link[dbarts]{rhat}} its R-hat, and
  \code{posterior::ess_bulk} its effective draws, of which 100 for each chain
  are a usual minimum. Judge the fit by that quantity. A coefficient can
  trade off with the group effects, as that of \code{x} in \code{x + (1 + x | g)}
  does with the slopes of a few groups. It can then wander, with a high R-hat,
  while fitted values and contrasts are settled. That matters only if you
  report the coefficient.

  \strong{What to change, in this order.}
  \itemize{
    \item \emph{More iterations or chains}: \code{iter}, half of which is warmup,
    and \code{chains}. This helps every quantity, and the time grows in
    proportion. If R-hat falls as \code{iter} grows, the chains are only slow. If
    it does not, use the setting below that fits.
    \item \emph{More parametric draws}, as in
    \code{skip = c(bart = 1, parametric = 3)}, when coefficients or group
    standard deviations are slow and the fitted values are not. Each iteration
    then draws the parametric part three times and keeps the last. One such draw
    usually takes less time than drawing the trees, so this costs little
    with many trees, and more with many group effects. It does not help what waits
    for the trees, as \code{sigma} can.
    \item \emph{A higher \code{adapt_delta}}, 0.95, where the R-hat of a
    coefficient or a group standard deviation is still high. With the prior
    \code{product_normal()} try this first. The parametric sampler takes smaller steps, and more of them,
    so a draw takes longer. Values nearer 1 can make a fit worse, since a path
    has a limited number of steps.
    \item \emph{More for the trees}, when fitted values are slow, which no setting
    of the parametric part mends. More chains and iterations do most. More trees,
    \code{n.trees} in \code{bart_args}, often help the chains agree, but take
    longer and are another model. \code{skip = c(bart = 5, parametric = 1)} costs
    less time and memory than five times the iterations, and gives fewer
    effective draws. Averages over many rows settle much sooner than single rows.
    \item \emph{Another \code{max_energy_error}}, seldom, for a posterior that
    the settings above do not help. A lower value takes finer steps, and often
    gives fewer effective draws; a higher one lets coarser steps stand. Compare
    the effective draws of the quantity you will report before you keep either.
    For a chain that stays long where a group standard deviation is large, more
    parametric draws or a higher \code{adapt_delta} are the settings to try.
  }
  If a message says that the parametric sampler took many steps, see
  \code{warmup} first. A high \code{adapt_delta} or a low
  \code{max_energy_error} brings it too, and it is then no sign of trouble.
}
\value{
  Returns a list assigned class \code{stan4bartFit}. Has components below, some
  of which will be \code{NULL} if not applicable.
  
  Input values:
  \item{\code{y}}{response vector}
  \item{\code{weights}}{weights vector or null}
  \item{\code{offset}}{offset vector or null}
  \item{\code{frame}}{joint model frame for all components}
  \item{\code{formula}}{formula used to specify the model, with any \code{.}
  written out}
  \item{\code{na.action}}{supplied na.action; the default is recorded by
  its name, \code{"na.keepPredictors"}}
  \item{\code{call}}{original call}
  
  Stored data:
  \item{\code{bartData}}{\code{\link[dbarts:dbartsData]{data}} object used for BART
  component}
  \item{\code{X}}{fixed effect design matrix or NULL}
  \item{\code{X_means}}{column means of fixed effect design matrix when
  appropriate}
  \item{\code{reTrms}}{random effect \dQuote{terms} object when applicable, as
  used by \code{\link[lme4]{lmer}}}
  \item{\code{test}}{named list when applicable, having components \code{X} and
  \code{reTrms}; test data for BART is added to the \code{bartData} result}
  \item{\code{treatment}}{treatment vector, when applicable}
  
  Results, better accessed using \code{\link[=stan4bart-generics]{extract}}:
  \item{\code{bart_train}}{samples of individual posterior predictions for BART
  component; absent (recomputed from the kept trees on access) when
  \code{store = "trees"}}
  \item{\code{bart_test}}{predicted test values for BART component, when
  applicable; likewise absent under \code{store = "trees"}}
  \item{\code{bart_varcount}}{BART variable counts}
  \item{\code{parametric}}{draws of the parametric part, an array of parameters
  by iterations by chains; absent when \code{keep_fits = FALSE}. Until 0.0-13
  it was named \code{stan}, here and in \code{warmup}. \code{fit$stan} and
  \code{fit$warmup$stan} still work, with a warning once per session, and will
  be removed in a future release; \code{names(fit)} has the new name alone. A
  fit saved by an earlier version can be read by either name}
  \item{\code{sigma}}{samples of residual standard error; not present for
  binary outcomes}
  \item{\code{k}}{samples of the leaf sensitivity parameter; only present when
  it is modeled}
  \item{\code{ranef}}{samples of random effects, or modeled coefficients; will
  be a named list, with effects for each grouping factor, those of all of its
  terms together}
  \item{\code{Sigma}}{samples of covariance of random effects; also a named list
  with one element for each group term, two for \code{(x || g)} and one, with
  zeros off its diagonal, for \code{diag(x | g)}}
  \item{\code{fixef}}{samples of the fixed effects, or unmodeled coefficients}
  \item{\code{callback}}{samples returned by an optional callback function}
  
  Other items:
  \item{\code{prior}, \code{prior_aux}}{the priors on the fixed effect
  coefficients and on the residual standard deviation, each as the list its
  constructor makes, with \code{dist} \code{"flat"} for a flat one, and
  \code{QR} \code{TRUE} under \code{QR = TRUE}. One scaled
  by the data also holds the standard deviation of the response,
  \code{sd_y}, and the scales used, \code{adjusted_scale}, or
  \code{adjusted_global_scale} and \code{adjusted_slab_scale} for \code{hs}
  and \code{hs_plus}. \code{prior} is \code{NULL} for a model without
  fixed effects, \code{prior_aux} for a binary response}
  \item{\code{prior_covariance}}{the prior on the covariances of the group
  effects, as the list \code{decov} makes, for a model with group terms. It also
  holds \code{predictor_center} and \code{predictor_scale}, lists with one
  element for each group term, or for each column of a \code{diag(x | g)}: for
  each column of the term, the value the prior
  took off it and the one it divided it by, 0 and 1 for a column read as it is}
  \item{\code{mixing}}{named vector of the split R-hats of the checked
  quantities: \code{sigma}, one \dQuote{\var{group} sd} per grouping factor,
  or, for a factor with several predictors, one \dQuote{\var{group} sd
  \var{predictor}} for each, \code{fit}, and one \dQuote{\var{column} coef}
  per fixed effect coefficient; \code{NA} for one that could not be computed}
  \item{\code{fit_rmse}}{iterations by chains matrix of each draw's in-sample
  root mean squared difference between the expected value and the response
  (on the probability scale for a binary response), over the rows the fit
  used, weighted by \code{weights}: the square root of the sum of the
  weighted squared differences over the sum of the weights, so that a row of
  weight 0 does not count; present also when \code{keep_fits = FALSE}}
  \item{\code{kept_pars}}{present only when \code{keep_fits = FALSE}: the
  draws of \code{sigma} (row \code{aux.1}), of the fixed effect coefficients
  (rows \code{beta.}) and of the random effects' covariance factor (rows
  \code{theta_L.}), an array of parameters by
  iterations by chains, from which \code{extract} gives \code{sigma},
  \code{Sigma} and \code{fixef}}
  \item{\code{warmup}}{a list of warmup samples, containing the same objects in
  the results subsection; present only when \code{save_warmup = TRUE}}
  \item{\code{adaptation}}{present when warmup was run and \code{save_warmup} is
  \code{FALSE}. A list with, per chain, the frozen \code{step_size}, the diagonal
  \code{inv_mass}, the mean number of leapfrog (gradient evaluation) steps per
  transition during the sampling phase (\code{mean_leapfrog}) and during
  warmup (\code{mean_leapfrog_warmup}) - the runtime-relevant tuning
  diagnostic; a high \code{mean_leapfrog} relative to a well-tuned fit
  indicates under-warming (see the \code{warmup} argument above) - a
  warmup-end \code{snapshot} of the parametric draw, and a \code{trace} (a
  thinned warmup trace of the monitored scalars: the rows of
  \code{parametric} and the BART \code{sigma}) for a qualitative where-did-it-stabilize
  plot}
  \item{\code{range.bart}}{for a continuous response, the pair
  \code{c(lower, upper)} the BART component is calibrated to, the same for
  every chain; \code{NULL} for a binary response, and for a response that,
  less any offset, takes one value on the observations of positive weight}
  \item{\code{range.route}}{how that range was asked for: \code{"mixed"},
  \code{"lm"}, \code{"response"}, or \code{"supplied"} for a pair}
  \item{\code{range.fallback}}{present only where the range is the response's
  own although another was asked for: \code{"lme4"}, it is not installed;
  \code{"undefined"}, the initial fit is not defined on these data or its
  range has no width;
  \code{"failed"}, the initial fit raised an error; or \code{"wider"}, the
  fitted range was wider than the response's own}
  \item{\code{range.info}}{a list describing the initial fit behind the range:
  the number of observations \code{n} and of fixed columns \code{p} it used;
  \code{fit}, one of \code{"lme4"}, \code{"linear"}, or \code{"none"}; the
  names of the BART columns \code{added}, of the columns \code{dropped} as
  linear combinations of earlier ones, and of the BART factors \code{left.out}
  because they are nested in a grouping factor; \code{share}, for each BART
  factor beside which a model column, or a combination of columns, is constant
  within its categories, a character vector naming those columns, each named
  \code{"shared"} where it took the category share (its coefficient does not
  depend on how the categories are named) and \code{"withheld"} where the share
  was not made (the range may then depend on the order of the names), and
  \code{NULL} when there is none or no initial fit was made; and the fit's
  variance parameters \code{theta}, for the predictors of the group terms as
  \code{prior_covariance} reads them, and \code{sigma}, with the optimizer's
  \code{message}. All of it describes the initial fit, and is reported even
  where the range then falls back to the response's own}
  \item{\code{sampler.bart}}{present when \code{keepTrees} is \code{TRUE}: one
  BART sampler, a \code{\link[dbarts]{dbartsSampler}}, holding the kept trees of
  every chain. Read by \code{\link[=stan4bart-generics]{predict}}, by
  \code{extract} and \code{fitted} under \code{store = "trees"}, and by
  \code{extract(type = "trees")}. The sampler does not survive a reload; it is
  rebuilt from \code{state.bart} the first time it is needed and kept in
  \code{bart_env}, and the same happens when this element is removed. A saved
  fit holds a copy of the training data in the sampler, so removing both,
  \code{fit$sampler.bart <- NULL} and \code{fit$bart_env$ptr <- NULL}, just
  before \code{saveRDS} makes the file smaller. The cost is the rebuild. It
  leaves R's random number generator as it was, so the first prediction after a
  reload has the draws it would have had before}
  \item{\code{state.bart}}{present when \code{keepTrees} is \code{TRUE}: the
  sampler's stored state, holding every chain, from which the sampler is
  rebuilt}
  \item{\code{bart_env}}{present when \code{keepTrees} is \code{TRUE}: an
  environment whose element \code{ptr} holds the rebuilt sampler. It is
  shared by every copy of the fit and saved with it}
}
\author{
  Vincent Dorie: \email{vdorie@gmail.com}.
}
\seealso{
  \code{\link[dbarts]{bart}}, \code{\link[lme4]{lmer}}, and \code{stan_glmer} in the 
  \code{rstanarm} package
}
\examples{
# simulate data (extension of Friedman MARS paper)
# x consists of 10 variables, only first 5 matter
# x_4 is linear
f <- function(x)
  10 * sin(pi * x[,1] * x[,2]) + 20 * (x[,3] - 0.5)^2 +
      10 * x[,4] + 5 * x[,5]

set.seed(99)
sigma <- 1.0

n <- 100
n.g.1 <- 5L
n.g.2 <- 8L

# sample observation level covariates and calculate marginal mean
x <- matrix(runif(n * 10), n, 10)
mu.bart  <- f(x) - 10 * x[,4]
mu.fixef <- 10 * x[,4]

# varying intercepts and slopes for first grouping factor
g.1 <- sample(n.g.1, n, replace = TRUE)
Sigma.b.1 <- matrix(c(1.5^2, .2, .2, 1^2), 2)
b.1 <- matrix(rnorm(2 * n.g.1), n.g.1) \%*\% chol(Sigma.b.1)

# varying intercepts for second grouping factor
g.2 <- sample(n.g.2, n, replace = TRUE)
Sigma.b.2 <- as.matrix(1.2)
b.2 <- rnorm(n.g.2, 0, sqrt(Sigma.b.2))

mu.ranef <- b.1[g.1,1] + x[,4] * b.1[g.1,2] + b.2[g.2]

y <- mu.bart + mu.fixef + mu.ranef + rnorm(n, 0, sigma)

df <- data.frame(y, x, g.1, g.2)

fit <- stan4bart(
    formula = y ~
        X4 +                         # linear component ("fixef")
        (1 + X4 | g.1) + (1 | g.2) + # multilevel ("ranef")
        bart(. - g.1 - g.2 - X4),    # use bart for other variables
    verbose = -1, # suppress ALL output
    # low numbers for illustration
    data = df,
    chains = 1, iter = 10, bart_args = list(n.trees = 5))

# posterior means of individual expected values
y.hat <- fitted(fit)

# posterior means of the random effects
ranef.hat <- fitted(fit, type = "ranef")

# Priors in the response's own units: a scale or rate that is written is read
# as written, here a standard deviation of 10 for the coefficient and a mean of
# 2 for sigma.
# Without one, as in the fit above, the prior follows the data.
fit <- stan4bart(
    y ~ X4 + (1 | g.2) + bart(. - g.1 - g.2 - X4), data = df,
    prior = normal(0, 10), prior_aux = exponential(1 / 2),
    verbose = -1, chains = 1, iter = 10, bart_args = list(n.trees = 5))
fit # shows the priors used

# The same scaling by the data as the default's, with another number: 1
# standard deviation of the response, in place of 2.5, per one of the predictor.
fit <- stan4bart(
    y ~ X4 + (1 | g.2) + bart(. - g.1 - g.2 - X4), data = df,
    prior = normal(0, 1, autoscale = TRUE),
    verbose = -1, chains = 1, iter = 10, bart_args = list(n.trees = 5))
fit

# The prior on how much the groups' slopes differ, for a change of X4 as it is
# written: slopes that differ by about half the residual standard deviation.
fit <- stan4bart(
    y ~ X4 + (1 + X4 | g.1) + bart(. - g.1 - g.2 - X4), data = df,
    prior_covariance = decov(scale = 0.5, autoscale = FALSE),
    verbose = -1, chains = 1, iter = 10, bart_args = list(n.trees = 5))
fit

# The same number for a change of one standard deviation of X4, whatever its
# units.
fit <- stan4bart(
    y ~ X4 + (1 + X4 | g.1) + bart(. - g.1 - g.2 - X4), data = df,
    prior_covariance = decov(scale = 0.5),
    verbose = -1, chains = 1, iter = 10, bart_args = list(n.trees = 5))
fit

\dontrun{
# A compiled callback: the mean of the test fits at each draw, compiled in
# this session, right before the fit. Nothing in it may call R.
mean_code <- "int testMean(const stan4bart_draw& draw, stan4bart_draw_result& result) {
  double sum = 0.0;
  for (size_t i = 0; i < draw.numTestObservations; ++i) sum += draw.yhatTest[i];
  result.values[0] = sum / draw.numTestObservations;
  return 0;
}"
test_mean <- RcppXPtrUtils::cppXPtr(mean_code, depends = "stan4bart",
                                    includes = "#include <stan4bart/callback.h>")
fit <- stan4bart(y ~ X4 + (1 | g.2) + bart(. - g.1 - g.2 - X4),
                 data = df[1:80, ], test = df[81:100, ], chains = 2,
                 callback = test_mean, n.callback.values = 1)
dim(fit$callback) # 1 x iterations x chains

# The same with Rcpp::sourceCpp, through the header's helper
Rcpp::sourceCpp(code = paste0("
// [[Rcpp::depends(stan4bart)]]
#include <Rcpp.h>
#include <stan4bart/callback.h>
", mean_code, "
// [[Rcpp::export]]
SEXP test_mean_callback() {
  return stan4bart_makeCallbackPointer(testMean, R_NilValue);
}"))
fit <- stan4bart(y ~ X4 + (1 | g.2) + bart(. - g.1 - g.2 - X4),
                 data = df[1:80, ], test = df[81:100, ], chains = 2,
                 callback = test_mean_callback(), n.callback.values = 1)
}
}
