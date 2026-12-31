# stan4bart 0.0-14

## Sampler

* The level the BART fit shares with the group intercepts is now drawn once per
  sampling iteration by an exact move, on by default. Adding a constant to the
  BART fit and taking it off a grouping factor's intercepts leaves the
  likelihood unchanged, so only the priors tell the two apart, and the
  alternation between the BART and parametric blocks moved that common level
  slowly: its lag-1 autocorrelation read 0.97 to 0.99 on every design measured,
  at any `skip`, as in 0.0-13. The BART component now draws the shift from its
  exact conditional given its leaf prior and the intercepts' prior, moving its
  fit, and the parametric component takes the same shift off its group effects.
  The move applies to every random-effect block whose design holds a constant -
  `(1 | g)`, `(1 + x | g)`, `(0 + f | g)` - for continuous and binary
  responses unless an offset replaces the BART part or the random effects; a
  model without such a block, a BART component with a linear leaf, and
  warmup draw as before. The posterior is unchanged; seeded draws of a model
  with such a block change from the first sampling draw. The option
  `stan4bart.level_move = FALSE` turns the move off.

* A fixed-effect formula without an intercept that holds a factor as a main
  effect, such as `0 + f`, is now fit as `f`, with a message once per session:
  the BART component carries the overall level, and the centered indicators of
  all the levels lose one rank, so `QR = TRUE` stopped and `QR = FALSE` left the
  levels' common level to the prior alone. The fit reports `fb fc`, not
  `fa fb fc`, under the contrasts set. A formula with no intercept and no
  factor is unchanged.

* For the same reason, a fixed-effect column that the overall level makes
  redundant is now dropped with lme4's message "fixed-effect model matrix is
  rank deficient so dropping 1 column / coefficient", as `lmer` drops it from a
  design with an intercept: the last cell of `f:h` for two factors, or a
  constant column. Such a formula stopped under `QR = TRUE` with "singular
  matrix 'a' in solve", and under `QR = FALSE` left one direction to the prior
  alone. `0 + f:h` is fit as `f:h`. A column that is nearly constant, varying
  by less than about one part in ten million of its size, is dropped as well,
  as `lm` and `lmer` drop it. Seeded draws of fits that drop a column change;
  other fits draw as before.

* The parametric conditional (fixed effects, lme4-style random effects, and
  the residual sd for continuous responses) is now drawn with a hand-derived
  analytic log-posterior gradient and the WALNUTS sampler (from the Walnutpie library, vendored from
  <https://github.com/flatironinstitute/walnutpie>, commit 5710b03; MIT
  licensed, (c) 2025--2026 by the Walnutpie Developers), replacing the
  embedded Stan/NUTS sampler for both continuous and binary response
  families. This is a sampler swap only: the outer BART-vs-parametric Gibbs
  alternation, the R formula/data-prep surface (`glFormula`, lme4 grouping
  syntax, priors), and the posterior targeted are unchanged, verified by a
  pre-registered distributional-equivalence gate against the Stan-era
  posterior on reference fits spanning every gradient tier (nc=1/nc=2/nc>=3
  random-effect structures, weighted, and binary). See
  `docs/design/walnuts.md` for the full design record, including the gate
  design and results.

* Measured payoff (one quiet window, arm64 macOS, reference fits spanning
  continuous/binary/weighted-continuous, with dbarts held at one version so
  the comparison isolates the sampler): whole-fit per-iteration wall time
  dropped 53-95x (15.4/7.5/11.9 ms down to 0.16/0.14/0.16 ms). Deleting
  the Stan/StanHeaders/sundials/rstan machinery dropped `R CMD INSTALL`
  time from 42.1s to 15.1s (2.8x) and compile-time peak RSS from 2.21 GB
  to 0.47 GB (4.7x); peak *sampling* RSS was never Stan-dominated at these
  reference sizes and is unchanged (~273 MB throughout).

* Dependencies: StanHeaders, BH, and RcppParallel are no longer linked to or
  imported. C++20 is now required (`SystemRequirements: C++20`). Walnutpie
  (MIT license, the Walnutpie Developers) is vendored under
  `inst/include/walnutpie`.

* The first warmup transition runs under the unit mass at a step found as Stan
  finds its first step (halved from 1 until one leapfrog step from the start is
  accepted at 0.8 or more). From the second transition on, the mass starts
  from one seeded with the log-posterior gradient at each chain's initial
  unconstrained position (`(1 - s) * |grad| + s`, a Nutpie-style heuristic;
  `s` is the existing mass-smoothing constant), where it used to start at the
  identity (unit mass), and the step size adapts from 0.1. Sampled values for
  a given seed change as a result - this is a draw-moving change, verified to
  stay within the pre-registered distributional-equivalence band against the
  Stan-era baseline on all reference tiers. It improves tuning at short
  warmup, especially for large-`n` fits with many random-effect levels.

* `fit$adaptation` gains `mean_leapfrog` and `mean_leapfrog_warmup`: the mean
  number of leapfrog (gradient evaluation) steps per transition, per chain,
  during the sampling and warmup phases respectively. This is the
  runtime-relevant tuning diagnostic - a high `mean_leapfrog` relative to a
  well-tuned fit signals under-warming - and is exact and draw-neutral (an
  eval counter, not a new sampling path).

* New `print` and `summary` methods for `stan4bartFit` fits. Both say so when
  the sampling-phase `mean_leapfrog` is above 30 ("The parametric sampler took
  many steps per draw ..."), and `?stan4bart` documents a
  warmup floor: if `iter` is shortened below the default, keep `warmup` at or
  above roughly 100 for large-`n` fits with many random-effect levels.

* `adapt_delta` (an argument of `stan4bart()`) is a live control again, mapped to WALNUTS'
  step-size acceptance-rate target (the analog of Stan's `adapt_delta`),
  validated to `(0, 1)`. Its default (0.8) reproduces prior behavior exactly
  - an unset or explicit-0.8 fit is bit-identical to earlier builds - so this
  is draw-neutral unless set. A higher value targets a smaller step size
  (more gradient evaluations, finer geometry tracking); a lower value takes
  larger, cheaper steps. Setting it no longer warns.

* `max_energy_error` is a new argument of `stan4bart()`: the largest change in
  energy over one step of the parametric sampler's path, in warmup and in
  sampling, past which the step is taken again as several smaller ones. Its
  default is 1, where WALNUTS' own is 0.5; a larger one stops fewer paths short.
  Any fixed value leaves the posterior as it is. An infinite value is refused.

* `adapt_delta`, `max_energy_error` and `init_r` are checked alike: each must be
  one number in its range, and a value that is not stops with a sentence that
  says what it must be. `init_r = 1L`, a whole number, is now used; it was
  ignored and the fit ran at the default, 2, so the draws of such a fit change.
  `"a"`, `NA` and the like were ignored too, and of several values the first was
  taken.

* `?stan4bart` has a section, "Tuning the sampler": what to look at after a fit,
  and what to change, and when, if it has not converged.

* `fitted(type = "ppd")` notes, once per session, that the posterior-predictive
  mean equals the expected-value mean, so `type = "ev"` computes it exactly
  and faster. The computation itself is unchanged: under a fixed seed,
  `fitted(type = "ppd")` still reproduces an average of
  `extract(type = "ppd")` bitwise.

## Storage

* Warmup draws are no longer stored by default (`save_warmup = FALSE`), and the
  returned parametric draws (`fit$parametric`) keep only the transformed rows every
  consumer reads (`beta`, `b`, `theta_L`, `aux`) plus the two live diagnostics
  (`lp__`, `stepsize__`). The raw unconstrained rows (`z_beta`, `z_b`, `z_T`,
  `rho`, `zeta`, `tau`, `aux_unscaled`) and the five constant-zero placeholder
  diagnostic rows (`accept_stat__`, `treedepth__`, `n_leapfrog__`,
  `divergent__`, `energy__`) - none of which is read by any computed surface -
  are dropped from default storage. Not storing warmup roughly halves the fit
  object at scale (`bart_train` is ~50% of the object and its warmup copy is the
  same again); every quantitative convergence diagnostic in the 2026 toolchain
  is defined on post-warmup draws only, matching cmdstanr/rstanarm/brms
  defaults. In place of full warmup the fit gains an `adaptation` component: per
  chain the frozen step size and diagonal inverse mass (which WALNUTS tuned and
  the previous build discarded), a warmup-end position snapshot, and a thinned
  warmup trace of the monitored scalars. Recomputing `bart_train` from stored
  trees was considered and left out of scope; `bart_train` and the derivable
  `f` functionals are unchanged. See `docs/plans/sample-storage.md` for the
  measurements and rationale.

* Two opt-ins restore the old behavior: `save_warmup = TRUE` stores the full
  per-draw warmup under `warmup` (and re-enables the `include_warmup = TRUE`
  accessors; on a default fit they now error informatively), and
  the option `stan4bart.save_raw_parameters = TRUE` restores the raw
  unconstrained rows (funnel forensics). The stored draws themselves are unchanged - the
  sampler path is untouched - so posterior summaries are identical to prior
  releases regardless of the storage flags.

* New `store` argument (`c("fits", "trees")`, default `"fits"`). `store =
  "trees"` keeps only the sampled trees and recomputes the `bart_train` /
  `bart_test` blocks on demand through the `dbarts` predict path, instead of
  retaining the `n x draws x chains` blocks in the fit. It implies `keepTrees`
  (and errors on a contradictory `bart_args = list(keepTrees = FALSE)`), keeps
  the parametric `stan` and `bart_varcount` blocks, and leaves `bart_train` /
  `bart_test` absent - read the BART fits through `extract`, `fitted`, or
  `predict`, all of which route through the recompute seam. This is an opt-in
  memory/time trade: the `bart_train` block is 94-98% of a large fit object
  (`n >= 10000`), so dropping it is a large saving above a crossover near
  `n = 550`; in exchange `extract` materializes the whole block on each call
  (~15 s at `n = 10000`, 4 chains x 1000 draws) while `fitted` streams the
  posterior mean in row blocks to stay memory-bounded. The recomputed values
  match the stored path to a tight tolerance (~1e-13; the stored block carries
  an extra offset round-trip and is the noisier quantity), and sampling is
  untouched, so parametric draws are bit-identical to a `store = "fits"` fit
  with the same seed. `store = "fits"` remains the default (no silent change);
  a `store = "fits"` fit retaining more than a gigabyte of per-draw BART blocks
  notes the alternative once per session. A size-adaptive default was
  considered and rejected: storage semantics should not depend on data size.
  See `docs/plans/bart-train-recompute.md`.

## Arguments

* The parametric part's settings are arguments of `stan4bart()`, named and
  meant as in rstanarm: `prior`, `prior_aux`, `prior_covariance` and `QR`, and
  the sampler's `adapt_delta` and `init_r`. They follow the existing
  arguments, so no positional call changes. A prior constructor (`normal()`,
  `student_t()`, `cauchy()`, `exponential()`, `decov()`, ...) is written in
  the argument and needs nothing attached, as `k = chi(2, Inf)` does in
  `bart_args`; only a name called there is bound, so a value of the same name
  in the caller is untouched. An argument a wrapper passes on through its
  `...` is read where the wrapper's caller wrote it, so a local variable of
  that caller is found, in the priors and in `bart_args` (where
  `k = chi(2, Inf)` forwarded this way now resolves); `adapt_delta`,
  `init_r` and `QR` are plain values. As in rstanarm, `prior = NULL` and
  `prior_aux = NULL` give a flat prior.

* What was named `stan` for the parametric part is now named `parametric`: the
  element of `skip`, as in `skip = c(bart = 1, parametric = 3)`; the type of
  `extract()` and `fitted()`; and the component of a fit and of its warmup,
  `fit$parametric` and `fit$warmup$parametric`. The old names are deprecated
  and kept for one release, each with a warning once per session. A fit can be
  read and assigned to by either name with `$`, `[[` and `[`; `names(fit)` has
  the new name alone. Fits saved by 0.0-13 can be read by either name.

* `skip` with a name for one of its two elements, as in `c(bart = 1, 3)`, now
  stops. 0.0-13 dropped the element without a name and used 1 in its place.

* `stan_args` is deprecated, kept for one release. Each entry named `prior`,
  `prior_aux`, `prior_covariance`, `QR`, `adapt_delta` or `init_r` is used as
  the argument of that name, with one warning a session naming them; an
  entry also given as an argument is an error. The ignored names below keep
  their warning. A name `stan_args` never accepted (a typo such as
  `adapt_deta`) is now an error naming the accepted ones, where it was
  silently dropped. `ridge_move` and `save_raw_parameters` were never in a
  release and are no longer settings of any argument: they are the options `stan4bart.ridge_move` and `stan4bart.save_raw_parameters`, for
  measurement and debugging.

* An entry of `bart_args` without a name (`bart_args = list(5)`) is now an
  error, where it was dropped silently.

* `n.cuts` in `bart_args` can give its values by name, as in
  `n.cuts = c(x1 = 10, .default = 100)`, and is read as `dbarts::bart()` reads
  it: a name that no predictor has, and a predictor left without a value, stop
  the fit. 0.0-13 ignored the names and used the values in order, repeating
  them if there were too few.

* A missing (`NA`) weight in `test` data now stops the fit, naming the rows
  (a row dropped for a missing predictor does not count), where its
  predictive draws were `NaN` with a warning. Under `na.omit` and `na.exclude`
  the row is dropped from the test sample instead, as the same row is dropped
  from the training sample: omitted under `na.omit`, missing under
  `na.exclude`.

* `predict()` takes `weights` for `type = "ppd"`, meant as the fit's weights
  are: a precision, a row of weight `w` drawing its noise at `sigma / sqrt(w)`,
  and 0 or 1 for a binary response. Given none, a fit whose `weights` named
  variables, columns of its data or not, reads them from `newdata` where it has
  columns of those names, by the fit's expression and never from a variable of
  that name elsewhere, as `test` data are read; a function of your own in them
  is run on the new rows. Weights given beside the column win. 0.0-13 drew
  every new row at weight 1 and ignored `weights` with a warning, so new rows
  of a weighted fit drew noise at the scale of a weight of 1 whatever the
  weights' units; those draws change. With no `newdata`,
  `weights` replace the fit's at the training rows. A missing weight is
  refused, naming its rows. Test weights that are negative, infinite or, for a
  binary response, other than 0 or 1 now stop the fit. The form of `weights`
  (numbers or logicals, read as 1 and 0 as `predict.lm()` reads them; one value
  or one per row) is checked at every `type`.

* A weighted continuous fit's predictive draws (`type = "ppd"`) at a fixed
  seed differ from 0.0-13's: every continuous fit now draws its noise in one
  order, with the weights only scaling its standard deviation, so weights of 1
  draw as no weights do.

* A row of weight 0 has `NA` predictive draws (`type = "ppd"`) on the
  training, test and counterfactual rows and in `predict()`, with no warning.
  It is drawn as at weight 1 and then set missing, so the other rows draw what
  they would otherwise; in 0.0-13 a continuous response's such row was `NaN`
  with R's "NAs produced" warning, and a fixed seed's draws on such fits
  change.

* A prior written without a scale now follows the data, as the default prior
  does. `prior = normal()` has scale 2.5 times the standard deviation of the
  response over that of each predictor, and `prior_aux = normal()`, on sigma,
  the standard deviation of the response. So have `student_t()` and `cauchy()`,
  and `prior_aux = exponential()` has 1 over it as its rate. In 0.0-13 these
  calls, written with `rstanarm` attached, had 2.5 or 1 as it is, so with a
  response in the tens of thousands `normal()` pulled every coefficient, or
  sigma, to nearly zero without a word. They give other results now, also where
  `rstanarm` is attached, since the names are `stan4bart`'s own functions in
  these arguments. `autoscale = FALSE` gives the old reading, and so does a
  prior written `rstanarm::normal()`. A scale or rate that is written is read
  as written, as before; `autoscale = TRUE` beside it keeps the scaling and
  changes the number.

  The rule holds for every prior on the coefficients, for `hs()` and
  `hs_plus()` where no `slab_scale` is written; these two and
  `product_normal()` gain the argument `autoscale`. `print()` and `summary()`
  now show the prior of the coefficients and that of sigma, with the scales
  used, and the fit holds them as `fit$prior` and `fit$prior_aux`. The prior on
  sigma is cut off at zero, and its line says so: `half-normal(scale = 1)`, or
  `normal(location = 5, scale = 1), cut off below 0`.

## Deprecated

* The NUTS-specific `stan_args` entries - `adapt_gamma`,
  `adapt_kappa`, `adapt_t0`, `adapt_init_buffer`, `adapt_term_buffer`,
  `adapt_window`, `stepsize`, `stepsize_jitter`, and `max_treedepth` - have
  no analog under WALNUTS. They are still accepted (a script that sets one
  does not break), but are now ignored, and a warning naming every supplied
  deprecated argument is issued at fit time. They will be removed in a
  future release. `init_r` (the initial-position radius), `adapt_delta` (see
  the Sampler section), and the loop-level arguments (`iter`, `warmup`,
  `skip`, `chains`, `cores`, `refresh`, `seed`, `verbose`) keep a live
  meaning and do not warn.

## Removed

* Sampler diagnostics tied to NUTS - divergent transitions, max-treedepth
  transitions, and low E-BFMI, previously warned on by
  `check_sampler_diagnostics` - are gone. The vendored WALNUTS sampler
  reports no analog of any of the three (it exposes only position, log
  density, step size, and the diagonal mass estimate), so the corresponding
  warnings no longer fire.

## New features

* `stan4bart()` takes a `family` argument, after `data` as in `glmer()` and
  `stan_glmer()`: `gaussian`, or `binomial` with the `"logit"` or the
  `"probit"` link, also spelled `"logistic"` and `"probit"` (or `logistic()`
  and `probit()`) as dbarts spells them. The default, `NULL`, follows the
  response as before: probit for a 0/1 response, gaussian otherwise, as does
  `"auto"`. A logit
  fit draws the BART component with dbarts' logistic model and the parametric
  component under the Bernoulli-logit likelihood; `extract()`, `fitted()` and
  `predict()` report its probabilities by `plogis`. A family or link it cannot
  fit is refused, naming those it takes, as is a binomial family on a response
  that is not 0 and 1 (counts given as `cbind(successes, failures)` included)
  and a gaussian family carrying its own residual prior, whose place is
  `prior_aux`. A two-level factor response is coded as `glm()` codes it, its
  first level 0, under the default and binomial; it was refused before. An
  explicit gaussian family refuses a factor response. `print()` and `summary()` show the
  family with its link, as `binomial [logit]`. A call that passed `subset` as
  the third argument by position now passes it as `family`, which is refused;
  name it. Gaussian and probit fits draw as before.

* `callback` takes a compiled C++ function, as an external pointer built in
  the session that fits by `RcppXPtrUtils::cppXPtr()` or by the header's
  `stan4bart_makeCallbackPointer()`, with the number of values it writes at
  each draw as the new `n.callback.values`. It sees what an R callback sees and
  is called at each draw on the thread that runs the chain, so the chains do
  not stop for it. The header `stan4bart/callback.h` declares its type and the
  draw it reads. RcppXPtrUtils and Rcpp are now suggested, for the help's
  example.

* A fit is checked for mixing when it finishes: the split rank-normalized
  R-hat (Vehtari et al., 2021) of `sigma`, of each grouping factor's standard
  deviations, of the in-sample RMSE of the expected value against the response,
  and of each fixed effect coefficient, one chain included (its halves are
  compared). They are stored in `fit$mixing`, and `summary()` prints them as
  values, with no star, bar or note: at the defaults BART's chains routinely
  disagree on `sigma`, the standard deviations and the RMSE, so
  `?summary.stan4bartFit` says to read R-hat on the estimand you report. No
  warning is issued. The in-sample error is taken in the sampling loop and
  stored per draw as `fit$fit_rmse`, so it costs no memory at the end of a
  fit, is checked also under `keep_fits = FALSE`, and is weighted by the
  fit's `weights`, with the value the expected value's draws give whatever the
  offset, `na.exclude` or `store`. Group effects and trees are not checked,
  being many.

* `residuals()` works on a `stan4bart` fit, returning the response residuals
  on the training rows: the observed response less `fitted(type = "ev")`.
  It is the counterpart of dbarts's retired `residuals.rbart`, so a
  grouped-effects fit moved from `dbarts::rbart_vi` keeps it.

* `bart_args` now reaches the whole model-level half of a `dbarts`
  specification, not just `dbartsControl`'s formals plus a hand-wired
  `k`/`power`/`base`/`split.probs`. The BART component's control/model/data
  triple is built by `dbarts::dbartsSpec()`, exported by dbarts 1.0-0 for
  exactly this purpose, in place of a hand-assembled `dbartsModel` and a
  `dbarts:::parsePriors` call through a `:::` shim, so `leaf.prior`, the
  tree prior's `power`, `base` and `split.probs`, `proposal.probs`,
  `monotone`, `interactions()`, `blocks()`, and `seed` all pass through and
  are validated by dbarts itself. Priors are resolved in dbarts's own
  vocabulary, so `leaf.prior = normal(k = chi(1.25, Inf))` works whether or
  not dbarts is attached, and `k` remains shorthand for
  `leaf.prior = normal(k = k)` (giving both is now an error). Draws for every
  previously expressible `bart_args` are bit-identical.

  `sigma`, `resid.prior`, `resid.dist`, and `variance` are refused: the
  parametric component draws the residual standard deviation and the BART
  component conditions on it each sweep, so the forest has no residual model
  of its own to configure.

* New `mvbart()` jointly fits BART to two or more continuous outcomes that
  share a predictor set and have correlated errors: the seemingly unrelated
  BART (suBART) of Esser et al. (2025). Each outcome has a forest of its own;
  the outcomes are tied only through the errors' covariance matrix, which
  takes Huang and Wand's (2013) prior as Esser et al. use it: each error sd
  half-t with 2 degrees of freedom, scaled so that it lies below the
  outcome's `sigest` with probability 0.9, as `bart()` calibrates its sigma
  prior, and each correlation uniform: `prior = half_t()`. `prior =
  inv_wishart()` gives each error variance `bart()`'s prior instead; the help
  recommends it, from the package authors' own simulations, except where the
  predictors explain nearly all of each outcome. Both are read inside the
  argument, as `stan4bart()`'s priors are, each with its own help page. As in `bart()`, a row missing a
  predictor is kept, `seed = NULL` runs from R's generator, and
  `bart_args = list(keepTrees = TRUE)` keeps the trees for `predict()`, and
  `bart_args` takes the forest settings `stan4bart()` takes (`power`, `base`,
  `split.probs`, `leaf.prior` or `k`, `monotone`, `interactions`, `blocks`),
  applied to every outcome's forest.
  Results are `mvbartFit` objects with `extract`, `fitted`, `residuals`,
  `predict`, `print` and `summary` methods; `summary` prints the R-hats of
  each outcome's error sd and in-sample fit. See `?mvbart`.

* Tracking dbarts 1.0-0 retiring `resid.prior` onto the family object: the
  BART component's fixed unit residual variance is now set with `family =
  gaussian(sigma = fixed(1))` instead of the now-tombstoned `resid.prior =
  fixed(1)`; no observable change.

## Breaking changes

* `library(stan4bart)` no longer attaches dbarts. A script that calls its
  functions, as `bart2()` or `bart()`, needs `library(dbarts)` as well, or
  `dbarts::bart2()`. `extract()` is still there with stan4bart alone.

* Chains run on threads, all in one dbarts sampler, in place of a cluster of R
  processes. `cores` is the number of threads, `min(cores, chains)` of them;
  its default, `getOption("mc.cores", 1L)` in 0.0-13, is now
  `getOption("mc.cores")` when that is set and otherwise the cores on the
  machine, no more than `chains` and no more than 2 under `R CMD check`. Draws
  no longer depend on `cores`: each chain's seeds depend only on what R's
  generator gives at the start and the chain's number, so chain 1 is the one-chain fit at the same seed. With
  `verbose` above 1, one progress line counts every chain, and `verbose`
  output is no longer silenced when `cores` is above 1. The package no longer
  imports parallel. Predictions from the kept trees, and the BART fits that
  `store = "trees"` recomputes, also run across the chains on threads, as many
  as `getOption("mc.cores")` gives when set, even above the chains, and otherwise
  as `cores` has by default, read when they run rather than kept with the fit; `bart_args = list(predictParallelCutoff = )` is passed on to
  them.

* A chain that fails, such as on a parametric draw that is not finite, stops
  every chain with an error naming the chain. Where 0.0-13 ran chains in
  parallel, with `cores` and `chains` above 1, it warned and reran every chain
  serially; otherwise it raised the error.

* A `callback` sees each chain's draws in order, with the chains' draws
  interleaved, where 0.0-13's serial fit ran chain 1 to the end first. A
  callback that also takes arguments named `chain` or `iteration` is passed the
  draw's chain number and its iteration, counted from the first warmup draw; a
  callback of three arguments runs as before.

* A continuous fit's BART component is calibrated to one response range, fixed
  before sampling and shared by every chain, where each chain used to settle
  its own during warmup. The new `bart_range` argument sets it: `"mixed"`, the
  default, estimates it from an initial mixed model that holds the BART
  predictors as linear terms; `"lm"` from that fit without the random terms;
  `"response"` takes the response's own range; and a pair `c(lower, upper)`
  is used as given. A pair or `"response"` makes no initial fit. An estimated
  range is never wider than the response's own. A model column that takes one
  value in each category of a BART factor is given the slope of the line
  through the initial fit's category totals, each category counted once, so
  the range does not depend on the order of the category names, except for
  the cases the help names, such as a column constant only within the joint
  categories of two factors. The fit records it as `range.bart`, with
  `range.route`, `range.fallback` and `range.info`, and `summary()` prints it.
  The `share` field of `range.info` names, per BART factor, the model columns
  that took the category share (`"shared"`) and those left at the first fit's
  coefficient (`"withheld"`).
  Results for a continuous response differ from earlier versions, including
  under a fixed seed. `extract(type = "trees")` now reports leaf values in one
  unit for every chain.

* The initial mixed model is fitted by lme4, which stays a suggested package.
  Where it is not installed, a continuous model with random terms takes the
  response's own range and a binary one starts from a probit regression on its
  fixed effects, each with a warning; the results are not those obtained with
  lme4 installed. The initial fits were checked against lme4 2.1.0 and
  1.1-35.5.

* A binary fit starts from its initial fit's linear predictor, where it used
  to start from the fitted probabilities, so its draws under a fixed seed
  differ from earlier versions.

* `bart =` no longer abbreviates `bart_args`: with `bart_range` in the
  argument list R reports the abbreviation as ambiguous.

* Under `na.omit` and `na.exclude`, a row with a missing value in one part of
  the model alone - a BART predictor, a fixed effect, or a variable of a
  random term - is now dropped from every part. It used to be dropped from
  that part only, which left the response, the fixed and random designs and
  the BART predictors on different rows: the fit ran on misaligned data, or
  stopped. The weights and the offset are cut to the same rows. Results for
  data with such a row change, and are now those of the complete rows. `test`
  data under `na.omit` are cut the same way.

* `stan4bart()`'s default `na.action` is now `dbarts::na.keepPredictors`, as
  in `bart()`: a row missing only a `bart()` predictor is kept, and the trees
  route its missing value down a learned side of each split rule. In 0.0-13 a
  missing `bart()` predictor, fixed effect or group stopped the fit, and a
  missing response fit one row fewer with the results unpadded. Those fits now
  run. A row missing the response, a fixed effect, a variable of a random term
  or a group is dropped from every part, and `fitted()`, `residuals()` and
  `extract()` report it as missing, as under `na.exclude`. `na.action =
  na.omit` gives the shorter results of 0.0-13. A missing weight or offset
  stops the fit, with a message naming `na.omit`, only on a row the fit keeps,
  as in `bart()`; a row dropped for its response, a fixed effect or a group
  drops with its weight and offset. The initial fit for `bart_range` reads the
  rows complete in the `bart()` predictors. `test` and `treatment` data are
  handled the same way. Draws for complete data are unchanged.

* Factor variables in the `bart()` part of the formula are now encoded with
  `dbarts`'s categorical splits (`factors = "categorical"`) instead of one
  indicator column per level (`factors = "indicators"`, the previous, port-era
  default). A `bart()` factor is now a single design column whose tree prior
  chooses level subsets to split on, rather than treating each level as an
  independent 0/1 predictor - a different prior over factor structure, so
  draws move for any fit with a factor in the `bart()` part; factor-free fits
  are bit-identical. `extract(type = "varcount")` now has one row per factor
  (named by the factor's variable name) instead of one row per level. An
  unseen `bart()` factor level in `newdata` or `test` is still an error, as
  before. Fixed-effect and random-effect factor handling - `model.matrix`
  contrasts and the `lme4` grouping-factor machinery, including its new-level
  semantics under `sample_new_levels` - are unchanged by this change.

* `stan4bart()` now refuses, by name, a `bart_args` entry that it sets itself
  or that could not apply: the counts and thinning (`n.samples`, `n.burn`,
  `n.chains`, `n.thin`), the seed (`seed`, `rngSeed`), the BART family
  (`family`, which is `stan4bart()`'s own argument), the thread and the
  sampler's state (`n.threads`, `updateState`), its printing (`verbose`,
  `printEvery`, `printCutoffs`), the control, data and environment it builds
  (`control`, `data`, `parentEnv`), and the fit, cutoff and sparse-layout
  settings of paths it never takes (`keepTrainingFits`, `keepFits`,
  `categoricalExhaustiveCap`, `testFitParallelCutoff`, `sparseDensityThreshold`). The message says where the setting is made.
  Each was dropped without a word, except `keepTrainingFits`, `verbose`,
  `printEvery` and `printCutoffs`, which were passed on (the last three printed
  the sampler's progress), and `rngSeed`, which was taken into the one BART control that every
  chain's sampler is built from, so that every chain's BART part ran one
  random stream. A call whose setting never applied now stops, including one
  that wrote `n.threads = 1` or `updateState = FALSE`; the seed is
  `stan4bart()`'s own `seed` argument, which seeds both components, and
  `store = "trees"` or `keep_fits = FALSE` replace `keepTrainingFits = FALSE`.
  `k` given with `leaf.prior` is refused in the words `dbarts` uses.

* `prior = student_t(df)` now needs `df` of at least 1. A smaller `df`,
  including one passed through `stan_args` as in 0.0-13 (`stan_args =
  list(prior = student_t(0.5))`), stops with "student_t() needs df of at least 1". As in
  0.0-13 and `rstanarm`, the coefficients are drawn through an approximation
  to the t distribution, which below 1 is no longer close to the t and below
  about 0.32 folds back on itself, so such a fit could leave a chain far from
  the posterior without a warning. Fits with `df` of 1 and above are
  unchanged, and `prior_aux = student_t(df)`, which uses the t density
  itself, still takes any positive `df`.

* `extract(type = "trees")` now carries the `chain` column at one chain as it
  does at several, and as `mvbart()`'s trees do; it was left out of a
  one-chain fit's trees in 0.0-13.1.

## Bug fixes

* The coefficient priors `hs`, `hs_plus`, `laplace`, `lasso` and
  `product_normal` now work, for continuous and binary responses. In 0.0-13,
  for a continuous response, `hs` and `hs_plus` ran and gave wrong answers,
  `laplace` and `lasso` ended the R session, and `product_normal` was right;
  for a binary response all but `product_normal` ended the session. A call that
  used `hs` or `hs_plus` should be run again. An argument that does not fit its
  prior is refused, as in "hs() needs slab_df to be one positive number".
  `hs(slab_scale = Inf)` is the horseshoe without a slab. An infinite scale in
  another prior, which stopped with an internal message, is refused in words
  that name the flat prior, `prior = NULL`.

* The response of a row of weight 0 no longer moves a continuous fit. The
  default priors on the fixed effects and on the residual standard deviation
  took their scales from the standard deviation of every row's response; they
  now read the rows of positive weight, as `dbarts` does. Such fits change;
  fits without weights of 0 draw as before.

* A row of weight 0 no longer counts as an observation in a continuous fit's
  residual standard deviation, which was too small: with half the rows at
  weight 0 it came out about 0.7 times its value on the other rows alone. Such
  fits change; `dbarts` leaves the rows out in the same way.

* The response of a row of weight 0 no longer decides whether a fit is binary.
  A response of 0s and 1s with another number, such as 999, in rows of weight 0
  was fit as continuous; it is now fit as binary, and draws what it draws with
  0 there.

* A fit whose `bart()` predictors vary only in rows of weight 0 now stops, as
  one whose predictors do not vary at all does.

* A formula given as a string is fit; 0.0-13.1 stopped with "bart model
  requires a response variable".

* A setting for the trees written inside `bart()`, as in `bart(w, k = 2)`, is
  refused with a message that points to `bart_args`, before anything is fit.

* `predict()` warns that an `offset` given with `type = "indiv.fixef"`,
  `"indiv.ranef"` or `"indiv.bart"` is not used; 0.0-13.1 left it out without a
  word.

* A column whose name needs backticks, such as `` `the x` ``, is now found in a
  formula and in `treatment`; 0.0-13.1 stopped with "object 'the x' not found".
  So is one inside a transformation, as in `` bart(log(`the x`)) ``.

* `formula()` of a fit now writes out a `.`, as it does for `lm`; `print()`
  shows the formula as you wrote it.

* A term subtracted right after `bart()`, as `u` in `y ~ bart(w) - u + x`,
  stays subtracted; 0.0-13.1 fit it as a predictor.

* A response of two character values is refused with a message that writes the
  two `factor()` calls and 0/1 from its values, as dbarts refuses it; it
  stopped with "missing value where TRUE/FALSE needed". Which value was the
  success cannot be read from text, whose sort order depends on the locale. A
  factor (its second level the success), a logical and 0/1 fit as before.

* A fit kept with `bart_args = list(keepTrees = TRUE)` and saved with
  `saveRDS()` predicts and gives its trees when read back. 0.0-13 held the
  trees only in the session that made the fit, and a fit read back stopped
  with "predictBART called on NULL external pointer". The saved fit holds every
  chain's trees and one copy of the BART data. A fit saved by 0.0-13 cannot
  recover its trees, and says to refit.

* A fit made with `keep_fits = FALSE` and `bart_args = list(keepTrees = TRUE)`
  gives its BART component from its kept trees, as `store = "trees"` does:
  `predict()`, `extract()` and `fitted()` with `type = "indiv.bart"`, at new
  rows and at the training rows. The other types read the draws such a fit
  does not store, as do `as.matrix()` and `as.array()`, and each call says so.
  0.0-13 stopped with "argument must be
  coercible to non-negative integer" or "non-character object(s)".

* A `callback` result whose length differs from the first stops the fit with
  an error naming the chain and iteration; 0.0-13 stored it out of place, a
  longer one past the space the first had set and a shorter one leaving part
  of that space unwritten. An integer or logical result is kept as numbers,
  where 0.0-13 stopped with "REAL() can only be applied to a 'numeric'". A
  `yhat.train`, `yhat.test` or `stan_pars` that a callback keeps keeps its
  values; 0.0-13 overwrote them at the next draw. A `callback` of the wrong
  number of arguments is refused without the call into `stan4bart_fit`, which
  0.0-13 named. A three-argument `callback` with a formal named `chain` or
  `iteration`, which 0.0-13 accepted, is now refused, since those names ask for
  the chain and iteration.

* `extract(type = "callback")` returns the results of the fit's `callback`.
  0.0-13 said the fit had no callback function, or with kept trees stopped
  with "object of type 'externalptr' is not subsettable".

* Random effects of test rows and of `predict()`'s new rows are matched to
  their grouping levels by name. When the grouping factor listed a level that
  no fitted row holds, such as one held only by rows missing the response,
  before a level the fit holds, the rows of the later levels took another
  level's effect in 0.0-13. The level no fitted row holds is a new level,
  drawn or set to 0 by `sample_new_levels`.

* With two terms on one grouping factor, as `(x || g)` makes, asking for the
  `ranef` draws, calling `as.matrix()`, or predicting at rows that have a new
  group or lack one of the fit's stopped with "subscript out of bounds" in
  0.0-13. All of them now work. `ranef` has one array for the factor, with the
  predictors of all of its terms.

* With two grouping factors, a new group in the test rows or in `predict()`'s
  new rows could take the effect of a group of the other factor in 0.0-13. This
  happened when the names of the groups in the new rows, listed factor by
  factor, were those of the fit, as with `g` of 1 to 3 and `h` of 4 and 5 in the
  fit, and `g` of 1 to 4 and `h` of 5 in the new rows. Group 4 of `g` is now a
  new group.

* `extract(include_warmup = )` at test rows with new groups draws each warmup
  effect from that draw's own covariance. 0.0-13 used the covariances of other
  draws.

* A formula with one column in two terms of one grouping factor is now always
  refused. 0.0-13 fit some, such as `(1 | g) + (0 + x | g) + (0 + x | g)`.

* `predict()` at new data no longer stops ("'length = 2' in coercion to
  'logical(1)'") on a fit whose weights were given as a value rather than a
  name, as `do.call()` writes them.

* `treatment` now takes any column of two values: a factor or ordered factor
  with two levels, text, or two numbers such as 1 and 2. The counterfactual
  rows hold the other value, and the formula reads the column as it is, as
  `lm` would. 0.0-13 stopped with "treatment must in { 0, 1 }^n".

* A missing value in a factor that a group term has as a slope, as `h` in
  `(1 + h | g)`, no longer stops the fit or `predict()`. 0.0-13 stopped, in
  `predict()` with "wrong number of contrast matrix rows".

* A `treatment` fit's counterfactual rows now follow the fit's own rows. A row
  the fit dropped stayed in the counterfactual sample, which then held more
  rows than the fit. It is now omitted under `na.omit` and missing under
  `na.exclude` and the default.

* A `treatment` fit given an `offset` left the offset out of the counterfactual
  rows, so the effect it reported was off by the offset. The counterfactual
  rows now take the fit's offset, read on the data with the treatment flipped,
  so that `treatment` reads as `test` given the data with the treatment
  flipped: every `offset()` term, and an `offset` given as an expression, is
  read there, so one that reaches the treatment indirectly, as
  `offset(o + 5 * get(nm))` does, has its counterfactual value too, and an
  `offset` given as a vector is the fit's. An offset that does not depend on
  the treatment keeps the values it has in the fit. `offset_test` replaces what
  the argument gives, as on test rows, and adds to the terms. 0.0-13 left
  `offset()` terms out of the counterfactual rows, and could not fit
  `offset(o + 5 * tr)` with `treatment = tr`.

* A `treatment` fit now stops where a term has the treatment's name in it but is
  the same at both treatments, as `I(d$tr * x)` is. 0.0-13 left its part of the
  effect out, with no message. Write `I(tr * x)`. Everything else is used as
  given, so a copy of the treatment under another name is still the same at
  both.

* A `treatment` fit now stops where a value in a row depends on the treatment of
  other rows, as in `offset = 3 * (tr - mean(tr))` or `I(tr * x - mean(tr * x))`.
  0.0-13 changed the treatment of all rows at once, which moved the mean as well
  and gave a wrong effect with no message. Use `scale(tr, scale = FALSE)` as a
  term by itself, or work the mean out before the fit.

* A `treatment` fit whose formula has the treatment only inside other terms, as
  `factor(tr) * x` has, now fits; it stopped, as did one with
  `poly(tr * x, 2)`, `scale(tr * x)` or `bart(I(tr * x))`.

* `test` data, and `predict()` on new data, now read the formula in the
  formula's own environment, as the fit does: an `offset()` term or a
  transformation naming a variable that is local to the function making the
  call, as `offset(o + 5 * get(nm))` does, stopped with "object 'nm' not found"
  unless the variable was global.

* `treatment` given an expression, as `treatment = tr == 1` or
  `factor(tr)`, is refused by saying that it takes a column of `data` as a
  symbol or a string; it stopped with "object 'tr' not found".

* `offset_test` now adds to the formula's `offset()` terms on the test rows and
  replaces only what the `offset` argument would give there, as `predict()`'s
  `offset` does and as dbarts' `offset.test` does; a fit giving both an
  `offset()` term and `offset_test` had the term dropped on the test rows in
  0.0-13 and now has it.

* `offset_test` is now checked: it must be one number or one per test row, and
  a missing value on a test row the fit keeps stops the fit, naming the rows,
  as a missing test weight does; under `na.omit` and `na.exclude` the row
  drops from the test sample instead, as in training, except for a `treatment`
  fit, whose counterfactual rows stay those of the observed rows. Under `na.omit`
  it is cut by the rows the fit drops; it used to be recycled onto the wrong
  rows.

* The fit of a group term with a numeric predictor, such as
  `(1 + age | clinic)`, no longer depends on the predictor's units or on where
  its zero is. In 0.0-13 `age` and `age - 50` gave different fits, and a
  predictor far from zero or of a large or small standard deviation, such as a
  calendar year, dollars or a rate, could give slopes shrunk to nothing,
  intervals that were too short, or chains that never agreed, often with no
  warning. The covariance prior now reads such a predictor from its mean and
  over one standard deviation; results are in the units of the data, as before.
  This changes the fits of terms with a numeric predictor, unless its only
  values are 0 and 1. It does not change terms with only intercepts and
  factors; those with three or more correlated columns change for another
  reason, given below. A predictor with two values is read as 0 and 1, where
  `prior` divides it by its standard deviation. For the old reading, in which
  the prior applies to the predictor as written, use
  `prior_covariance = decov(autoscale = FALSE)`; a value for each term sets
  them apart. A prior written `rstanarm::decov()` is read with each predictor
  as written too, and the fit warns when that can do harm: a predictor in a
  group term with a standard deviation under 0.001 or over 1000, or a slope's
  predictor, such as a calendar year, in a term with an intercept, where 0 is
  farther from the data than the data are wide. `print()` and `summary()` show
  the prior of each group term and how it read the predictors, and the fit
  holds it as `fit$prior_covariance`. Without an intercept, as in `(0 + year | g)` or
  `(year || g)`, a predictor is scaled and not centered.

* A `decov()` with another number of values than the model's group terms take
  now stops and names the terms: one, or one for each term for `shape` and
  `scale`, and, of the terms with correlated columns, one for each for
  `regularization` and one for each column for `concentration`. Some of the
  values were ignored, or others made up.

* With two or more group terms with correlated columns, as in
  `(x | g) + (x | h)`, `decov(concentration = c(1, 1, 50, 50))` now gives each
  term its own values. Every term was given the first values, here 1 and 1.
  Draws change for a fit with two or more such terms and values that differ
  between them, and for no other.

* The prior of a group term with three or more correlated columns, as in
  `(x + z | g)` or, with a factor of three or more levels, `(f | g)`, is now
  the one `decov()` describes, and the order of the columns no longer matters.
  Through 0.0-13 part of the standard deviation of the third column came from
  the second, of the fourth from the third, and so on. The prior then ruled
  out some covariances that data can support: a strong correlation between
  the third column and the first, say, where the second hardly varies between
  groups. `(x + z | g)` and `(z + x | g)` gave different fits. Fits change for
  terms with three or more correlated columns, and for no others.

* The warning that some predictors are on very different scales, which named a
  control argument `stan4bart` does not have, is gone. A warning now names a
  predictor of standard deviation under 0.001 that `prior` reads in its own
  units, as `normal(0, 1)` does, since that can pull its coefficient to zero.
  Writing `autoscale`, `TRUE` or `FALSE`, in the prior settles it.

* `prior_covariance` given a prior of another kind than `decov()`, such as
  `student_t(0.5)` or `lkj()`, from this package or from rstanarm, now stops,
  naming the prior given; it was accepted and its fields, which a `decov()`
  prior holds and the others do not, read as missing.

* A predictor named `b` in `bart()` is now accepted, as any other name is;
  0.0-13 stopped with "stan4bart does not allow the name 'b' for predictor
  variables".

* An `offset()` term written inside `bart()`, as in `bart(x + offset(v))`, is
  now the same offset as one written after it, `bart(x) + offset(v)`, which is
  how the fit's formula shows it. 0.0-13 stopped with "object 'v' not found",
  or, with a `v` in the workspace too, made a fit unlike that of the second
  spelling.

* `terms()` and `model.frame()` now work on a fit, and `formula()`, `terms()`
  and `model.frame()` take `type = "fixed"`, `"random"` or `"bart"` for one
  part of the model. As in lme4, `terms()` gives the fixed effects by default
  and `formula()` and `model.frame()` the whole model, which
  `terms(fit, "all")` gives. In 0.0-13 `terms()` and `model.frame()` stopped,
  and `formula()` ignored `type`. `model.matrix()` gives the fixed-effect design,
  its columns those of the fixed-effect coefficients; in 0.0-13 it stopped.

* A `treatment` fit whose formula has an `offset()` term, or a transformed
  term such as `log(z)`, stopped with "object 'o5' not found" (0.0-13 did the
  same); it now fits. A
  `test` fit used the offset of the training rows only and left the test rows'
  at zero when `offset_test` was `NULL`; the formula's `offset()` terms and the
  `offset` argument are now evaluated on the test rows, as `lm()` and `bart()`
  evaluate them on new rows, and an `offset` that cannot be evaluated there (a
  vector given for the training rows, or a column `test` lacks) stops the fit,
  asking for `offset_test`. `predict()` reads them on `newdata` the same way,
  and an `offset` given adds to them.

* A formula may use a variable that is not a column of the data, as `v` in
  `y ~ x + v + bart(z)`. If it has a value for each training row and the new
  rows have no column of its name, `predict()` and `test` now stop and name it,
  however many new rows there are, in `bart()`, fixed effects, group terms and
  `offset()` terms. 0.0-13 gave as many new rows as training
  rows the training rows' values, with no message. A variable with one value
  for all rows, such as `k` in `I(x * k)`, and a table that a column indexes
  keep their values from the fit, where 0.0-13 read them again; a column of the
  new rows with the name is read first. A term that makes values for the
  training rows itself, as `x + rep(0:1, each = 30)` does, stops too.

* `predict()` and `test` now stop where the value of a term, or of an `offset`,
  depends on the other rows, as `x - mean(x)`, `cut(x, 4)` and `rank(x)` do.
  0.0-13 worked them out again from the new rows alone, so its predictions were
  wrong. Add the term to the data as a column. A fit that keeps its trees warns
  of such a term, and of one such as `rates$v`, before it runs. `scale()` and `poly()` as terms
  by themselves are worked out with the training rows' numbers, as in `lm()`.

* `predict()` of a type that is one part of the model, such as `"indiv.bart"`,
  needs the variables of that part alone in `newdata`.

* A term with a function written out in it, such as `sapply(x, function(u)
  u^2)`, can now be fitted; it stopped with "comparison (==) is possible only
  for atomic and list types".

* `predict()` with `newdata` now stops, naming `offset`, when the fit's
  `offset` argument was a vector of the training rows' values and `newdata` has
  no column of that variable's name, unless `offset` is given; 0.0-13 left the
  fit's offset out of such predictions.

* `predict()` with a missing value in `offset` now stops, naming the rows,
  where its draws were missing silently; `predict()` without `newdata` given
  `offset` now stops, where it ignored the offset silently.

* A fit with a fixed factor, `test` or `treatment` data, and a dropped row that
  held the only instance of one of the factor's levels stopped when its test
  sample was extracted, whatever dropped the row (a fixed predictor, the
  response, a group or, under `na.omit` and `na.exclude`, a `bart()` predictor;
  0.0-13 stopped too). The level has no coefficient, as no row the fit keeps
  holds it, and the test sample now extracts. The same stop met a fixed
  column the fit drops as collinear with another, in `test`, `treatment` and
  `predict()` new data; the dropped column is now the right one.

* A fit given `seed` now leaves R's generator as it found it, as the help
  said; it used to leave it advanced past the seeds the fit drew.

* `stan4bart(seed = NULL)`, now the default, runs unseeded; in 0.0-13 it
  stopped with "argument is of length zero". `seed = NA`, which 0.0-13 read as
  no seed, still runs unseeded, as `NULL`, with a warning once per session;
  it is refused from 0.0-15 on, since NA is a missing value.
  `seed = NaN`, which ran as no seed, is now an error.

* A coefficient prior many orders of magnitude wider than the posterior, such
  as `normal(0, 1e8, autoscale = FALSE)`, now fits as a flat prior does;
  chains could stay far from the posterior.

* A variable that enters `bart()` only inside a transform, as in
  `bart(log(v) + f)` or `bart(I(v^2))`, now fits; it used to stop with
  "object 'v' not found". So does a transformed response such as `log(y)`.
  `predict()` and `test` read new rows the same way: `scale(x)` and
  `poly(x, 2)` keep the fit's center and coefficients, in `bart()` and in the
  fixed part, where 0.0-13.1 stopped on `scale(x)`.

* `weights` beside a row dropped for a missing value no longer stop the fit
  ("weights must be of length equal to ..."). Under `na.exclude`, `extract()`,
  `fitted()` and `residuals()` report the dropped rows as missing whichever
  part of the model held the missing value; `extract(type = "ev")` used to
  stop where only some parts did. They work for a model with an `offset()`
  term or a transformed term such as `log(x)`, in its fixed part or in a
  random term, and a dropped row that holds a level of a fixed factor or of a
  grouping factor that no fitted row holds is missing in that part.

* A `contrasts` argument is applied to every fixed-effect design built after
  the fit: `test` data, `predict()` on new data, and the training rows under
  `na.exclude`.

* An `offset` given as integers is no longer ignored by the sampler, and
  `weights` given as integers no longer stop the fit ("weights must be of type
  real"): both are used as the numbers they hold.

* A constant response under the default prior on the residual standard
  deviation stops with an error that says why.

* A package built where lme4 is installed now runs where it is not. It used
  to hold lme4's and reformulas's own functions and stop at the first call
  without them; reformulas is no longer a suggested package.

* A formula held in a variable now fits. The initial fit used to evaluate the
  call again, which stopped on such a formula after running a BART fit of its
  own.

* A variable inside `k = chi(...)` in `bart_args` was looked up inside
  `stan4bart()` and could fail or take `stan4bart()`'s own value; every name in
  a `bart_args` prior is now looked up where the call wrote it, in `stan4bart()`
  and `mvbart()`. A prior passed on through `...` also works.

* Fixed `bart_args` silently dropping any name that did not match a
  `dbarts::dbartsControl`/`dbarts::dbartsSpec` formal, rather than erroring:
  any unmatched name now errors, naming the offending argument, instead of
  being dropped.

* Fixed `bart_args = list(n.cuts = ...)` corrupting the `dbartsControl`
  object when given a non-integer numeric: it was written into the `n.cuts`
  slot with `attr<-`, which bypasses the coercion `dbartsControl()` itself
  applies, so a plain numeric `n.cuts` landed in the slot uncoerced and
  `validObject` later failed ("should be or extend class integer"). `n.cuts`
  is already picked up, coerced, and validated by the existing
  `dbartsControl()` construction call; the separate `attr<-` assignment is
  removed.

* All-zero `weights` are now refused up front with an error naming the
  cause. Previously they failed inside the `lme4`/`glm` fits that seed the
  sampler, with messages such as "object 'fit' not found" (binary) or
  "sigma_init is NaN" (continuous).

* Fixed the last-resort initialization fit building the formula `y` instead
  of `y ~ 1` when the model has only `bart()` and random-effect terms, which
  failed with "object 'y' not found".

* The random-effect standard deviation is now drawn once per sweep by an exact
  slice move along the curve that leaves the linear predictor fixed, and this is
  on by default. Rescaling a grouping factor's standard deviation and dividing
  that factor's standardized effects by the same amount leaves the random
  effects, the linear predictor and the likelihood untouched, so the conditional
  along that curve is one-dimensional, log-concave and free of any data term - a
  slice sampler draws it exactly, at a cost that does not register against a BART
  sweep. That curve is the one direction the gradient-based sampler could not
  travel, and it was the whole of the random-effect scale's mixing problem. On a
  20-group, 100-observations-per-group Gaussian random intercept with the default
  `skip`, the scale's lag-1 autocorrelation drops from 0.96 to 0.09 and its ESS
  rises from 7 to 526 per 1000 kept draws, worst of five seeds, at a wall-time
  ratio of 1.01 on a four-chain fit with a counterfactual test surface. Across
  four grouped designs at the package defaults the group standard deviation now
  clears the dbarts hand-off bar - lag-1 below 0.8 and ESS at least 100 per 1000
  - in eight of twelve fits, where before it cleared it in none. Posterior means
  are unmoved within Monte Carlo error. This is a draw-moving change for every
  model with a random-effect block; the option
  `stan4bart.ridge_move = FALSE` restores the previous behavior, which is how the comparison above was
  measured. `skip` remains the escape hatch for what the move does not reach -
  notably the residual standard deviation, which pays the BART-versus-parametric
  alternation whether or not there is a random-effect block.

* Fixed the parametric element of `skip` (`"stan"` in 0.0-13) reaching the sampler and being consumed
  by nothing: the parametric block took one transition per BART sweep whatever
  it was set to, while the `"bart"` element had been honored throughout. It now
  takes that many parametric transitions per sweep during sampling and keeps the
  last, at no change to the number of draws returned. It helps where
  coefficients or random-effect standard deviations mix slowly; `?stan4bart`,
  "Tuning the sampler", says when. Warmup
  keeps one parametric transition per sweep at any `skip`, so that the
  parametric block cannot outrun the still-growing forest and park the response
  mean in the random intercepts. The default is still one of each.

* Fixed `dbarts_results.structSize` never being set by the dbarts 1.0
  flat-C-API port, which caused the versioned-struct field gate to skip
  populating every run's output buffers (usually masked by the buffers
  otherwise reading as zero). Found and fixed while recording this arc's
  Stan-era baselines.

* A fit with an `offset` and an `offset_type` other than `"default"` is now the
  fit of the model without the part the offset replaces. In 0.0-13 most of
  what such a fit gave was the posterior of no model:
  - Under `"fixef"`, `"ranef"` and `"parametric"` the replaced effects were
    still estimated and the residual standard deviation was taken after them,
    while the BART part was fitted to the offset in their place. The fit is now
    draw for draw the one of the formula without those effects. The replaced
    effects have no draws, and asking for them stops. (The trees of a binary
    fit under `"parametric"` were right.)
  - Under `"bart"` a binary fit read latent values drawn from the trees, which
    are not in the model, and its effects wandered or were far off. (A
    continuous fit was right.)
  - An offset of zero on every row was dropped, and the whole model fitted. It
    now replaces the part.
  - `extract()`, for types `"ev"` and `"ppd"`, left the offset out under
    `"fixef"` and `"ranef"`. `predict()` left out the fit's own offset, and
    added one given in the call to every part, the replaced one with them. All
    now give the offset plus the parts that are left.

  None of this touches a fit with no `offset` or with `offset_type = "default"`.

* Under `offset_type = "bart"`, `extract()`, `predict()` and `fitted()` with
  `type = "indiv.bart"` now stop: that part is the offset, and the trees that
  are still drawn have nothing to do with the fit. A continuous fit now warns
  when the response less the offset averages more than one standard deviation
  from 0, as when the offset leaves out the overall level; that makes `sigma`
  or the group effects' spread too large.

* A `prior_covariance` with an infinite value, or one of 0 or below, now stops
  with a message. In 0.0-13 it could end the R session or fit without a word.

* A `|` inside a function other than `bart()`, as in `I(u | v)` or
  `as.numeric(u | v)`, is now R's "or", a column like any other, as in `lm()`.
  0.0-13 read it as a group term, `u` grouped by `v`.

* `diag(x | g)`, from lme4 2.0, now fits the model that `lmer` fits: each
  column of the term, a factor's or `poly()`'s included, has a variance of its
  own and no correlation. 0.0-13 fit it as `(x | g)`, with a correlation.
  `us(x | g)` is now read, as `(x | g)`. `cs()`, `ar1()` and
  `diag(x | g, hom = TRUE)` have no counterpart and stop.

* `bart()` inside another function or beside `:`, `*`, `/` or `^` now stops and
  says what to write: `bart(log(x))` for `log(bart(x))`, and `bart(u + x)` for
  `u * bart(x)`. 0.0-13 could fit another model with no message, as
  `u + bart(x)` for `u * bart(x)`. So does `bart()` in a group term, or inside
  another `bart()`.

* A column of the data named `bart` is now a term like any other; 0.0-13 left it
  out of the model with no message.

* A group term without a predictor, `(0 | g)` or `(0 || g)`, now stops and is
  named. 0.0-13 left `(0 || g)` out with no message.

* With `QR = TRUE`, a `callback` is given the coefficients of your
  predictors, as `extract()` gives them. 0.0-13 gave it those of the rotated
  predictors. `QR = TRUE` with `keep_fits = FALSE`, which stopped with
  "non-character object(s)", now fits.

* `normal("a")`, and a list made by hand with a value that is not a number,
  now stop with a sentence that says what is wrong. A list made by hand with
  `dist = "cauchy"`, which stopped with "object 'prior_dist' not found", now
  fits, as `cauchy()` does.

* Fixed three defects in drawing random effects for brand-new grouping
  levels under `sample_new_levels = TRUE`, all of which required a grouping
  factor with more than one predictor (a random slope); intercept-only
  factors were unaffected. The per-draw covariance was sliced with
  `drop = FALSE`, leaving a 3-D array where `chol()` requires a square
  matrix, so the path errored outright; the standard normal draws were
  allocated with `n_predictors^2` rows instead of `n_predictors`; and the
  Cholesky factor was both transposed at construction and applied with
  `crossprod`, so the draws carried covariance `R R'` rather than the
  target `Sigma` (equal only when `Sigma` is diagonal). Such a
  prediction now works whatever units the slope's predictor is in, times in
  seconds included.

* Fixed `predict` capturing a positionally-supplied `type` as `offset`:
  `predict(fit, newdata, "ev")` either errored on a non-numeric addition or,
  for the `indiv.*` types, quietly returned the default `"ev"` component.

* Fixed `as.matrix` collapsing the whole draw array into a single column
  instead of reshaping it to (iterations x chains) by parameters.

* Fixed `as.array`'s `include_warmup` silently returning the post-warmup
  draws: the internal warmup-expression rewriter recognized only an object
  literally named `object`, and `as.array`'s argument is named `x`.

* Fixed a spurious length-recycling warning whenever a grouping factor
  gained new levels, from comparing random-effect row names with `==`
  rather than `identical()`.

* Fixed a binary response's 0/1 `weights` being silently dropped. `dbarts`
  1.0-0 changed what 0/1 weights mean for a probit fit: they no longer weight
  the likelihood (a weighted probit has no tractable latent-variable form) and
  instead name the rows in and out of it. `stan4bart` discarded that
  membership, so every row re-entered the likelihood regardless of `weights`.
  The sampler now keeps the 0/1 weights on its data, where `dbarts` reads them
  as the rows in the likelihood, including the sampler rebuilt after a
  `saveRDS`/`readRDS` round trip; a non-0/1 weight vector on a binary response
  is refused with `dbarts`'s own message, as before.

* The warning that `extract()`, `fitted()`, `predict()` and `residuals()` give
  for arguments they do not use now names them. `extract()` and `predict()`
  also say so when one is `dbarts`'s spelling of an argument written with an
  underscore here: `combineChains` for `combine_chains`.

* `extract()`, `fitted()` and `predict()` given a vector for `type` that is not
  the default, such as one a wrapper forwards, stop with an error naming the
  allowed types instead of "'arg' must be of length 1".

* Weights given as a data column, or any weights given with `subset`, now
  reach the counterfactual rows of a fit with `treatment`, as weights given as
  a vector already did, instead of the fit warning "weights specified but not
  found in test data - ignoring" and dropping them. `type = "ppd"` draws on
  the counterfactual rows of a weighted treatment fit change as a result, each
  row taking its unit's own weight as the fitted rows do, or, where the weights
  are written with the treatment, as `ifelse(tr == 1, w, 1)` is, its weight at
  the other one. A fit with `test`
  data reads the weights from the test data by the same expression as for the
  fit, so a weights column the formula does not name is no longer dropped.
  The fit stops where the weights cannot be evaluated on the test rows.
  Test rows without weights draw at weight 1: those of a `test` that lacks a
  column for a variable that the weights name, in the data or outside it, and,
  for weights given as a vector, which are the training rows' alone, all of
  them (0.0-13 read them on the test rows when they had
  the test rows' count). A variable of the column's name outside `test` with
  the test rows' count was read silently before, so the test draws of such a
  fit change. The fit no longer warns about these rows, as 0.0-13 did
  ("weights specified but not found in test data"); `extract()` and
  `fitted()` of `type = "ppd"` at the test rows, and `predict()` of `type =
  "ppd"` at new data given no weights, warn once per call that "predictive
  draws at rows with no weights assume weight 1", naming the column to add
  when the weights name one. The other types, an unweighted
  fit, the training rows and a treatment fit's counterfactual rows, which draw
  at the fit's weights, do not warn. A variable in the weights
  expression that is not a column of the data is read for the test rows as for
  `predict()`.

* `extract(type = "ppd", sample = "test")` on a weighted fit with
  `na.action = "na.omit"`, the default, gave every row after a row dropped for
  a missing value the weight of a neighbor when the weights were given as a
  vector; R's "longer object length is not a multiple" warning was the only
  sign. Each row now takes its own weight.

# stan4bart 0.0-13.1

## Bug fixes

* A formula can use `m[, 1]`, and `ifelse(a, b, c)` inside `bart()`: each is
  read as one term. 0.0-13 stopped.

* `dbarts::bart(w)` in a formula is `bart(w)`. Other fitting functions of
  `dbarts`, such as `bart2()`, stop with a message that says what to write;
  0.0-13 stopped with an internal error.

* A wrapper that passes `offset`, `weights`, `subset` or `treatment` through its
  `...` is read as `lm` reads it, where the argument was written. 0.0-13 refused
  an unquoted `treatment` passed this way.

* `subset`, `weights`, `offset` and the terms of the formula have one value
  throughout a fit, as in `lm`. 0.0-13 worked them out again for each part of
  the model. With `subset = sample(n, m)` it fit each part to different rows and
  gave no message: refit such models. `subset = runif(n) < 0.8`, which stopped
  with a dimension mismatch, now fits.

* A function can make the groups of a group term, as in `(1 | factor(g))` and
  `(1 | interaction(a, b))`; 0.0-13 stopped with "couldn't evaluate grouping
  factor".

* `predict()` takes a `na.action` for the rows of `newdata` that have a missing
  value, as `predict()` of a `bart()` fit does: `na.pass` gives `NA` for the
  rows that are otherwise refused, `na.omit` leaves incomplete rows out,
  `na.exclude` gives `NA` for them, and a function of your own may fill them in.

* A `na.action` of your own is called once, on every variable of the model, and
  the model is fit to what it returns. 0.0-13 called it for each part, which
  stopped with a dimension mismatch for a function that left no record of the
  rows it dropped, and fit the response in its old order to the predictors of a
  function that sorted the rows.

* Weights and offsets given as a one-column matrix or as a `Matrix` package
  value are read as vectors, by the fit and by `predict()`.

* `predict()` and `test` rows read `poly()` with what the fit's rows gave it;
  0.0-13 stopped. `offset()` terms are read on the new rows themselves.

* A fit no longer adds `weights` and `offset` objects to your workspace.

* Compiles and fits under Eigen 5, which a coming release of RcppEigen
  brings; the package failed to compile there, and once compiled crashed when
  fitting. Report and fix thanks to Dirk Eddelbuettel.
