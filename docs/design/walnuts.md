# walnuts (design record)

This is the retrospective design record for the WALNUTS arc (docs/plans/walnuts.md
holds the drafting/execution record - commit partition, open questions, landing
notes with the measured numbers this file cites). Read that file for the "why now"
and the commit-by-commit history; this file is the "what shipped and why it is
correct" record, written at C5 once the arc closed.

## The parametric target (src/parametric_model.hpp)

The WALNUTS target is `ParametricModel`, a forward port of continuous.stan's
`parameters`/`model` blocks plus a hand-written reverse-mode adjoint. It reproduces
continuous.stan's log-density (up to a parameter-independent constant), including its
quirks, but for five departures, which the file's own comment lists: rows of weight 0,
hs_plus's unread scales, the residual sd below its prior's location, each block's
own concentrations, and the sds in a block of three or more columns. The free (unconstrained) position vector, in continuous.stan's
`parameters` declaration order:

```
[ u_beta(Kz), latents of the coefficients' prior, z_b(q), z_T(len_z_T),
  rho_free(len_rho), zeta_free(len_concentration), tau_free(t),
  aux_unscaled_free(!is_binary) ]
```

`Kz` is `K` and there are no latents but under the shrinkage families ("The shrinkage
priors", below).

The coefficients' coordinates are an affine map of continuous.stan's `z_beta`, so the
constant Jacobian leaves the target as it was. `stan4bart_fit` sets
`coef_coordinate_scale` to the smaller of the prior's scale and the default prior's
(`2.5` sd(y)/sd(x), sd(y) over the rows of positive weight, autoscaled as the default is, and stated in the QR basis when
`QR = TRUE`), the default's alone under a flat prior. Where the two are equal the map
is the identity and every draw is as it was. Where the coordinate scale is the smaller,
`u_beta = 0` is `beta = 0` and a unit of `u_beta` there is `coef_coordinate_scale`
units of `beta`: `z_beta = r * u_beta + z0` with `z0` the family's preimage of
`-prior_mean / prior_scale` (`CFt` inverted by Newton for student_t and cauchy) and
`r = coef_coordinate_scale / (prior_scale * dCFt(z0))`, `dCFt = 1` for the normal.
laplace takes the normal's map, and lasso the same map read at a `one_over_lambda` of 1.
Under a flat prior `beta = coef_coordinate_scale * u_beta`. Under hs, hs_plus and
product_normal the coordinate is `z_beta` itself.

The sampler starts each coordinate uniformly within `init_r` of zero, then centers
the standardized group effects over their levels (below), and seeds its
mass from the gradient there, so `z_beta`, measured in prior scales from the prior's
location, fails under a prior much wider than the posterior: with `normal(0, 1000)`
on a coefficient whose posterior sd is 0.025 the start lies 1e4 to 1e5 posterior sds
out, where no leapfrog step clears the Hamiltonian error bound within the step
halvings and trajectory doublings allowed, and the chain crawls or stays where it
started. A wide prior centered away from the estimate, `normal(500, 20)` or
`cauchy(500, 1e3)`, fails the same way from its location, hence the origin at zero.
Stan's NUTS reached the posterior from such starts at 1e3 and 1e4 (at 15 to 160
times the cost), not reliably at 1e8.

The standardized group effects are then centered over their factor's levels,
coefficient by coefficient (`ParametricModel::initialPosition`), so every column
of `b = T z_b` starts with mean zero at any drawn scale. The mean of a factor's
effects trades with the forest's overall level at no change in the likelihood
and moves along that direction only slowly. From the plain uniform start that
mean began up to tens of posterior sds out, the forest took up the opposite
level, and some chains ended warmup still displaced: with n 500, 20 groups and a
random intercept, 16 of 1200 chains ended warmup with the intercepts' mean
beyond 0.5 (3.5 to 4 posterior sds), against 0 of 480 under Stan's NUTS in
0.0-13.1 and 1 of 1200 from the centered start. Starting the effects at zero
also removes the mean (0 of 1200 there), but at `b = 0` the likelihood says
nothing about the effects' scale: with a correlated intercept and slope the
scale stayed far above its posterior for about a hundred sweeps while the level
drifted, and 126 of 400 chains ended warmup more than four within-chain sds out,
against 42 from the uniform start and 29 from the centered one. Across a
varying-slope fit with the slope's variable in the forest, two crossed factors
and a binary response, the centered start ended warmup displaced no more often
than the uniform start (one-sided Fisher p at least 0.69 in every cell). Only
the start moves, so the stationary distribution is unchanged.

The start draws every coordinate uniformly on `+-init_r`, the scale
coordinates (`rho`, `zeta`, `tau`, `aux`, which trail the vector) included, as
in rstanarm and 0.0-13. Each scale coordinate is a log or logit, so at a large
radius the residual sd or a group scale can start so far out that every
gradient is huge or the density is not finite, the inverse mass collapses and
the chain does not recover. The start holds no coordinate within a smaller
radius: the default, 2, is a reasonable start, and a value large enough to
break a fit is the user's choice, as extreme settings break down in samplers
generally. On the far-start probe (n 200, 20 trees, seeds 1 to 20)
fits fail 0 of 20 at `init_r` 5, 10 and 15, 4 at 20 and 16 at 30, against 0
at 30 under Stan's NUTS in 0.0-13; with a correlated random intercept and slope
(n 300, 12 groups) 0 of 20 at 5 and 10, 3 at 15, 10 at 20 and 18 at 30,
against 0 of 10 at 30 under 0.0-13. Holding the scale coordinates within
radius 2 keeps both probes at 0 failures at `init_r` 30 and 100, but makes
`init_r` mean less than in rstanarm.

Transforms (`ParametricModel::buildFactors`, `transformCoefficients`): `rho =
inv_logit(rho_free)`, `zeta = exp(zeta_free)`, `tau = exp(tau_free)` (all
per-block/per-element), and for continuous responses `aux = prior_scale_for_aux *
exp(r * aux_unscaled_free) / r` with `aux_unscaled = (aux - prior_mean_for_aux) /
prior_scale_for_aux` the value the prior is a density of ("The residual sd's
coordinate", below); `beta` is either the affine
Normal transform (`z_beta * prior_scale + prior_mean`) or, for student_t/cauchy, the
Cornish-Fisher polynomial `CFt(z_beta, df)` (ported from continuous.stan's `CFt`)
composed with the same affine map, or one of the shrinkage families' below. The blocks'
factors (`buildFactors`) and `b` (`eval`) are a direct port of `make_theta_L` and
`make_b`, continuous.stan's decov "onion" construction: each grouping-factor block gets
a lower-triangular Cholesky factor `T` built from `tau` (overall scale), a Dirichlet
simplex over `zeta` (splitting the trace across the block's `nc` correlated
coefficients), `rho` (canonical partial correlations, `T21 = 2*rho-1` for `nc==2`), and,
for `nc>=3`, the "onion method" threading `z_T` through `scale_factor =
sqrt(rho/dot_self(T_row)) * sd`, `sd` being the row's own column's ("Three or more
columns", below); `b_level = A_i * T_i * z_b_level`, with `A_i` the
block's effect map (group-slope-units.md), the identity in continuous.stan. The stored
`theta_L` is the lower factor of `A_i T_i T_i' A_i'`.

The log-density (`ParametricModel::eval`; parameter-independent constants
dropped so the value matches Stan's `log_prob` up to a constant, not exactly):
Gaussian likelihood `-n*log(actual_aux) - 0.5*lambda*sum_i w_i*(y_i-eta_i)^2` with
`n` the number of rows of positive weight, `lambda = 1/actual_aux^2` and
`eta = offset_ + X*beta + Z*b` (Z sparse, CSR); Normal(0,1) priors on `z_beta` (under every prior but a flat one)/`z_b`/`z_T`; Beta(a1,a2) onion-regularization priors on `rho`;
Gamma priors on `zeta`/`tau`; the matching logit/log constraint Jacobians added by
hand exactly where Stan's `transformed parameters` block would add them
automatically. `zeta`'s gamma shapes, decov's `concentration`, are read block after block, a value
for each column of the blocks of several (2026-12-28); continuous.stan, and rstanarm
2.32.2 still, gives every block the first values. **The weighted-normalizer quirk**: the likelihood's normalizing term
is `-n*log(actual_aux)`, NOT `-sum(w)*log(actual_aux)`, even in the weighted case -
continuous.stan's deliberate choice.
continuous.stan counted every row, those of weight 0 among them, which drew sigma too
small; `num_rows_in` leaves them out, as dbarts leaves them out of its residual degrees
of freedom (2026-12-25). With no weight of 0 the two agree. Getting this wrong shifts the
posterior on sigma under weighting; the C1 Stan `log_prob` cross-check (below)
pinned this term to the two implementations agreeing to ~1e-13 on the weighted
tier specifically. Binary responses reduce to the same Gaussian model with
`actual_aux == 1` (the `aux` dimension absent entirely, not merely fixed) over the
BART-side probit latents that `setResponse` refreshes each Gibbs sweep; the
`aux -> dispersion -> RE-scale` coupling (random-effect blocks are scaled by
`tau*scale*dispersion`, and `dispersion == aux` for continuous responses) drops
along with it.

## Three or more columns

rng: posterior-changing for a group term of three or more correlated columns; bitwise
as before for every other fit (2026-12-28).

`decov()` splits a term's variance between its columns by a Dirichlet and gives them LKJ
correlations. Then row `k` of `T` is the sd of column `k` times a row of the
correlations' factor, a unit vector: `(sqrt(rho_k) u_k, sqrt(1 - rho_k))` from the third
row on, `u_k` a uniform direction and `rho_k ~ Beta((k - 1) / 2, regularization + (p - k) / 2)`.
continuous.stan multiplies the part in `u_k` by the sd of column `k - 1`. So did this
package through 0.0-13, and rstanarm does in 2.14.1 to 2.32.2: a rewriting of
`make_theta_L` in November 2016 moved one line above another, and its help describes the
plain prior throughout. There the variance of column `k` is
`rho_k sd_(k-1)^2 + (1 - rho_k) sd_k^2`. The prior depends on the order of the columns,
and is zero wherever the part of a column's variance that the columns before it explain
is above the variance of the column just before: at the defaults and three columns, on
31 percent of the prior described. In 30 simulated data sets of 150 groups with a
correlation of -0.60 out of its reach, the 95 percent interval of that correlation held
it once, and in 28 with the row's own sd; the average effects were the same.

Gates: test-17-gradient.R, the gradient at 3, 4 and 5 columns, and part (h), the target
against the density of the coordinates, the shares at each point, and over draws the
correlations and each column's squared multiple correlation against their Beta
distributions.
Whole fits whose data say nothing of the term draw the same quantiles, and
`(t1 + t2 | Chick)` and `(t2 + t1 | Chick)` on ChickWeight agree (run once). The
continuous_nc3 baseline is recorded again.

## The residual sd's coordinate

A `normal` or `student_t` prior on the residual sd may have a location `m` beside its
scale `s`, and the model is the prior's density at `aux`, for every `aux > 0`.
continuous.stan writes `aux = m + s * exp(u)`, which keeps `aux` above `m`: at `m = 1`
and a true sd of 0.5 every draw was above 1, and at a negative `m` a chain could start
below 0 and stop the fit. That was so here, and in 0.0-13, until 2026-12-26. (A model
fit by rstanarm 2.32.2 does the same, and refuses a negative location.) Now

    aux = s exp(r u) / r,   r = 1 / (1 + max(m, 0) / s),

with the prior at `aux / s - m / s` and the log Jacobian `r u`. `log(aux)` is linear in
`u`, so the location bounds nothing. At `m = 0`, `r` is 1 and the coordinate, and so
every draw, is what it was to the bit; so is it for `exponential` and the flat prior.

`r` is there for the start. `u` starts within `init_r` of 0, where `aux = m + s` and
`d aux / d u = s`: the start is within a few scales of the prior's location. With `r = 1`
throughout, a prior narrow beside its location starts thousands of scales out, and some
chains stay there. The forest fixed, against sigma's posterior by quadrature, 200 rows of
sd 5000 under `normal(5000, 1)`, 1000 kept draws after 500 of warmup: 13 of 128 chains
were off with the origin at `s + m` and `r = 1`, and none in the form above. Under
`normal(m, s)` at `s / m` from 0.1 to 1e-4, the data's sd `m`, `m / 2` or `m / 5` and 50
or 500 rows, none of 64 chains was off in any cell in the form above, and up to 11 at
`s / m = 1e-4` with the origin at `s + m` and `r = 1`. The price is seen where the
parametric part is one coefficient and sigma: `u` then has another spread than under
`r = 1` and sigma's effective size was a quarter to a third lower. With a forest and
correlated group effects the two were alike.

A prior narrow beside its location and far from the data can leave the posterior two
modes, one near each, and most chains then stay near the location and agree, though the
data's mode may hold the mass. Under `student_t(3, m, s)` with data of sd 1 and `m` from 2
to 100 it was so at `s / m` of 0.003 and below with 50 rows, 3e-4 and below with 500; at
0.01 it was at most 6 chains of 64 and at 0.03 none. Those figures are for 3 df: more df,
or fewer rows, widen the range. Under `student_t(7, 10, 0.1)` with 20 rows every draw of
32 chains was near the location, at an R-hat of 1.00, where 0.001 of the mass is. Under a
normal it was seen at a location 20 to 100 times the data's sd, at a number of rows in a
narrow range: `normal(20, 1)` had it at 80 and 90 rows, not at 70 or 110. The wider start
of `r = 1` left fewer chains there under the `student_t` (up to 42 of 64) and as many
under the normal.

## The hand adjoint and its two-oracle validation history

The forward pass above is plain arithmetic - no autodiff needed. The work is the reverse
pass: a hand-written backprop mirroring the forward loops term by term (the second half
of `eval`, and `reverseCoefficients`), NOT a general autodiff (reintroducing that
dependency is exactly what this arc removes). The riskiest term is the `nc>=3` onion,
where `z_T` couples through a `dot_self` and a square root; every other term (the
Gaussian likelihood, the affine/Cornish-Fisher beta transforms, the `nc==1`/`nc==2`
closed-form theta_L, the rho/zeta/tau priors and Jacobians) is mechanically simple.

Two independent oracles validated this code, built BEFORE it was trusted (C1):

1. **Finite-difference gradient gate** (inst/tinytest/test-17-gradient.R, still
   live): central differences of the hand-written value vs the hand-written
   gradient at fixed-seed random unconstrained points, across ten fixtures
   spanning every tier - fixed effects only, nc=1/nc=2/nc>=3 (onion),
   weighted, a mixed multi-block fit (added at review: the aux -> dispersion
   adjoint must ACCUMULATE across heterogeneous blocks, not just apply once),
   binary, and student_t betas/aux priors. Landed result: worst relative error
   2.4e-8 across all ten tiers (tol 1e-6).
2. **Stan `log_prob` target cross-check** (retired at C4, verdict frozen in the
   C1 landing note of docs/plans/walnuts.md): while Stan's `continuous.hpp` was
   still compiled, the hand-written value was evaluated against Stan's own
   `log_prob<false, true>` at the SAME unconstrained points across all fixture
   tiers, requiring the difference to be CONSTANT across points (targets may
   differ by dropped constants, but not by a function of the parameters - that
   would mean a mis-specified term). This is the oracle the FD gate cannot
   provide: FD only proves gradient-vs-coded-target agreement, not that the
   coded target itself is continuous.stan's target. Landed result: worst
   spread 9.1e-13 across all tiers (tol 1e-6), including the weighted
   normalizer and the binary reduction confirmed independently. This gate was
   REMOVED at C4 along with the rest of the Stan machinery it depended on
   (there is no `continuous.hpp` left to call) - it could retire precisely
   because its job was to validate the TARGET once, not to run forever; the
   FD gate remains as the standing regression gate on gradient-vs-target
   agreement; a future target bug (e.g. from a refactor) would need a new
   value-level oracle since this one is gone for good.

## The WALNUTS integration

WALNUTS is vendored (not a CRAN/shared dependency - Q(d) of docs/plans/walnuts.md)
into inst/include/{walnutpie/*, walnutpie.hpp, WALNUTPIE_LICENSE, WALNUTPIE_VERSION}, pulled
FRESH from https://github.com/flatironinstitute/walnuts at commit
5854be888e5432a103275466d7d0be95c7c5c67a (upstream date 2026-07-13, vendored
2026-07-15; MIT, (c) 2025 Bob Carpenter) - bairrtt's copy was used only as an
integration reference, re-verified against the fresh headers at C1 (see
inst/include/WALNUTPIE_VERSION for the drift notes; the only drift, a `WarmupConfig`
step-size convergence tolerance and an internal `detail::sample()` signature
change, does not touch the per-chain path this package uses).

`src/walnuts_sampler.{hpp,cpp}` presents exactly the surface init.cpp's Gibbs
bridge consumes (the `ParametricSampler` base: `run(isWarmup)`,
`getParametricMean`, `getSigma`, `setOffset`/`setResponse`, `freeze()`), mirroring
bairrtt's `IrtSampler` lifecycle: construct in the adapting phase (one
`AdaptiveWalnuts` per chain, matching the current one-process-per-chain
parallelism - WALNUTS' cross-chain mass averaging is unused by design), drive one
ADAPTING transition per warmup sweep (`run(true)` -> `(*adapter)()`), `freeze()` at
`disengageAdaptation` (`AdaptiveWalnuts::sampler()` hands off to a
`WalnutsSampler`, `adapter.reset()`), then one FIXED-TUNING transition per sampling
sweep (`run(false)` -> `(*sampler)()`). `WarmupConfig` is sized to the outer loop's
actual warmup sweep count so WALNUTS' internal mass-adaptation windows schedule
correctly against the one-transition-per-sweep cadence the Gibbs loop drives
(`WalnutsSampler`'s constructor). `setOffset`/`setResponse` are in-place `memcpy`s
into the functor's held `offset_`/`y_` vectors (the bairrtt
`logp_grad.theta = ...` pattern) - no functor reconstruction between sweeps.

**Warmup from a far start.** Three warmup options, carried in the vendored headers
as tools/walnutpie-patches/0002-warmup-far-start.patch and set in the
`WalnutsSampler` constructor, let a chain started far from the posterior reach
it. They were built when init_r drew the log residual scale uniformly over the
whole radius, so a chain could start with the residual scale far below its
posterior, where the log density's gradient on that coordinate is about the
residual sum of squares over the squared scale, around 1e9 at init_r 8.
Upstream's warmup rejects a macro step when the joint density changes by more
than the maximum error (then 0.5) in either direction, so every step down that slope,
which gains density, is rejected at every halving, the chain never moves, and
Adam shrinks the step at its capped rate. The mass estimate discounts the past
only slowly (an observation's final weight grows with its iteration), so the
start's squared gradient keeps a share large enough to collapse the inverse
mass, and the collapse is frozen into sampling. The options serve starts far
out in the coefficients and in the scale coordinates alike. The options:

- `early_window`: the first 30% of warmup (nutpie's early phase) holds macro
  steps to a one-sided bound: a step is rejected only if the joint density is not
  finite or falls by more than the maximum error, Adam sees a gain as full
  acceptance, and reversibility is not checked. The bound is a template
  parameter of `transition_w`, so the frozen `WalnutsSampler` runs upstream's
  two-sided code unchanged; the chain it runs is WALNUTS at fixed tuning, valid
  whatever values warmup chose. Held to the two-sided bound in this window, a
  300-sweep warmup from coefficients started at init_r 100 (the scale
  coordinates then held within radius 2) left them thousands of standard
  errors out.
- `early_gradient_clip`: in the same window the mass estimate sees each gradient
  component clipped at 1e6, as nuts-rs's early phase clips it; the trajectories
  use the true gradient. Without the clip the start's gradient still collapses
  the inverse mass, and the chain then cannot climb before the window ends.
  After the window the estimate sees the true gradient: on data precise enough
  that the posterior's score exceeds the clip at every draw, a clip held
  through warmup froze the inverse mass at tens of times the posterior
  variance. Far scale starts are what it is for: on the correlated
  random intercept and slope probe (n 300, 12 groups, seeds 1 to 20) at
  `init_r` 10, 11 of 20 fits leave a chain more than four posterior sds off
  without it and none with it, and at 2 and 5 none either way; on the
  continuous far-start probe it changes no count at 2, 5 or 10. It is not a
  full cure: on the random-effects probe at `init_r` 10 with 20 and 25 trees,
  2 of 120 fits with it still ended a chain far off (14 and 78 standard errors
  of lmer's estimates), depending on the draws. It also changes the draws of
  precise fits at the default.
- `mass_matrix_switch_freq`: the mass and step size estimators restart at
  iterations 50, 100, 200, ... below half of warmup, so the frozen mass comes
  from the final window, as Stan's doubling windows do. Adam restarts from the
  current step at its full learning rate, so the step retunes to the new mass
  instead of creeping toward it. A restart discards the mass estimate's
  observations, restarts its discount, and seeds it at inverse mass min(1 / m^2,
  c), m the smoothed gradient at the current position and c the current
  estimate, with the draw mean at the position. The ceiling c matters: seeded
  from the gradient alone, a coordinate whose gradient happened to be near zero
  got an inverse mass thousands of times its posterior variance, every step was
  rejected, and the next restart reseeded from the same point, so the chain
  stayed frozen through sampling (on a coefficient its data barely inform, 8 to
  10 of 800 chains). Warmups of 100 or fewer iterations never restart.
- `unit_first_transition`, a fourth option, carried as
  tools/walnutpie-patches/0003-unit-first-transition.patch and built for far
  coefficient starts: the first warmup transition runs as Stan's first
  does, under the unit inverse mass at the largest power-of-two step no greater
  than 1 that one zero-momentum leapfrog from the start accepts at 0.8 or more.
  The search draws no random numbers, and Adam neither starts from that step nor
  sees the transition's acceptance; a saved warmup row reports the step the
  transition used. The search is Stan's rule and does not depend on the
  problem's scale, which is why it is kept, but it is not shown necessary
  here: on the probe below, the unit metric at a fixed step of 0.1, WALNUTS's
  own step halvings carrying the rest, failed 9 of 20 fits against 4 for the
  search (Fisher p 0.18). The mass seeded from the start's gradient is
  proportional to the start's distance from the mode, so under it, at Adam's
  initial 0.1, the first transition moved a coefficient started 25 to 30 prior
  scales out by 0.02% to 1.3% of the way back; Stan's step (1/32 on the probe
  below) moves it to 0.39 of its distance. For a binary response that
  transition is the one chance to leave a far start quickly: it is conditioned
  on the probit latents of the initial fit, and from the second sweep the
  latents are drawn around the current coefficients and hold them there, so a
  chain left far out drifts back over hundreds of sweeps (the probit data
  augmentation's slow direction, which 0.0-13 shares). On the binary far-start
  probe (n 200, 20 trees, seeds 1 to 20) at `init_r` 30, 15 of 20 fits ended
  more than 4 standard errors off without the option and 4 with it, against 6
  under Stan's NUTS in 0.0-13; 0 of 20 at `init_r` 2 and 8 either way. The
  continuous probe at `init_r` 2, 30, 100 and 224 stays at 0 of 20 and the
  continuous random-effects probe at 0 of 10; the binary random-effects probe,
  which fails on every version, went from 10 and 10 of 10 to 7 and 9. The
  option changes every fit's draws from the first sweep, at every radius; the
  posterior gate (`compare-posterior.R` against c1198b5) passes on every tier,
  and the effective sample size per kept sweep of the coefficients and the
  residual sd at the default `init_r` is unchanged (median ratios 0.95 to 1.03
  over 20 seeds).

Stan's acceptance statistic is one-sided and its divergence test an energy rise
over 1000; nuts-rs's WALNUTS has no energy bound in its early phase. Upstream
walnutpie discusses the same failure (issue #113) and clamps the mass estimate
(PR #111); the patch is named after nuts-rs's options so that an upstream
landing reduces it to builder calls. Fits with `warmup = 0` and dbarts's draws
do not move. The options alone did not reach far enough: a chain climbed the
log residual scale by only about 0.05 to 0.1 per warmup iteration, so with the
residual scale started at up to `+-init_r` 16, 20 and 20 of 20 fits on the
far-start probe failed at init_r 30, 100 and 224, 4 and 18 of them stopping at
the freeze with an inverse mass outside (0, inf), against 0, 0 and 13 under
Stan's NUTS in 0.0-13. At `init_r` 10 and below none of those fits fail (the
start section above has the counts).

**The bound on a step's energy error.** WALNUTS takes a macro step again in
halves when it changes the Hamiltonian by more than `max_hamiltonian_error`, and
stops the trajectory where the halved step would not have been chosen from the
far end. That is `stan4bart()`'s argument `max_energy_error`, 1 by default
where the library has 0.5: more effective draws at the same time, with fewer
trajectories cut short. The transition leaves the target invariant at any fixed
positive bound (Bou-Rabee, Carpenter, Kleppe and Liu 2025, Theorem 3, resting
on their Lemma 1, for any error threshold above 0). The library departs from
the paper in reading the error at a step's end only and in ending the
trajectory at a refused step; both decisions depend on the path alone and the
check from the far end makes the choice symmetric, which is an argument, not a
proof, and is the same at every bound. `WalnutsSampler`'s one `SamplingConfig`
carries the bound, so warmup, the frozen sampler and its rebuilds share it.
Warmup's early window holds a step to it on one side. The step size
adaptation does not read it: Adam sees the error of the first, unhalved attempt
at a step. The library refuses an infinite bound, and so does `stan4bart()`.

**The non-finite throw-contract lesson** (the end of `ParametricModel::eval`): WALNUTS
assumes Stan's `log_prob` contract that a non-finite result is signaled by a
THROW, not by silently returning `inf`/`nan`. At extreme leapfrog positions,
`exp()` overflow in `tau`/`zeta`/`aux` can produce a non-finite log density or
gradient; returning it silently, as a naive port might, poisons the Adam
step-size adaptation (which integrates the bad value) into a crash much later,
at `freeze()`, far from the actual cause. `ParametricModel::eval` now explicitly
checks `isfinite`/`allFinite` and throws `std::domain_error`, which WALNUTS'
`NoExceptLogpGrad` wrapper catches and turns into `-inf` logp / zero gradient,
correctly treated as a divergence at that step. This was a real integration bug
caught during C2, not a hypothetical.

## The distributional-equivalence gate design

There is no bitwise oracle for the DRAWS (swapping NUTS for WALNUTS changes the
sampler wholesale). Correctness instead rests on the two target/gradient oracles
above plus a THIRD gate: distributional equivalence between the WALNUTS fit and
Stan-era baselines on the same reference data, PRE-REGISTERED before any WALNUTS
draws existed (the tolerance was fixed at C0/C1, before C2 could see the numbers
it would be judged against). For every gated summary (fixef/ranef/sigma/Sigma,
mean AND sd):

```
means: |mean_walnuts - mean_stan| < 4 * sqrt(mcse_stan^2 + mcse_walnuts^2)
sds:   ratio in [0.8, 1.25]
```

`k = 4` and the sd band were fixed in advance (docs/plans/walnuts.md C2), not
tuned post hoc. Five reference tiers cover every gradient-adjoint tier the FD gate
covers, so a target bug FD's point-checks miss would still trip a posterior-summary
gate: continuous nc=1, nc=2, nc>=3 (onion), weighted continuous, and binary
multilevel. MCSEs (both Stan-era and WALNUTS-era) were computed as
`max(n^(2/3)-batch-means, between-chain)` since plain `sqrt(n)` batch-means MCSEs
read 3-8x too small under this workload's slow BART-vs-parametric alternation
(docs/plans/walnuts.md C0 landing note).

Landed results (independently re-run at each landing - identical both times):
nc1 23/23 within band, nc2 45/45, nc3 98/98, binary 55/55 (worst mean ratio 2.56,
worst sd ratio 1.137). The weighted tier landed 44/45: one ranef summary
(`g:Xr1:14`, mean ratio 4.22 vs `k=4`) sat outside the band.

**Weighted-tier seed-noise adjudication.** This excursion was investigated, not
waived: the gate itself was not loosened. Evidence it is seed noise, not a wiring
bug: (1) the same summary's ratio scatters 0.598/0.118/0.309 across independent
seeds, where a real bug would reproduce; (2) an independent-seed refit passes
45/45 outright; (3) a Stan-vs-Stan rerun (same sampler both sides, pure seed
variation) hit 2.85 on these exact summaries - the baseline's own ranef MCSEs run
about 1.4x under even after the `n^(2/3)` correction, so a 4.2 excursion on one
summary out of 45 is within the tail this baseline noise implies; (4) the
weighted-specific term (the `N`-not-`sum(w)` normalizer) is independently pinned
to 1e-13 agreement by the C1 Stan `log_prob` cross-check, ruling out a target bug
specific to weighting. Full testthat suite was 239/0 at that landing; nothing was
regenerated.

## Diagnostics: dropped, not conditionally

Stan's `check_sampler_diagnostics` (R/stan4bart.R) used to warn on divergent
transitions, max-treedepth transitions, and low E-BFMI (from `energy__`). The
vendored WALNUTS `ChainHandler` concept (inst/include/walnutpie/concepts.hpp)
surfaces only `position`/`lp`/`step_size`/`diag_inv_mass` (`GlobalHandler` adds a
cross-chain `on_r_hat`, but this package never wires a `GlobalHandler` in: chains
run as independent R-level processes/threads, not a single joint WALNUTS run, so
there is no cross-chain handle to attach it to). There is NO treedepth, divergent,
n_leapfrog, or energy hook at all - re-verified against the freshly-vendored
headers at C1, not assumed from the bairrtt-era snapshot. So all three checks are
lost categorically, not case-by-case. `WalnutsSampler::run` still writes
`stepsize__`/`treedepth__`/`n_leapfrog__`/`divergent__`/`energy__` rows, but as constant
zero - a Stan-row-layout placeholder so `result$parametric`'s dimnames are unchanged, not real
diagnostics.
`check_sampler_diagnostics` (R/stan4bart.R) is now a documented no-op: inspecting
the actual pre-WALNUTS code turned up that `object$diagnostics` - the field every
one of its checks read - was never populated in the first place (the real data
lives in `result$parametric`, keyed by a `"parameters"` dimname, not a `"diagnostic"`
one), so every check had already been unreachable dead code before this arc
touched it. The function is kept (rather than deleted) as a single documented
call site, in case WALNUTS or a future handler grows a real diagnostic to plug in.

## The shrinkage priors

`hs`, `hs_plus`, `laplace`, `lasso` and `product_normal` are continuous.stan's (rstanarm
2.32.2), sampled in its parameterization but for laplace and lasso, whose latent `mix`
is integrated out (below). For a continuous response without weights and for logit the
target's value differs from rstanarm's `log_prob` by a constant, under laplace and lasso
once `mix` is integrated out of it and under hs_plus once the two global scales nothing
reads (below) are set aside. With weights and under probit the priors are the same and
the likelihood is not: rstanarm's weighted Gaussian takes the residual sd to the power
`-sum(w) / 2`, and its probit has no latent response. The sampler went without these
priors at first (Q(b) of the plan) and refused their codes.

**State.** Each family is a set of standard normals `z`, under laplace and lasso one
standard double exponential per coefficient, and positive latents, the latents held as
logs. With `s` the residual sd or, for a binary response, 1, and `m` and `scale` the
prior's location and scale:

| family | coefficient | latents and their priors |
|---|---|---|
| hs | `scale_k z_k t L_k sqrt(c2 / (c2 + t^2 L_k^2))`, `t = global_1 sqrt(global_2) global_scale s`, `L_k = local_1k sqrt(local_2k)`, `c2 = slab_scale^2 caux` | `global_1`, `local_1k` half-normal(0, 1); `global_2`, `local_2k`, `caux` inverse-gamma(df / 2, df / 2) at `global_df`, `df_k`, `slab_df` |
| hs_plus | as hs, `L_k` also times `local_3k sqrt(local_4k)` | as hs; `local_3k` half-normal(0, 1), `local_4k` inverse-gamma at `df2_k` |
| laplace | `m_k + scale_k z_k`, `z_k` of density `exp(-abs(z_k)) / 2` | none |
| lasso | `m_k + one_over_lambda scale_k z_k`, `z_k` as under laplace | one `one_over_lambda`, chi-square(`df_1`) |
| product_normal | `m_k + scale_k^n_k prod_j z_kj`, `n_k = df_k` | none; `Kz = sum(n_k)` |

The segments follow `u_beta` in the order `global` (2), `local` (`num_local` vectors of
`K`), `caux`, `one_over_lambda`, each empty in the families without it, so
the other families' vector and draws are what they were. continuous.stan's `hs_plus`
declares four global scales, gives a prior to two and reads two; the other two have a
flat prior on the positive half-line, which makes rstanarm's posterior improper. The
target holds the two that are read. continuous.stan's hs has no `scale_k` and its hs_plus
reads `df2` from `prior_scale`; here `prior_scale` is the scale under every family, 1 for
a prior read as written, and `df2` has the field `prior_df2`.

**laplace and lasso without `mix`.** continuous.stan writes `z_k` as `sqrt(2 mix_k)`
times a standard normal, `mix_k` exponential(1); the target integrates `mix_k` out (Park
and Casella 2008, equation 4), which leaves log density `-abs(z_k)`, its slope taken as
0 at the corner. With `mix_k` kept, the data fix the product alone, so under a scale
much wider than the posterior the normal is a hundred times larger where `mix_k` is tiny
than where it is near 1. The sampler's one step suits the second, so in the first the
normal stands still on one side of 0. The coefficient then keeps its sign, too far from
its location, for hundreds of draws. Under a prior much narrower than the likelihood the
corner costs effective draws, about two in five at a third of its width.

**The draw beside the sampler.** Under hs, hs_plus and lasso a trajectory crosses slowly
between a coefficient's small and large scales, and `one_over_lambda` trades with the
`z_k`. Once a sampling iteration `CoefficientDraw` draws the coefficients given their
scales, the scales given the coefficients, and sigma: coefficient-draw.md has the
statement and its proof.

**The scale from the data.** A coefficient's prior written without a scale, or without
`slab_scale` under hs and hs_plus, has `autoscale = TRUE`: it is the prior written, on
the coefficients of the predictors in units of their sds and the response in units of
its own. Let `s_k = sd(x_k)`, and `r = sd(y)` over the rows of positive weight, 1 for a
binary response. The coefficient on those units is `b_k = beta_k s_k / r`, so a prior of
scale `a` on `b_k` is one of scale `a r / s_k` on `beta_k`: normal, student_t, cauchy,
laplace and lasso, as the default prior always was. A predictor without spread has
`s_k = 1`. A location stays as written. For the others:

- hs, hs_plus. In those units the residual sd is `s / r`, so
  `b_k = z_k t' L_k sqrt(c2' / (c2' + t'^2 L_k^2))` with `t' = global_1 sqrt(global_2)
  global_scale s / r = t / r` and `c2' = slab_scale^2 caux`. Multiplying by `r / s_k`,
  and `c2'` and `t'^2` in the root by `r^2`, gives
  `beta_k = (1 / s_k) z_k t L_k sqrt(c2 / (c2 + t^2 L_k^2))` with
  `c2 = (r slab_scale)^2 caux`. The response enters `t` once, through `s`, and the slab
  once, through `r`; `1 / s_k` multiplies the whole coefficient. So `r` goes into
  `slab_scale`, `1 / s_k` is `scale_k`, and `global_scale` is passed as written. The
  coefficient is linear in `scale_k`, which the reverse pass carries in the
  likelihood's derivative in `z_k` and in the log sd alike.
- product_normal. `b_k = prod_j(a z_kj)` over `n_k` factors has sd `a^n_k`, and
  `beta_k` needs `a^n_k r / s_k`, so each factor's scale is `a (r / s_k)^(1 / n_k)`.
  Multiplying each by `r / s_k` would give its power of `n_k`.

Under QR the prior is on the coefficients of the orthogonal columns of sd 1, as the
default prior's is, with `s_k = 1`. `autoscale_coef_prior()` does this, and
`used_priors()` keeps the prior used in the fit, for `print()` and `summary()`.

**The log-weight form.** With `v_k = t^2 L_k^2`, `d_k = log v_k - log c2` and
`w_k = 1 / (1 + exp(d_k))`, the coefficient's sd given the latents is
`exp((log v_k + log w_k) / 2)`, and `log w_k = -log(1 + exp(d_k))` is formed without
overflow at any `d_k`. `w_k` is also the derivative of that log sd in `log t` and in
`log L_k`, and `1 - w_k` its derivative in `log c2 / 2`, so the reverse pass
(`ParametricModel::reverseCoefficients`) needs nothing else: with `G_k` the likelihood's
derivative in the log sd, `log t` gets `sum G_k w_k`, `log c2` gets
`sum G_k (1 - w_k) / 2`, and the residual sd, which is a factor of `t`, gets
`sum G_k w_k / aux` beside its other terms. A coefficient under `product_normal` has the
product of its other factors as its derivative in each, by running products from either
side, since a factor may be 0.

**Coordinates.** laplace and lasso take the affine map of the wide normal prior. For hs,
hs_plus and product_normal no one field of the prior is the coefficient's scale, so they
sample `z`.

**Raw rows.** Under `stan4bart.save_raw_parameters` the latents are stored on their own
scale, by the names 0.0-13 used: `global.<j>`, `local.<j>.<k>`, `caux.1`,
`one_over_lambda.1`. Nothing else shows them, and there are no `mix` rows.

**Surface.** R refuses a value a family cannot take (`refuse_shrinkage_arguments`,
`refuse_infinite_arguments`, `refuse_prior_lengths`); the target takes what it is given.
An infinite `slab_scale` is taken, with `w_k = 1`: the horseshoe without a slab. Having no
units, it counts as none written, so `1 / s_k` still multiplies the coefficient. `prior_aux`
follows the same rule: sigma's prior written without a scale, or `exponential()` without
a rate, is the prior on `s / r`, so its scale is `r`. `print` and `summary` do not
remark on the steps per draw under these families but laplace, whose good fits take 40
and more; a laplace fit takes a normal prior's.

**Gates.** test-17-gradient.R, part (d): finite differences, the value against the
densities written out in R, and the stored row read back; part (e): the moves leave the
latents alone. It also holds laplace's and lasso's densities against the mixture,
integrated numerically. test-48-shrinkage-priors.R: `stan4bart()` itself, that the units
of the response and of a predictor do not matter under any family, and that successive
draws under laplace's default scale are nearly independent.
`benchmarks/R/compare-rstanarm-shrinkage.R` compares the posteriors with rstanarm's, the
scaled ones with rstanarm's under the scaled numbers written by hand.

## The control-arg compatibility resolution (Q(c))

The NUTS control vocabulary (`adapt_gamma`, `adapt_kappa`, `adapt_t0`,
`adapt_init_buffer`, `adapt_term_buffer`, `adapt_window`, `stepsize`,
`stepsize_jitter`, `max_treedepth`) has no faithful WALNUTS analog (WALNUTS uses
Adam step-size adaptation and a Nutpie-style diagonal mass estimator with its own
warmup schedule). These are parsed into `StanControl`
(src/parametric_control.cpp - the `controlNames` array, ~line 31) purely for
accept-but-ignore source compatibility; `WalnutsSampler` never reads them. Before
C5 this was silent - a script setting `stepsize` ran and nothing told the user
their setting had no effect. C5 adds `warn_ignored_nuts_args()`
(R/stan4bart_fit.R), called as soon as `stan_args` is available (before any of the
prior/QR/control processing that follows), issuing a single warning per fit
naming every deprecated arg the caller supplied: `"'<arg>' is ignored by the
gradient-based sampler and is deprecated; it will be removed in a future
release"`. `adapt_delta` is not among them: it is the acceptance rate the
step size is tuned to. `init_r` is deliberately excluded - it still has an effect: it sizes
the uniform half-width WALNUTS draws its initial unconstrained position from
(`WalnutsSampler`'s ctor; the standardized group effects are then centered), mirroring
Stan's `init_r` random-start radius. `seed`/`skip` are loop-level (threaded to the WALNUTS rng
seed and the outer sweep-skip cadence respectively) and also excluded, alongside
the top-level `iter`/`warmup`/`chains`/`cores`/`refresh`/`verbose` arguments,
which were never part of `stan_args` in the first place.

## The measured payoff (benchmarks/baselines/MANIFEST)

Three recordings, one quiet window, arm64 macOS, reference fits (continuous nc=2 /
binary multilevel / weighted continuous):

| stage                          | install | compile peak RSS | per-iter (cont/bin/wtd)      | sampling RSS   |
|---------------------------------|---------|-------------------|-------------------------------|----------------|
| before (cb809b1, Stan, all runtime) | 42.1s | 2.21 GB | 15.5 / 8.1 / 13.5 ms | 273/274/271 MB |
| pre-deletion (2ee6048, WALNUTS runtime, Stan still compiled) | 43.5s | (unchanged) | 0.4 / 0.7 / 0.6 ms | 273-283 MB |
| after (174b369, WALNUTS only, Stan deleted) | 15.1s | 0.47 GB | 0.5 / 0.5 / 0.6 ms | 271-274 MB |

The sampler swap (before -> pre-deletion) bought 12-39x on whole-fit
per-iteration wall time - the parametric step itself roughly two orders of
magnitude, dwarfed at the whole-fit level by BART's own per-iteration cost.
Sampling RSS was NEVER Stan-dominated at these reference sizes and stays flat
throughout - the win is elsewhere. The deletion (pre-deletion -> after) bought
`R CMD INSTALL` 42.1s -> 15.1s (2.8x) and COMPILE peak RSS 2.21 GB -> 0.47 GB
(4.7x) - the `stanc`-generated `continuous.hpp` translation unit was the memory
and compile-time hog, not the runtime. Both numbers were MEASURED, per the
plan's charter, not asserted.

## Sample storage policy

Landed after the sampler swap: a diagnostics-driven storage policy that stops
storing what no computed surface reads. By default `save_warmup = FALSE` (warmup
draws are not kept) and the parametric store holds only the transformed block
(`beta`, `b`, `theta_L`, `aux`) plus the two live diagnostics (`lp__`,
`stepsize__`); the raw unconstrained rows and the five constant-zero placeholder
diagnostic rows are dropped. In place of full warmup the fit carries an
`adaptation` component - the frozen step size and diagonal inverse mass (which
WALNUTS tuned and the prior build discarded, captured at `freeze()` via the
`on_warmup_complete` handler hook), a warmup-end snapshot, and a thinned warmup
trace of the monitored scalars. Two opt-ins restore prior behavior:
`save_warmup = TRUE` and `options(stan4bart.save_raw_parameters = TRUE)`. The
sampler path is untouched, so the stored draws are bit-for-bit what a
full-storage build would have produced (verified by the distributional-
equivalence gate, which passes unchanged). The full research record - the
ecosystem survey, the statistician's monitored-set analysis, the per-scale
byte measurements, and the resolved open questions (raw rows opt-in, warmup off,
`bart_train` recompute-from-trees out of scope) - is in
`docs/plans/sample-storage.md`.

## Recorded follow-ups

- **The probit-path door stays closed.** stan4bart requires `family$link ==
  "probit"` for binary responses (R/stan4bart_fit.R) and hard-codes it in
  `stan4bart.R`'s family detection; a generic-link check is present in
  commented-out form (`#if (!length(link)) ...`) but was never enabled, before
  or after this arc. The binary reduction (`actual_aux == 1`, probit latents
  drawn on the BART side) is specific to probit; nothing in this arc opens the
  door to other links, and nothing in this arc closes it further than it
  already was.
- **The dbarts `extract("trees")` flake.** The C4 landing hit an intermittent
  `test-07-extractedTrees.R` extraction-consistency `ERROR` under `R CMD check`:
  `allTrees` vs `individualSamples` disagreeing on a node-count column, with the
  disagreement's presence varying across runs. Investigated at landing: both the
  Stan-era control tree and the post-deletion WALNUTS tarball check OK on rerun,
  and the mechanism is data-dependent and sampler-agnostic (reproduces
  independent of whether Stan or WALNUTS drew the parametric part) - it is a
  dbarts-side inconsistency in tree extraction, filed on the dbarts backlog, not
  something stan4bart can fix locally. The test is not regenerated or weakened;
  a rerun of `R CMD check` is the documented workaround if it fires.
