# logistic-family

Status: PLANNED 2026-12-13; revised 2026-12-13 from its blind critique (dbarts scratch/s4bfam-crit/report.md:
H1, H2, M1 to M7, L1 to L7 all taken). Board item bartc-stan4bart-route-family (dbarts board vdorie/1),
ruled dec-B925 ("(c)", 2026-12-12, with the close-out's correction C42). S0 landed in dbarts (d2ce64b0d); S1 landed
in stan4bart (pull request 24, branch logistic-family-r1, merged 2026-12-15 as fe693b7). S2 was built and reviewed
2026-12-17 to 2026-12-18 on branch logistic-family-s2 (Landing, below): C10 fired and its reference route was
built; C9's coverage trigger was reported to the maintainer. S3 (bartCause) is not built.

agent: one opus implementer for S0 (dbarts) and S1 (stan4bart), effort high; one opus reviewer who runs mutants
on S0 and S1; a sonnet implementer and reviewer for S2 (gates) and S3 (bartCause).
rng: NEUTRAL for every fit that exists today: gaussian and probit fits, and every fit that gives no family, keep
their draws bit for bit (test-reproducibility.R and the posterior baselines unchanged). NEW for the logit fit,
which has no stream to keep. dbarts S0 is NEUTRAL in dbarts: no existing dbarts path calls the shared level move
on a logistic sampler. It moves stan4bart's logit draws, whose move is turned off while dbarts answers
DBARTS_UNSUPPORTED: test-reproducibility.R's binary_logit pin, which has `(1 | g.1)`, moves from the first
sampling draw once S0 reaches dbarts' reference build, so S0's landing re-records that pin (Order, below).
window: after stan4bart's level-rank (with level-move under it) lands on main, and after dbarts'
level-shift-capi lands on dbarts main (it has); before the joint 1.0-0 release.
budget: dbarts under 40 lines of engine code (the predicate in `sharedLevelShiftApplies` and its comment), the
header's two sentences, about 100 lines of tests/cpp and about 250 for the end-to-end gate's logistic arms;
stan4bart about 150 lines of R, 80 of C++, 250 of tests and harness; bartCause about 20 lines and its tests.

## Goal

`stan4bart()` takes a `family` argument as rstanarm does: gaussian, or binomial with the logit or the probit link,
also spelled "probit" and "logistic" as dbarts spells them. With no family it follows the response as today. A
binomial logit fit draws from the logistic mixed model with a BART term: dbarts' Polya-Gamma logistic model for
the forest, and the Bernoulli-logit likelihood for the coefficients and group effects. bartCause's `bartc` passes
`family` and `args.trt`'s family through on its stan4bart route, so a family means one model on every route.

## Context

- The ruling: dec-B925 in dbarts' ledger; the evidence and the message as sent: dbarts scratch/bc-s4b-route/
  (evidence.md, message.md). Today `stan4bart()` picks `binomial(link = "probit")` for a 0/1 response and
  `gaussian()` otherwise, and has no `family` formal; `bartc` on the route warns "arguments not used: 'family'
  (not an argument of stan4bart)" for every family.
- The two-block Gibbs loop: `stepParametric` (the sweep hook) and `recordDraw` (the draw callback) in
  src/init.cpp; `handOff` gives the parametric part the BART fit as its offset and, for a binary response, the
  probit latents as its response. The parametric target: `ParametricModel::eval` in src/parametric_model.hpp,
  whose "Gaussian likelihood" block serves both families (unit sd and no aux dimension under `is_binary`).
- dbarts' logistic model: `LogisticResponse` in dbarts src/bartcore/model.hpp. omega_i ~ PG(w_i n_i, eta_i),
  working response kappa_i / omega_i - offset_i under precision omega_i; omega is a member held between sweeps
  and redrawn by `Chain::drawAugmentation` at the head of every sweep. `Chain::runSweeps` runs the sweep hook,
  then `maybeDrawCollapsedRescale`, then `drawAugmentation`, then the trees. dbarts.h states it as a contract
  (`dbarts_sampler_getLatents`: "each sweep draws them first, after any change made since the previous sweep
  and before its trees"; for logistic the latents are precisions, not locations).
- The same "marginal step, then the exact latent draw" argument already stands in dbarts for its collapsed
  rescaling move: docs/design/collapsed-scale-move.md, "The latents".
- Plans read: walnuts.md (the target and its FD gate), walnuts-warmup.md (the seeded mass and why the step probe
  is not run: 5 of 32 binary-tier chains stuck), re-scale-mixing.md ("The shared level move against the mixing
  bar"). dbarts: docs/plans/level-shift-capi.md and docs/design/level-shift-capi.md on branch level-shift-s1.

### What this builds on in level-rank (and level-move under it)

- The shared level move: `drawSharedLevel` in the hook, before the ridge move and the WALNUTS transitions;
  `ParametricModel::levelFactors`, `lowerLevels`, `splitLevel`; option `stan4bart.level_move`. It calls the chain
  view's `drawSharedLevelShift`, which dbarts answers DBARTS_UNSUPPORTED for a logistic sampler (level-shift-capi
  call C10: only gaussian with normal errors and probit were checked), and `drawSharedLevel` then turns the move
  off for the fit. Before S0 a logit fit ran without the move; S0 has landed.
- The level bar and its harness, benchmarks/R/bench-level.R, whose "binary" cell (probit) S2 copies under logit.
  With the move off the probit cell read 3 of 100 fits over R-hat 1.01 (bar: 5), so the move matters less for a
  binary response than for a gaussian one; the bar run decides, not this note.
- The fixed-effect design built in one place (44c22ed: a formula with no intercept that holds a factor); the
  logit start (`binary_start`, through `range_fixed_block`) reuses the start's design path unchanged.
- The posterior baseline posterior-baselines-66ba0d7.rds (binary tier with the level move) and the
  test-reproducibility.R replay on dbarts' reference build; S1 must leave both unchanged.
- test-17-gradient.R's gradient entry (`stan4bart_logdensity_grad`), which S1's finite-difference check of the
  logit block uses.

Branch hygiene: this branch is cut from main; it rebases onto main once level-rank merges, before S1 starts.
exact-t (t coefficient priors) and shrinkage-priors (plan) also edit `ParametricModel::eval`, in the prior part,
not the likelihood block; whichever lands second rebases.

## 1. The sampler

### The choice

The BART half runs dbarts' logistic model as it stands (Polya-Gamma). The parametric step targets the
Bernoulli-logit likelihood with omega integrated out: WALNUTS on

    log p(theta | f, y) = sum_i w_i [y_i eta_i - log(1 + exp(eta_i))] + log h(theta) + const,
    eta_i = f_i + x_i' beta + z_i' b + o_i,  gradient in eta_i: w_i (y_i - plogis(eta_i)),

with f the forest's fit, o the user offset, w the 0/1 weights and h the parametric prior. The y the parametric
part holds stays the observed 0/1; only its offset changes per sweep. No latents are handed over.

Alternatives:

- (b) Polya-Gamma throughout: the parametric step conditions on omega, a weighted Gaussian with precisions omega_i
  and response kappa_i / omega_i - f_i - o_i, as the probit step conditions on z. No new likelihood code (the
  weighted Gaussian block at unit sd), and plain Gibbs. Against: theta mixes through the augmentation; the start
  trap walnuts.md records for probit (a far start held in place by latents drawn around it) applies to omega
  too; the per-sweep weights change the target's curvature under a mass matrix adapted to an average of them.
- (c) Holmes and Held's latent-logistic augmentation, as BART's `lbart` uses: not what dbarts' engine runs; out.
- Recommended (a): the parametric conditional is exact, the decisive point below is met by the engine's
  documented order, and the cost is one likelihood block.

### Proof sketch

State x = (T, mu, k, theta): tree structures, leaves, the leaf scale, and the parametric position (beta's
coordinates, standardized effects, covariance parameters). omega one latent per row. Target

    pi(x, omega | y) prop. to p(T) p(mu | T, k) p(k) h(theta)
                              prod_(i: w_i = 1) 2^(-1) exp(kappa_i eta_i - omega_i eta_i^2 / 2) PG(omega_i; 1, 0),
    kappa_i = y_i - 1/2,

a row of weight 0 being out of the likelihood and carrying no latent the trees read. By Polson, Scott and
Windle (2013), Theorem 1 (b = 1, a = y_i), integrating each omega_i out gives exp(eta_i)^(y_i) / (1 +
exp(eta_i)): the omega-marginal pi(x | y) is the logistic posterior stan4bart reports; and by the same theorem
pi(omega_i | x, y) = PG(1, eta_i), which `LogisticResponse::refreshLatents` draws exactly.

One sampling iteration runs these kernels, in the code's order (the hook, then the sweep):

1. K_L, the shared level move (`drawSharedLevel`; needs S0): a full Gibbs step on the orbit (f + c, b - c),
   which leaves every eta_i, hence every likelihood term and omega's conditional, unchanged; it preserves pi
   (dbarts' level-shift proof, revision 3, its section "A logistic response").
2. K_R, the ridge move (`ridgeMove`): moves tau and z_b with b fixed; free of the likelihood; preserves pi.
3. K_W, `skip` WALNUTS transitions on theta: each leaves pi(theta | T, mu, k, y) invariant, so K_W preserves the
   omega-marginal pi(x | y). It reads no omega.
4. K_C, dbarts' collapsed rescaling move when it fires: preserves pi(x | y) and reads no latent
   (collapsed-scale-move.md).
5. D, `drawAugmentation`: omega ~ pi(omega | x, y), exactly.
6. K_T, the trees, leaves and k, each conditioning on omega: each preserves pi.

Lemma. If kernels K_1, ..., K_m act on x alone, read no omega, and each leaves pi(x | y) invariant, then K_1 ...
K_m followed by D leaves pi(x, omega | y) invariant. Proof: if (x, omega) ~ pi then x ~ pi(x | y); after the
kernels x' ~ pi(x | y), since they ignore the input omega; omega' ~ pi(omega | x') makes (x', omega') ~ pi.

So K_W K_C D preserves pi, and with K_L, K_R and K_T each preserving pi, the iteration does. K_C runs between
K_W and D, so van Dyk and Jiao's "immediately" does not hold literally; the lemma covers the gap (both kernels
ignore omega), and with it their trimming step. This is van Dyk and
Jiao (2015), Section 3.1: a step with reduced conditioning (here, theta given f with omega marginalized) run by
MH (here, WALNUTS) is proper when it is "followed immediately by a direct draw from the complete conditional of
the reduced quantities"; their Sampler Fragment 6 (Section 3.3) is the two-step case, an MH step on psi_1 given
psi_3 then psi_2 ~ p(psi_2 | psi_1, psi_3). Their warning case is the converse: an MH step that depends on the
current value of a quantity a preceding step trimmed (their Sampler 5). Here no step between K_W and D reads
omega, and K_T, which reads omega, follows D.

The decisive point: omega persists across sweeps (`LogisticResponse`'s member, also stored by `storeState`),
and the WALNUTS step moves eta without conditioning on it. So omega must be redrawn before anything conditions on
it, and it is: D runs at the head of the very next sweep, before the trees, in every sweep, the thinned sweeps
between hooks included. What would break it: a step after K_W that reads omega before D (a level factor from the
precisions, or an engine change moving `drawAugmentation` after the trees). The first is ruled out by stan4bart's
hook reading nothing of omega under logit (no latents channel requested, `handOff` sets no response); the
second by dbarts.h's stated order, which `Chain::runSweeps`' comment also states. Warmup adapts and is
discarded; invariance is claimed for the sampling phase, as for probit.

Every place a stale omega could be read was checked by the critique in dbarts main and level-rank: the hook
(level move, ridge move, WALNUTS, `setOffset`, where `LogisticResponse::setOffset` only rebuilds the working
response from the held omega, which D rewrites); K_C (`logLikelihoodAtScaledFits` reads y, weights, trials and
offset, never omega); D's skipped inactive rows (weight 0 in the composite weights); the draw callback (recorded
sweeps only); `coldStart`'s omega of 1/4 (D runs first in every sweep and in `growForestFromRootSweeps`);
`restoreLatents`; the compiled callback (`stan4bart_draw` carries no latents). K_C's place before D is dbarts'
own contract (collapsed-scale-move.md), not dbarts.h's; the SBC with k sampled (H1) is what exercises it.

Published or ours: the construction is published (van Dyk and Park 2008's framework; van Dyk and Jiao 2015,
Sections 3.1 and 3.3; the identity of Polson, Scott and Windle 2013). The instance, BART's engine with WALNUTS and
a logit likelihood, is ours, and so is S0's extension of the level move (whose proof is ours and refereed). What
is ours in the alternation is facts about code (no kernel between K_W and D reads omega), which tests and the SBC
pin, not new mathematics. S0's proof is dbarts scratch/level-proof/proof-v3.md (revision 3 of the level-shift
proof, section "A logistic response", refereed once: the claim holds, its corrections taken). It argues on both
joints: the orbit holds every eta_i (here the whole log-odds, which the proof writes psi_i), so with omega held
every augmented term is flat along it and the move leaves pi(x, omega) invariant; and the move reads no omega,
so it leaves the omega-marginal invariant too, which is what the lemma below uses. The conditional of the shift
is the same product of priors as for probit. Call C1: no referee round for the alternation; one referee for
S0's section.

Papers, in dbarts scratch/papers: vandyk_jiao-2015.pdf (JCGS 24, 301-327; arXiv 1309.3217; read Sections 2.3
to 3.3), polson_scott_windle-2013.pdf (read Theorem 1), vandyk_park-2008.pdf (JASA 103, 790-796, DOI
10.1198/016214508000000409; the author's copy, read for its three tools: marginalization, permutation,
trimming).

## 2. The surface

`family = NULL` (follow the response) joins `stan4bart()`'s formals after `data`, where `stan_glmer`, `glmer` and
`brm` have it (call C4). One function, `resolve_family`, reads it.

**Read as written.** dbarts does not export its family constructors (`gaussian`, `fixed`, `chisq`, ...), so
`gaussian(sigma = fixed(1))` evaluated as an ordinary argument stops with base R's "unused argument". So
`resolve_family` takes the argument unevaluated (`substitute`, walked back through a wrapper's dots by
`recover_forwarded_argument`, as the prior arguments are) and evaluates it as dbarts' own `resolveFamily` does: in
an environment where the exported vocabulary, `dbarts::dbartsFamilies` and `dbarts::dbartsPriors`, resolves bare
constructor names and everything else falls through to the caller's frame. A `gaussian` call is read as dbarts'
when it names `sigma` and as stats' otherwise (so `gaussian(link = "log")` reaches the link refusal); `binomial`
is stats'. A variable holding a string or a family object resolves in the caller's frame. Result, a stats family
object on the fit:

| written | fits |
| --- | --- |
| NULL (default) | `binomial("probit")` on a 0/1, logical or two-level factor response, else `gaussian()` |
| `binomial`, `binomial()`, `"binomial"`, `binomial("logit")`, `"logistic"`, `logistic()` | binomial, logit link |
| `binomial("probit")`, `"probit"`, `probit()` | binomial, probit link |
| `gaussian`, `gaussian()`, `"gaussian"`, `gaussian(link = "identity")` | gaussian, identity link |

A two-level factor response is coded as glm codes it, its first level 0 (call C11); a logical one as 0/1, as
today. Under the default it is fit by probit, as dbarts' `bart()` fits it; under binomial by the link given. A
factor of more than two levels under binomial is refused as a response that is not 0/1.

Refused, each before any fit, in words like base R's:

- a value that is not a family (a positional `subset` under C4, a number, a data frame): glm's own words,
  `'family' not recognized`
- a family it cannot fit ("nbinom", "ordinal", "student", "multinomial", poisson(), Gamma(), quasibinomial(),
  ...): `stan4bart cannot fit family "nbinom"; use gaussian, binomial (link "logit" or "probit"), "probit" or
  "logistic"`
- another link: `stan4bart fits binomial with link "logit" or "probit", not "cloglog"`, and `stan4bart fits
  gaussian with link "identity", not "log"`
- a dbarts gaussian with a fixed sigma or with a residual prior (call C12): `stan4bart draws the residual
  standard deviation under prior_aux; use family = gaussian and set its prior with prior_aux`
- binomial on a response that is not 0/1 or a two-level factor, a two-column cbind(successes, failures) response
  included: `family binomial needs a response of 0 and 1` (call C5)
- gaussian on a 0/1 response is fit, as glm and rstanarm fit it (a linear probability model).

A constant 0/1 response is fit under an explicit binomial and, under the default, goes gaussian as today
(`unique(y)` has one value); both pinned in a test (L3).

`bart_args = list(family = ...)` keeps its refusal; its reason becomes "use stan4bart's own 'family' argument".
`print` and `summary` show rstanarm's form for every family, `family: binomial [logit]`, `family: binomial
[probit]`, `family: gaussian [identity]` (call C6). Weights under binomial keep today's binary rule, 0 or 1 (call
C7). The help's description says "linear, probit and logistic models".

bartCause (S3): on the stan4bart route `bartc` passes the response's family and `args.trt`'s family through as
written (unevaluated, so stan4bart reads them in dbarts' vocabulary); stan4bart's own refusal reaches the user for
a family it cannot fit. A two-level "ordinal" (the response's or `args.trt`'s) is translated to
`binomial("probit")` before stan4bart sees it (call C8: bartCause's categoryResponse.R already states that a
two-level ordinal is fit as the probit model on every route). The "not an argument of stan4bart" warning for
`family` goes, since `family` becomes a stan4bart formal; test-43-family-outcome-only.R's pin of it is replaced by
pins of the fit's family. The weights message in `bartc` that says "fit by probit BART" names the binary fit
instead. `treatmentDraws` and the response draws read stan4bart's `extract` and `predict` defaults, so site 9's
change needs no edit there.

## 3. The probit assumptions to change

Each site by symbol; "link" means the fit's `family$link`.

1. `stan4bart()` in R/stan4bart.R: the family choice becomes `resolve_family`, reading the argument as written
   (section 2); the response coding of a two-level factor (C11) sits beside it, before `y` is made double.
2. `stan4bart_fit()` in R/stan4bart_fit.R: the check "'link' must be 'probit' if family is 'binomial'" goes; the
   prior comments ("since we use latent variables, this is essentially a gaussian/identity problem") are
   restated: the coefficient prior's scale is not adjusted by link under either link. Under logit that is
   rstanarm's own default (`set_prior_scale` adjusts only probit); under probit it is today's scale, unchanged
   (the help already says stan4bart does not apply rstanarm's probit factor). No number moves.
3. `bart_family` in `stan4bart_fit()`: "logistic" under the logit link. dbarts then takes its own logistic leaf
   scale (`defaultLeafScale`: pi sqrt(3) on the logit scale against probit's 3), as `bart(family = "logistic")`.
4. The common control: `is_binary` stays (no aux dimension), and `link` is added (an integer: 0 identity,
   1 probit, 2 logit) for the C++ (`initializeSamplerFromExpression`) and for the parametric data
   (`data.stan$is_logit`).
5. `ParametricModel` (src/parametric_model.hpp): a member `is_logit`, read in the `WalnutsSampler` constructor
   beside `is_binary`; in `eval`, the likelihood block becomes a branch: under `is_logit`, logp +=
   sum w_i (y_i eta_i - log1pexp(eta_i)) and g_eta_i = w_i (y_i - plogis(eta_i)), in the overflow-safe forms
   (log1pexp(x) = x + log1p(exp(-x)) for x > 0, log1p(exp(x)) otherwise; plogis likewise by sign). The gaussian
   branch keeps its arithmetic and its order, so probit and gaussian stay bitwise. `finalize` refuses
   `is_logit` without `is_binary`. The file comment names the logit likelihood.
6. `createSampler` (src/init.cpp): `DBARTS_DRAW_LATENTS` requested only under probit; `recordDraw` hands
   `draw->latents` only under probit (`handOff` unchanged, its latents NULL under logit). The comment "conditioned
   on the probit latents each draw hands over" says which link does what.
7. `inSampleRmse`: `Rf_plogis(expected, 0.0, 1.0, 1, 0)` under logit (allocates nothing, signals nothing, as
   `Rf_pnorm5` at sd 1); the comment on `recordDraw` naming the one R call it may make names both.
8. `binary_fit` and `binary_start` (R/initial_fit.R): the start fits `binomial(link)`, glm.fit or lme4's glmer
   devfun with the fit's link; the messages "starts from a probit regression" and "the initial probit
   regression did not converge" say "regression" with the link named ("a logistic regression").
9. `extract.stan4bartFit` (types "ev" and "ppd"), `fitted_bart_streamed` and `predict.stan4bartFit`: `pnorm`
   becomes `object$family$linkinv`, which is `pnorm` for every probit fit, so their values do not move.
10. `print.stan4bartFit`, `print.summary.stan4bartFit`: rstanarm's `family [link]` form (call C6).
11. `refuse_bart_args`'s family reason; man/stan4bart.Rd (description, `family`, the `weights` and start
    paragraphs that say probit); NEWS.md.

Not probit-specific and unchanged: `draw_ppd` (rbinom on the probability), `is_bernoulli_fit`, the 0/1 weight
rule (`refuse_weight_values`), the "bart_range is not used for a binary response" warning, the level move's
glue (it answers UNSUPPORTED or moves), mvbart (gaussian only).

### The start for 0/1 outcomes under logit

The risk the board names is walnuts-warmup's: a step-size probe at construction left 5 of 32 binary-tier chains in
a rejection state through sampling. That probe is not run (the seeded mass only), for either link. What differs
under logit: the BART offset starts at the logit regression's own part (site 8), on the logit scale, and the first
warmup transition (unit metric, `unit_first_transition`) sees the Bernoulli likelihood itself rather than latents
drawn around the start, so the start trap walnuts.md records for probit does not arise; the gradient in eta is
bounded by the weights. That is an argument, not a run; the stuck-chain census and the far start (S2) test it. No
tuning change is planned; a failure there reopens tuning for logit alone, with probit's settings kept.

## 4. Gates

### Tests (S1, tinytest)

- test-17-gradient.R: the logit block against central finite differences at random positions, every block shape
  the file covers, with and without 0/1 weights, and at |eta| up to 40 (the overflow-safe forms).
- A new test-39-logit-family.R:
  - each spelling in section 2's table resolves to its family and link, `probit()` and `logistic()` in dbarts'
    vocabulary included, and through a wrapper that forwards `family` in its dots;
  - each refusal by its message: `'family' not recognized` for a positional data frame or number;
    `stan4bart(..., family = gaussian(sigma = fixed(1)))` and `family = gaussian(sigma = chisq(3, 0.9))` reach
    the `prior_aux` refusal, not an R error about an unused argument; `gaussian("log")`, `binomial("cloglog")`,
    "nbinom", "ordinal", poisson(); binomial on a continuous, a cbind and a three-level factor response;
  - a two-level factor response: coded with its first level 0, probit under the default, logit under binomial;
    a constant 0/1 response under binomial fits binomial and under the default fits gaussian (L3);
  - `print` and `summary` show `[link]` for each family;
  - the BART sampler's family is "logistic" (read off the fit's sampler model);
  - `extract(type = "ev")`, `fitted` and `predict` equal plogis of the linear predictor's draws; the stored
    in-sample RMSE equals the one recomputed in R with plogis;
  - the start's coefficients equal glm's logit coefficients on the start's rows (as test-25-initial_fit.R pins
    probit's);
  - a row of weight 0 leaves the log density and its gradient unchanged whatever its y (through the logdensity
    entry);
  - a logit fit on data whose forest has no signal gives coefficient posterior means within 3 posterior sds of
    glmer's logit estimates (a coarse pin on the target);
  - a fit with group intercepts under logit takes the level move where dbarts' version supports it (its first
    sampling draw differs from the option-off fit's at the same seed) and runs without it otherwise.
- test-reproducibility.R: the logit fit is appended LAST in the file, so replaying it adds its values and leaves
  every earlier value as it stands; the pins are compared at 1e-12, as on main, and a failure names each pin's
  largest relative difference. It cannot carry M7: a reordered gaussian arithmetic moves its values by about
  5e-14, below that tolerance, and another machine on the same build moves them below it too, so exact text
  failed on CI's runner. The gate that probit and gaussian draws did not move (M7) is the bitwise comparison of
  the pre-change and the changed builds on one machine: every draw of one probit binary_multilevel fit and one
  gaussian continuous_nc2 fit `identical()` at the same seed; it kills the gaussian reorder mutants.
- test-22-binary-weight-mask.R and test-02-binary.R run each case under both links where the case is about the
  binary response rather than probit.

### Against a reference (S2, benchmarks)

- Parametric part against rstanarm. `offset_type = "bart"` replaces the forest with the user's offset, which
  leaves a logistic mixed model with a known offset: `stan_glmer(y ~ 0 + X + (1 | g) + (1 | h) + offset(o),
  family = binomial)` is the same posterior given the same priors. Data: the binary_multilevel tier's design
  (record-posterior-baselines.R: n 400, 20 and 10 levels) under the logit link, o a fixed Friedman term scaled
  to sd 1. The priors stated explicitly in both (normal(0, 2.5) autoscaled coefficients, decov(1, 1, 1, 1)); the
  builder confirms from rstanarm's bernoulli.stan that its decov takes dispersion 1 for a Bernoulli model, as
  `ParametricModel::buildFactors` does, before the run (a mismatch stops the run). rstanarm 4 chains of 10000
  kept; stan4bart 4 chains of 10000 kept at 4 seeds. Pass rule (M3), one 4-sigma rule for both moments: every
  summary's posterior mean within 4 sqrt(mcse_mean_1^2 + mcse_mean_2^2) and every posterior sd within
  4 sqrt(mcse_sd_1^2 + mcse_sd_2^2) (posterior package's `mcse_mean` and `mcse_sd`); summaries: each beta, each
  group sd, the intercepts' means; lp__ excluded (constants differ). This isolates the likelihood code under
  WALNUTS, not the alternation, so a tight band costs nothing.
- The joint, by simulation-based calibration (Talts et al. 2018, Theorem 1 and Algorithm 1; Modrak et al. 2023
  for the data log-likelihood as a test quantity), run after S0 and S1, with the level move on as a default fit
  takes it (H1).
  - Generator: x and groups fixed; the forest and k from `dbarts::samplePriorPredictive` on the spec stan4bart
    builds (family "logistic", n.trees 20, the default leaf prior with k sampled: chi, df 1.5, scale 2, as
    dbartsSpec gives it), which draws the hyperparameters that carry a prior; checked first against the spec
    (the sd of f over prior draws); beta, the group sd and the intercepts from stan4bart's prior;
    y ~ Bernoulli(plogis(f + eta)). With k sampled, dbarts' collapsed rescale move (K_C) fires, which it does not
    at a fixed k (`forestScaleOrbitApplies` needs `updateK`).
  - Fit: one chain, warmup 500; the kept draws thinned to L = 99 at a spacing set by each replicate's minimum
    bulk ESS over the test quantities, the run lengthened until that minimum exceeds 99 (M1; Talts et al. thin to
    the effective sample size). n 100, 10 groups, one fixed covariate.
  - Test quantities: beta, the log group sd, log k, two intercepts, the intercepts' mean, f at two rows, the
    mean of f, and the Bernoulli log-likelihood of y (11).
  - Arms: logit, and probit as a second arm. A failure in the probit arm is investigated, not presumed a harness
    defect: no SBC record of the probit sampler exists.
  - Pass rule: per quantity a chi-square test of the ranks in 20 bins, every p above 0.001 / 22 (Bonferroni over
    11 quantities and 2 arms at family-wise 0.1 percent), the histograms with Talts' 99 percent binomial bands
    kept in the record.
  - Power, run by the critique for ideal independent draws at L 99, N 1000, 20 bins, alpha 0.001/18: a shift of
    0.10, 0.15, 0.20, 0.25 posterior sd is detected 1, 14, 60, 95 percent of the time; a scale of 0.85, 0.90,
    1.10, 1.20, 74, 11, 0.5, 84 percent (slightly less at this rule's 0.001/22). A posterior 10 percent too wide
    nearly always passes. Stated with the result.
  - Mutants, each built in the builder's own library, each run at the logit arm's size and each required to
    fail: (i) dbarts' `drawAugmentation` skipped on every other sweep (the trees read omega drawn before the
    WALNUTS step moved eta: section 1's decisive failure); (ii) the hook handing the parametric part the fit of
    the draw before last (a stale forest); (iii) the BART half run as probit under a logit parametric step. A
    passing mutant blocks the run: the arm is enlarged, n to 400 first and then N to 2000, until it fails, and its
    effect size (the shift or scale it produces in the failing quantity) is reported. Mutant (i) still passing
    at n 400 and N 2000 triggers call C10's reference route. A mutant that only scales the gradient is not one:
    the leapfrog stays reversible and volume preserving, so the sampler stays exact.
- A long reference run for later builds: a binary_multilevel_logit tier added to record-posterior-baselines.R
  and compare-posterior.R, recorded at the tier's reference seeds as the probit tier is, a MANIFEST row. It is a
  drift gate for later changes, not a correctness check (a chain from the sampler under test measures
  self-consistency only); the two above are the correctness checks.

### Mixing, start and time (S2)

- Stuck chains: the binary_multilevel tier under logit, 32 chains at each of 4 seeds, defaults; a chain is stuck
  when its sampling-phase step size is under a tenth of the median chain's or its lp__ bulk ESS is under 10.
  Pass: 0 of 128 (the one-sided 95 percent upper bound on the rate is then 3 / 128, 2.3 percent, against the 15
  percent the probe gave). Probit run beside it on the same build as the control. The thresholds are the
  project's own. This is the run behind section 3's argued claim that the start trap does not arise (L5).
- Far start: test-31-warmup-far-start.R's design (init_r 30, n 200) at 20 fits per link; pass: logit's count
  of fits ending more than 4 standard errors off is at most probit's on the same build plus 2 (walnuts.md
  recorded 4 of 20 for probit). A weak gate, and the margin of 2 is the project's own (L6).
- The level bar: bench-level.R gains a "binary-logit" cell (the binary cell's design, plogis in place of pnorm),
  100 fits on, 100 off, against re-scale-mixing's bar (intercepts' mean, split R-hat over 1.01 in at most 5 of
  100 fits) and its decision rule. The on arm needs S0. A gate.
- The flip condition, reported and not gated (call C9; memory intervals-over-hyperparameter-mixing): what users
  estimate, at equal wall time.
  - On the bench-level cells (logit and probit, each fit to data drawn under its own link): ESS per second of the
    mean of f and of f at five rows (the 5, 25, 50, 75 and 95 percent points of the true probability).
  - bartc's ATE on the stan4bart route (`group.by` with `use.ranef = TRUE`): a semi-synthetic binary outcome on
    the IHDP covariates the repository's ihdp/ study loads (`loadIHDPData`, the sites as groups), y drawn under
    each link from a known f and site effects, 50 replicates per link; ESS per second of the ATE, and the
    coverage and width of its 95 percent interval and of f's at the five rows against the known truth.
  - Trigger: a logit ESS per second under 0.75 of probit's for any of these, or a coverage outside the binomial
    95 percent range around 95 percent at 50 replicates, goes to the maintainer with the numbers. 0.75 is the
    project's own trigger to report, not a published standard (Polson, Scott and Windle 2013 compare samplers by
    ESS and ESS per second with no threshold).
- Time: bench-perf.R's binary_multilevel fit under logit against probit on the x86 timing box, quiet, per
  iteration wall and the ESS per second above. Reported, not gated; a per-iteration ratio over 2 goes to the
  maintainer with the profile (the PG draws against the truncated normals, and the logit block against the
  Gaussian one).

## 5. Slices

Tiers from dbarts docs/plans/README.md, "Process by risk".

- S0, dbarts, engine tier (changes draws for a hook that calls the move on a logistic sampler; in stan4bart,
  every logit fit with a random intercept). The move is on dbarts main (`Chain::drawSharedLevelShift`, the
  view member in dbarts.h's `DBARTS_CHAIN_VIEW_OPS`); S0 widens what it accepts. `sharedLevelShiftApplies`
  admits a logistic response (`LogisticResponse`), binary or binomial with trials, whole counts and the mask
  alike (the proof's call 8; stan4bart passes 0/1 weights and no counts, other dbarts hosts may), one mean
  forest of constant or monotone leaves, as for probit; its comment says why (the augmented terms read the
  log-odds and the held latents only, and an offset write rebuilds the working response from the held
  latents) and that a multinomial sampler, whose family is also logistic, is refused by the combiner and
  forest-count checks. No other engine line changes. dbarts.h changes (the proof's call 11): the scale
  sentence reads "(the probit latent's, or the log-odds for a logistic response)", and the support list adds
  a logistic response, binary or binomial; level-shift-capi's C10 is updated to match. Proof: dbarts
  scratch/level-proof/proof-v3.md, revision 3, section "A logistic response", with its exact test (d);
  refereed once (scratch/s4bfam-s0-referee/report.md), claim holds. Gates:
  - tests/cpp, test_level_shift.cpp's orbit case on logistic samplers: binary with whole counts (a leaf whose
    rows are all of count 0), the mask (a leaf of masked rows only), blocks(), an empty leaf and a stale tree;
    binomial (trials, a row of zero trials, counts); monotone logistic with no empty leaf. Per call, beside
    the gaussian case's checks: the latents bitwise unchanged; the working response equal to kappa / omega -
    offset on every row, formed by the test from y, counts and trials at the offset in force; f + offset and
    the log-likelihood unchanged to 1e-12 relative; the empty leaf at 0; the orbit's moments at 5 standard
    errors, N = 4e4. The status table's logistic row becomes a move; refused rows are added for the negative
    binomial, ordinal and AFT responses, one each, and for a multinomial sampler. test_alloc.cpp's hooked-move
    case and test-capi.R's compiled consumer add a logistic sampler.
  - End to end, an exact gate: arms `logistic` and `logistic-latent` of benchmarks/R/level-shift-exact.R in
    exact-gates.yaml's arms list. Its compiled host runs random intercepts on a logistic sampler with
    binomial trials, counts, a masked row and an offset centered at 3, where the latents' mean moves with
    the log-odds, two trees frozen after a prior draw and k fixed; the host steps by a Metropolis step on
    the exact binomial likelihood (`logistic`, stan4bart's case) or by a Gibbs draw given the latents the
    draw callback delivers, every sweep recorded (`logistic-latent`). The reference is the omega-marginal
    posterior of the occupied leaves and intercepts by importance sampling (at most eight coordinates, stop
    below an effective size of 1e5); means and sds by batch means at 5 standard errors; batches of 25,000 in
    quick mode too, about 11 seconds an arm. Placed there, not in tinytest: the hook is C only and the
    script already builds the consumer; it is a seeded z-bound gate, the class exact-gates.yaml runs; and
    its cost does not belong in the CRAN suite.
  - sanitizers on tests/cpp; the full dbarts suite; snapshots.
  Mutants: the predicate without logistic (tests/cpp's every-call-draws and status row; the gate's
  move-ran stop; stan4bart's on/off test and the level bar's ran-check); `LogisticResponse::setOffset`
  storing the pointer without rebuilding the working response (stale by S on every row): only the tests/cpp
  pin catches it, since stan4bart's later `setOffset` and D both rewrite the working response, so no
  distributional gate can (L4); a probit-style rebuild, latent less offset (tests/cpp); a latent redraw after
  the shift (the bitwise latents pin); the host's factor dropped and the move's offset write skipped (the
  gate); the latent draw moved after the trees, a sweep-order error the tests/cpp part cannot see: the
  gate's `logistic` arm fails it (13 to 18 standard errors out over six seeds at the offset's center of 3, in
  quick mode too, its batches full-size); in `logistic-latent` that order is valid and the arm passes it.
  stan4bart's SBC with the move on and its on/off comparison (S2, run) add to that coverage. On landing,
  stan4bart's binary_logit pin is re-recorded (Order, below).
- S1, stan4bart, engine tier: sections 2 and 3, sites 1 to 11, and the S1 tests. Gates: the full tinytest suite
  (`NOT_CRAN=true`, at_home), test-reproducibility.R on dbarts' reference build with its earlier values unchanged,
  every draw of one probit binary_multilevel fit and one gaussian continuous_nc2 fit `identical()` to the
  pre-change build's at the same seed on one machine (bitwise, so compare-posterior.R need not run; this is M7's
  gate and kills the gaussian reorder mutants, which test-reproducibility cannot, since a machine moves its values
  below its tolerance), the logit FD gradient,
  stan4bart's lint workflow as CI runs it, R CMD check in CI. Mutants for the reviewer: g_eta's sign flipped
  (test-17); weights dropped from the logit block (test-17's weighted case, test-39's weight-0 row); the latents
  channel requested and handed to the parametric response under logit (test-39's no-signal pin; the SBC run);
  `Rf_pnorm5` kept in `inSampleRmse` under logit (test-39's RMSE pin); `pnorm` kept in `predict` (test-39); the
  start fit with probit under logit (test-39's start pin); `bart_family` "probit" under logit (test-39's family
  read); the gaussian branch's arithmetic reordered (the bitwise comparison of the two builds; test-reproducibility
  cannot); `resolve_family` evaluating the argument rather than reading it as written (test-39's fixed-sigma
  case); the factor coded with its last level 0 (test-39).
- S2, stan4bart, gate-only slice (the R-surface tier's review), after S0 and S1 (H1: the SBC runs with the level
  move on): the rstanarm comparison script, the SBC harness (benchmarks/R/sbc-binary.R, both arms, its mutants
  and any enlargement they force), the logit tier in the baselines (a recorded file and MANIFEST row),
  bench-level.R's logit cell, the stuck-chain census and far-start runs, the C9 report (f and bartc's ATE at
  equal time), the timing row; results recorded in this plan's Landing section.
- S3, bartCause, R-surface tier: the pass-through (unevaluated) and the "ordinal" translation for the response
  and `args.trt`, the warning's removal, test-43 rewritten to pin each family's fit on both routes (group.by and
  parametric) and a refused family's stan4bart error (`gaussian(sigma = fixed(1))` included, which must reach
  stan4bart's refusal and not an R error about an unused argument), the weights message, DESCRIPTION's stan4bart
  floor, NEWS. Gates: the bartCause test files touched, then its full suite in CI. Lands after S1, which has merged
  into stan4bart main.

Order: S0 and S1 build in parallel (S1's tests take the move off where dbarts answers UNSUPPORTED); S2 after both;
stan4bart's feature merges once, after S2's records; bartCause after that. When S0 lands on dbarts main, the
stan4bart branch replays test-reproducibility.R as a whole file on dbarts' reference build at that commit and
re-records the binary_logit pin (its other pins must not move: they are gaussian and probit), before S2 records
any logit baseline.

## Left out

- A binomial count response (cbind(successes, failures)) under either link, and count weights: refused now and
  filed as a later board item (calls C5, C7).
- Other links (cloglog, cauchit) and families (poisson, negative binomial, Student-t residuals, ordinal).
- Switching probit to the marginal construction (its draws would move; no evidence it is needed).
- The omega-conditioned reference sampler (alternative (b)), unless C10's rule triggers it.
- mvbart, which fits gaussian outcomes only.

## Cost

Agent hours: S0 4 (build 3, the end-to-end gate's arms included; review 1) plus 1 for the referee; S1 8
(build 6, reading the family as written, the factor coding and the new refusals included; review 1.5; fix
round 0.5); S2 5 (build and runs 4, the C9 report
included; review 1); S3 1.5; the critique and this revision 1. About 20.5 agent hours; 3 more if C10 triggers.
Core-hours: SBC, two arms of 1000 fits with k sampled and thinning by ESS, about 3.5; its three mutants at the
logit arm's size, about 3.5; an n 400 arm if a mutant forces it, about 4 more; the rstanarm comparison about
0.5; the level bar's logit cell (200 fits of 4 chains at about 5 s wall) about 1.1; the C9 report about 0.8; the
stuck-chain census and far start about 0.3; baselines at the reference seeds about 0.5; suites and snapshots on
three repositories about 1; timing on the x86 box about 0.3. About 11.5 core-hours, about 15.5 with the enlarged
arm; none of it before S1 is built.

## Calls

The maintainer is away; dec-B925 (c) covers the feature. The detail calls below are taken now by recommendation
and recorded for his ratification, not held. C4, C5, C6, C8, C11 and C12 change what a user sees: surface calls
for his ratification.

- C1. The alternation is a published construction (van Dyk and Jiao 2015, Sections 3.1 and 3.3), so no
  two-referee proof round; the blind critique checked the mapping. S0's extension of the refereed level-move
  proof gets one referee. Alternative: the full two-referee round for the alternation too (about 2 agent hours).
- C2. The marginal (Bernoulli-logit) parametric step, alternative (a). Alternatives (b) and (c).
- C3. S0 widens dbarts' level move to logistic, so the move behaves alike for both binary links. Alternative:
  ship logit without the move, the bar's off arm deciding (the probit cell passed off at 3 of 100).
- C4 (surface, for ratification). `family` sits after `data`, as in `stan_glmer`, `glmer` and `brm`; a value
  that is not a family, such as a `subset` passed third by position, stops with glm's `'family' not
  recognized`. Alternative: last among the formals, which moves no position.
- C5 (surface, for ratification). A count response (cbind, or a response not 0/1) is refused under both links
  now; binomial counts are filed as a later board item. Alternative: counts under logit only, through dbarts'
  trials, which would make a cbind response's meaning depend on the link (dbarts' probit takes no counts).
- C6 (surface, for ratification). print and summary show rstanarm's form for every family: `binomial [logit]`,
  `binomial [probit]`, `gaussian [identity]`; once logit exists a bare "binomial" is ambiguous. Alternative:
  print the link only for logit.
- C7. Binomial weights stay 0 or 1 under both links: one meaning per family, the same on every route.
  Alternative: whole-number counts under logit, which dbarts takes.
- C8 (surface, for ratification). A two-level "ordinal" becomes `binomial("probit")`, the model dbarts and
  bartCause fit for it on every other route. Alternative: `binomial()` (logit), which reads "the binomial family"
  in the ruling literally but changes the model.
- C9. "Mixes about as well" (dec-B925's flip condition) is reported, not gated: ESS per second of the mean of f,
  of f at five rows and of bartc's ATE on the stan4bart route, with interval coverage and width against a known
  truth, at equal wall time; logit under 0.75 of probit's, or coverage outside its binomial range, goes to the
  maintainer. 0.75 is the project's own trigger to report. The level bar stays a gate. Alternative: gate on the
  ratio.
- C10. No omega-conditioned reference route, provided every SBC mutant fails at the size the run reaches (n 100,
  enlarged to n 400 and N 2000 where a mutant passes). If mutant (i) still passes there, build (b) as a
  test-only route and compare long runs against it (about 3 agent hours, 0.5 core-hour). The rule is fixed now,
  before any run.
- C11 (surface, for ratification). A two-level factor response is coded as glm codes it, its first level 0:
  probit under the default, as dbarts' `bart()` fits it, logit under binomial. Today the default path stops with
  a dbarts internal message, so no existing fit moves. Alternative: refuse it with the 0/1 message.
- C12 (surface, for ratification). A dbarts gaussian carrying a residual specification, `gaussian(sigma =
  fixed(1))` or a residual prior such as `gaussian(sigma = chisq(3, 0.9))`, is refused, pointing to `prior_aux`,
  since stan4bart draws the residual sd under its own prior. Alternative: map a dbarts residual prior onto
  `prior_aux` (no exact map exists for chisq onto rstanarm's priors).

## Verification

- S1: `R CMD INSTALL --preclean .` against a dbarts library of known mode; `NOT_CRAN=true
  tinytest::test_package("stan4bart", at_home = TRUE)` all pass; test-reproducibility.R passes, its diff
  additions only; the two `identical()` draw checks TRUE.
- S2: each script's verdict line and its recorded file, named in Landing with the sha and the library; each SBC
  mutant's failing quantity and p, and the size it failed at.
- S0: `cd tests/cpp && make && ./test_bartcore` with the new cases; `Rscript
  benchmarks/R/level-shift-exact.R quick logistic` and `... quick logistic-latent` passing, with the recorded
  mutants' failing statistics; the full dbarts suite; snapshots; sanitizer build of tests/cpp.
- S3: bartCause's touched test files pass against the stan4bart built from S1.

## Landing

### S2 (2026-12-17, branch logistic-family-s2)

Runs on the x86 box (i3-14100, Ubuntu 24.04, R 4.6.1, gcc 13.3), two cores, against stan4bart's package code at
9dcb746 (for these runs the branch edited only benchmarks/; the C10 section below adds package code) and dbarts
26fef62a9 in its shipped build; the library is named in each row (`ship`, or `mut1` to `mut3` for the SBC mutants,
built by `sbc-binary.R mutant-build`). Sizes and run order were set by an audit of the pilot costs, ahead of the
runs: the mutants first, each stopping at the first 100-replicate check it fails; a correct arm stops early only on
a fail at a tenth of the threshold and passes only at full N; a passing mutant runs alone at n 400; the census adds
a third test; the level bar's off arm at 25 fits unless an on fit passes 1.01. Raw outputs are not kept in the
repository.

Triggers, for the maintainer, first:
- C10 fires. Mutant (i), the trees reading omega drawn before the WALNUTS step moved eta on every other sweep,
  passes SBC at n 100, N 1000 and at n 400, N 2000, so the rule fixed before the runs calls for alternative
  (b), the omega-conditioned reference sampler, as a test-only route with long runs compared against it
  (about 3 agent hours, 0.5 core-hour). The mutant does change the draws (from the first sampling draw, at a
  fixed seed, against the shipped build); its effect on these 11 quantities sits under what N 2000 resolves
  (every rank-normal mean within 0.1 sd, every sd within 0.98 to 1.03). It also broke one fit in 2000 at n 400
  (replicate 682: k could not be drawn, k = 8.8e-165), which the correct build fits.
- C9's coverage trigger fires, under both links alike (below): f at the IHDP 95th-percentile row is covered in
  36 of 50 replicates for logit and for probit. No ESS-per-second ratio is under 0.75; logit is faster on
  every quantity.
- The per-iteration ratio is under 2: 1.869 at 15 rounds with one other core of the box busy, beside the quiet
  pilot's 1.86 (one round); both are under the trigger of 2, and the coordinator took them in place of a
  quiet-box row (2026-12-18).

- Parametric part against rstanarm (compare-rstanarm-logit.R; rstanarm 2.32.2, 4 chains of 10000 kept;
  stan4bart 4 chains of 10000 kept at seeds 1 to 4): `VERDICT compare-rstanarm-logit: PASS (4 stan4bart seeds
  against rstanarm, |z| <= 4 on every mean and sd)`, worst |z| 3.33 on a mean (seed 2), 1.73 on an sd. The prior
  check passed first: bernoulli.stan builds the decov factor at dispersion 1 (its lines 128 and 138), and the
  adjusted coefficient scales agree (4.38402, 4.26013). The design is the binary_multilevel tier's,
  `(1 + Xr1 | g) + (1 | g2)`, so the correlation and slope sd are gated beside the plan's intercept sds. Since
  2026-12-26 decov() reads Xr1 from its mean and over its sd and rstanarm's does not; the script now compares with a
  recorded fit of rstanarm given the column so read, on data whose Xr1 is moved by 1, so the figures above are of
  other data (benchmarks/README.md has the run).
- SBC (sbc-binary.R; the n 100 design: 10 groups, one fixed covariate, 20 trees, k sampled, the level move on;
  one chain, warmup 500, the kept draws lengthened until the smallest bulk ESS over the 11 quantities exceeds 99,
  then thinned to 99; ranks in 20 bins, threshold 0.001 / 22 = 4.55e-5; "short" counts replicates that reached
  64000 kept draws below that ESS). The eleventh quantity is the linear predictor at row 1.
  - Mutant iii (the forest run as probit under a logit parametric step), `mut3`, n 100: `VERDICT sbc-binary [mut3
    logit]: FAIL at N = 100, 4 short`, log k p 8.9e-24 (rank-normal mean 0.94, sd 1.14), the log-likelihood
    3.9e-12; without the 4 short replicates the same (log k 1.0e-23).
  - Mutant ii (the parametric part handed the fit of the draw before last), `mut2`: n 100 `PASS at N = 1000, 0
    short` (smallest p 1.7e-4, the mean of f, rank-normal sd 0.89; the log-likelihood 3.4e-4); n 400 `FAIL at
    N = 200, 3 short`, the intercepts' mean p 2.7e-6 (rank-normal mean -0.05, sd 0.69; without the short
    replicates 2.2e-6).
  - Mutant i (dbarts' augmentation draw skipped on every other sweep), `mut1`: n 100 `PASS at N = 1000, 1 short`
    (smallest p 0.038, the linear predictor at row 1; every rank-normal mean within 0.09); n 400 `VERDICT
    sbc-binary [mut1-n400 logit]: PASS at N = 1998, 57 short (smallest p 0.0111, loglik)`, every rank-normal
    mean within 0.1 and sd within 0.98 to 1.03. Of the 2000 replicates, 682 ended in an error (k cannot be
    drawn, k = 8.8e-165; the correct build fits it, 5052 kept draws) and 681, in the same batch, went unrecorded;
    the run resumed at 683 with errors recorded (`SBC_SKIP_ERRORS`). It passes at the largest size: C10 fires.
  - Correct, probit (`ship`, n 100): `VERDICT sbc-binary [correct probit]: PASS at N = 1000, 32 short (smallest
    p 0.04, log_k)`; every rank-normal mean within 0.05 and sd within 0.94 to 1.02. The first SBC record of the
    probit sampler, with the level move on.
  - Correct, logit (`ship`, n 400, the size the mutants settled at): `VERDICT sbc-binary [correct-n400 logit]:
    PASS at N = 1000, 26 short (smallest p 0.0135, beta)`; every rank-normal mean within 0.09 and sd within 0.95
    to 1.03. Power at N 1000 as the plan states it (a 0.25 sd shift caught 95 percent of the time, a scale of
    0.85 74 percent). The logit arm was not run at n 100 (run order: once, at the settled size); mutant iii's
    fail at n 100 stands beside the probit arm's pass there on the same harness.
- Logit baseline: posterior-baselines-9dcb746.rds, the current MANIFEST row: the five tiers of 66ba0d7
  unchanged and binary_multilevel_logit at the 96 reference seeds (every chain healthy), DBARTS_SHA 26fef62a9
  recorded in the tier. At its test seeds on the recording build: `VERDICT [binary_multilevel_logit]: PASS`,
  55 of 55 means (worst ratio 2.29), 55 of 55 sds (worst 1.022). compare-all gates the tier.
- Stuck chains (stuck-chains.R census, the tier's control, 32 chains at seeds 1 to 4 per link): `VERDICT
  stuck-chains census: PASS (logit 0 of 128 stuck; pass is 0)`, one-sided 95 percent bound 2.3 percent; probit
  0 of 128. Step ratios 0.91 to 1.09 (logit), 0.80 to 1.19 (probit). Third test, the smallest bulk ESS over the
  fixed effects and log group sds: logit 48 at the least (median 312), probit 71 (median 194). lp__ bulk ESS:
  logit 16 at the least (2 chains under 30, median 140), probit 2071; under logit lp__ moves with the forest, so
  the plan's lp__ test has little room there and the third test is the one that reads a frozen parametric block.
- Far start (stuck-chains.R far-start, 20 fits per link): `VERDICT stuck-chains far-start: PASS (logit 0, probit
  5, margin 2)`; logit's largest z 1.02, probit's 9.89 (walnuts.md recorded 4 of 20 for probit).
- Level bar (bench-level.R, cell binary-logit): split R-hat of the intercepts' mean over 1.01 in 0 of 100 fits
  with the move on (largest 1.0009) and 0 of 25 off (largest 1.0029); on worse than off, one-sided Fisher p = 1.
  The bar (at most 5 of 100) holds.
- The flip condition (C9; logit-mixing-report.R, reported, not gated). ESS per second, medians, logit over
  probit, each link fit to data drawn under it: the level bar's binary cells (100 logit fits, 20 probit, move
  on) 2.08 for the mean expected value and 4.25, 2.44, 1.71, 2.88 and 5.72 at the five rows; IHDP (bartc's
  stan4bart route as `stan4bart(y ~ bart(covariates + z) + (1 | site), treatment = z)`, 50 replicates per
  link) 1.58 for the ATE, 1.66 for the mean, 1.30 to 1.48 at the five rows. No ratio is under 0.75. The bench
  cell draws its logit data from the probit cell's linear predictor (plogis in place of pnorm), weaker data on
  the probability scale, which may flatter logit's ESS there; the IHDP arm scales the logit linear predictor by
  qlogis(0.15) / qnorm(0.15), so its two links see near-identical probabilities. IHDP coverage, logit and
  probit: the ATE 45 and 45 of 50 (widths 0.159, 0.157), the mean 47 and 46, the five rows 50, 48, 45, 48, 36
  and 50, 48, 45, 48, 36. `VERDICT logit-mixing-report: TRIGGERED`, by coverage only: f at the 95th-percentile
  row, 36 of 50 under both links against the range 44 to 50 (pbinom 1e-7 at 0.95). There the truth is 0.982
  (logit) and 0.992 (probit) and the mean estimate 0.937 and 0.947, a shrinkage toward the center of about
  1.5 estimate sds that both links share (the same row covered or missed in 46 of 50 paired replicates): a
  property of the forest's fit at an extreme row, not of the link.
- Time (bench-perf.R links, the binary_multilevel tier fit under each link, alternating, each arm's minimum
  over rounds of the warm per-iteration median): `VERDICT links: per-iteration probit 182.2 us, logit 340.6 us
  (minima over 15 rounds); ratio 1.869`; at 5 rounds 1.905, inside 1.90 to 2.10, hence the 15. Per round the
  ratio ran 1.80 to 1.94 over the 15 rounds (1.86 to 1.91 over the 5). Measured while another job held one of
  the box's other cores (load about 2); the pilot on a quiet box (load 0.6, one round) read 1.86. The
  coordinator took the two in place of a quiet-box row. Under 2, so no profile is owed.

Cost: about 19 core-hours on the box (phase 2's runs 18.9, the pilots 0.3, the timing 0.1), against the plan's
11.5, 15.5 with the enlarged arm: mutants i and ii both forced n 400, and mutant i ran to N 2000 there (5.2
core-hours alone), with the box shared by another agent's jobs for most of the night.

### S2, the C10 reference route (2026-12-18)

Build: stan4bart 252fd91 (the route and its harness) for the first runs and 0178341 (the review's fixes, which
change no draw of either route) for the runs at 20000 kept draws and the test suite, over dbarts 26fef62a9 in its
shipped build; libraries `ship`, and `mut1` for mutant (i). The x86 box, two cores.

C10 fired, so alternative (b) was built as a test-only route: the option `stan4bart.logit_reference` makes a logit
fit's parametric step condition on the forest's Polya-Gamma precisions omega, as the Gaussian likelihood at sd 1
with weights w omega on the response (y - 1/2) / omega, refreshed at each draw's hand-off from the latents
channel (`WalnutsSampler::setWeights` is new). It is plain Gibbs on the joint of the forest, the parametric part
and omega: after the augmentation draw dbarts' sweep runs only the zero-sum level shift, which leaves the fits
alone, the trees and k, so the omega handed over is the one the trees were drawn from; stan4bart's level and
ridge moves leave the linear predictor alone; the collapsed rescaling move integrates omega out and the
augmentation draw that follows completes it (the plan's lemma). Mutant (i) breaks that completion on every other
sweep, so the route runs on the shipped build only. test-39 pins the option: probit and gaussian fits draw
identically with it set, and a small logit fit under it stays within 0.4 posterior sd of the default (a mutant
dropping omega from the weights fails it, 64.0 against 1.05).

Harness `logit-reference.R`, rule fixed in its header before any run: the binary_multilevel_logit tier's data,
64 quantities (the fixed effect, three group sds and the correlation, 50 random effects, each factor's
intercepts' mean, log k, the mean expected value and the expected value at rows 1 to 5); each arm 8 chains after
1000 warmup at each of 4 seeds; PASS when all 128 |z| (means and sds, combined posterior MCSEs) are at most 4, a
false fail about 0.8 percent. Two sizes were run: 10000 kept draws a chain (seeds 1 to 4, then 5 to 8), and
20000 (seeds 9 to 12, fixed before that run). At 10000 the rule resolves about 0.06 posterior sd on log k and
0.02 to 0.04 elsewhere (bulk ESS per arm: least 8165 to 9609, median 99106 to 116689); at 20000, 0.04 on log k
(least 17901 to 18111, median 201673 to 226102). R-hat at most 1.0045 per arm, 1.0081 per seed.

- The gate, route (a) on the shipped build against route (b), passes at both sizes. At 20000: `VERDICT
  logit-reference [a ship vs b ship, 20000 kept (gate)]: PASS (0 of 128 |z| over 4; largest |z| 2.56 on the
  mean, 2.75 on the sd; largest mean shift 0.0108 posterior sd)`. At 10000, seeds 1 to 4: PASS (largest 3.25
  on a mean, 1.98 on an sd; largest shift 0.0143 sd); against route (b) at seeds 5 to 8, PASS (largest 2.77).
  Route (b) against itself across seeds 1 to 4 and 5 to 8: PASS (largest 3.35, on the random effect behind the
  gate's 3.25).
- Mutant (i), route (a) on `mut1`, fails against route (b) in all three runs: at 20000, `FAIL (2 of 128 |z| over
  4; largest |z| 4.54 on the mean, 3.92 on the sd)`, the expected value at rows 2 (4.54) and 5 (4.49); at 10000,
  seeds 1 to 4, `FAIL (1 of 128; largest 4.25)`, row 5; seeds 5 to 8, `FAIL (1 of 128; largest 5.02)`, row 2.
  The mutant lowers the expected value at those two rows, both near 0.86, by about 0.02 posterior sd (0.019 and
  0.020 at 20000; 0.020 to 0.031 at 10000, read at the run that crossed) and widens their sds. Against route (a)
  on the shipped build the same rows move the same way (seeds 1 to 4, largest 3.82, a pass; 5 to 8, 4.67, a
  fail).
- How often one run catches it. The two rows' chain means are nearly independent (correlation 0.08, the
  review's reading), and each crosses 4 alone. From the 20000 run's own shifts the expected |z| there is 4.5 on
  each, so one run at 20000 catches the mutant about 9 times in 10; from the shifts pooled over all three seed
  sets (0.022 sd each), expected |z| 5.0 to 5.2, about 98 times in 100. At 10000 the same reckoning gives 4 to 6
  times in 10. A bias this small is under what SBC resolves at N 2000; the reference route reaches it at about
  0.2 core-hour an arm at 20000.
- stan4bart's test suite on the final package code (0178341, `NOT_CRAN=true`, the x86 box): 1 of 4131 fails,
  test-31-warmup-far-start.R at init_r 10, seed 16 (a gaussian fit; max |chain mean - lmer| / se 37.3). Main's
  build (9dcb746) gives the same value, so the fail is the x86 box's draw, not this branch; it goes to the board.

Cost: about 1.1 core-hours (the five arms at 10000, 0.3; the three at 20000, 0.3; the builds and two runs of
the test suite the rest).
