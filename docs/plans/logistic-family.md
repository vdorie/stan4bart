# logistic-family

Status: PLANNED 2026-12-13; blind critique next. Board item bartc-stan4bart-route-family (dbarts board vdorie/1),
ruled dec-B925 ("(c)", 2026-12-12, with the close-out's correction C42). Not built.

agent: one opus implementer for S0 (dbarts) and S1 (stan4bart), effort high; one opus reviewer who runs mutants
on S0 and S1; a sonnet implementer and reviewer for S2 (gates) and S3 (bartCause).
rng: NEUTRAL for every fit that exists today: gaussian and probit fits, and every fit that gives no family, keep
their draws bit for bit (test-reproducibility.R and the posterior baselines unchanged). NEW for the logit fit,
which has no stream to keep. dbarts S0 is NEUTRAL: no existing path calls the shared level move on a logistic
sampler.
window: after stan4bart's level-rank (with level-move under it) lands on main, and after dbarts'
level-shift-capi lands on dbarts main; before the joint 1.0-0 release.
budget: dbarts about 40 lines of engine code and 60 of tests; stan4bart about 150 lines of R, 80 of C++, 250 of
tests and harness; bartCause about 20 lines and its tests.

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
  off for the fit. A logit fit therefore runs without the move unless S0 lands.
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
   (dbarts' level-shift proof, with S0's paragraph for the PG term).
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

So K_W K_C D preserves pi, and with K_L, K_R and K_T each preserving pi, the iteration does. This is van Dyk and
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

Published or ours: the construction is published (van Dyk and Park 2008's framework; van Dyk and Jiao 2015,
Sections 3.1 and 3.3; the identity of Polson, Scott and Windle 2013). The instance, BART's engine with WALNUTS and
a logit likelihood, is ours, and so is S0's extension of the level move (whose proof is ours and refereed). Call
C1 below: no referee round for the alternation; one referee for S0's added paragraph. The blind critique checks
the mapping above against the code.

Papers, in dbarts scratch/papers: vandyk_jiao-2015.pdf (JCGS 24, 301-327; arXiv 1309.3217; read Sections 2.3
to 3.3), polson_scott_windle-2013.pdf (read Theorem 1), vandyk_park-2008.pdf (JASA 103, 790-796, DOI
10.1198/016214508000000409; the author's copy, read for its three tools: marginalization, permutation,
trimming).

## 2. The surface

`family = NULL` (follow the response) joins `stan4bart()`'s formals after `data`, where rstanarm's `stan_glmer`
has it (call C4). Accepted, resolved by one function (`resolve_family`), all to a stats family object on the fit:

| written | fits |
| --- | --- |
| NULL (default) | `binomial("probit")` on a 0/1 response, else `gaussian()` (today's rule) |
| `binomial`, `binomial()`, `"binomial"`, `binomial("logit")`, `"logistic"` | binomial, logit link |
| `binomial("probit")`, `"probit"` | binomial, probit link |
| `gaussian`, `gaussian()`, `"gaussian"`, dbarts' `gaussian()` with sigma not fixed | gaussian, identity link |

A string is matched as dbarts and glm match one (glm's `get(family, mode = "function")` for "binomial" and
"gaussian"; "probit" and "logistic" as dbarts' tokens). Refused, each before any fit, in words like base R's:

- a family it cannot fit ("nbinom", "ordinal", "student", "multinomial", poisson(), Gamma(), quasibinomial(), ...):
  `stan4bart cannot fit family "nbinom"; use gaussian, binomial (link "logit" or "probit"), "probit" or
  "logistic"`
- another link: `stan4bart fits binomial with link "logit" or "probit", not "cloglog"`
- a gaussian with a fixed sigma: `stan4bart draws the residual standard deviation, so it cannot hold it fixed;
  use family = gaussian`
- binomial on a response that is not 0/1, a two-column cbind(successes, failures) response included:
  `family binomial needs a response of 0 and 1` (call C5)
- gaussian on a 0/1 response is fit, as glm and rstanarm fit it (a linear probability model).

`bart_args = list(family = ...)` keeps its refusal; its reason becomes "use stan4bart's own 'family' argument".
`print` and `summary` show `family: binomial [logit]` as rstanarm prints it (call C6). Weights under binomial keep
today's binary rule, 0 or 1 (call C7). The help's description says "linear, probit and logistic models".

bartCause (S3): on the stan4bart route `bartc` passes the response's family and `args.trt`'s family through as
written; stan4bart's own refusal reaches the user for a family it cannot fit. A two-level "ordinal" (the
response's or `args.trt`'s) is translated to `binomial("probit")` before stan4bart sees it (call C8: dbarts fits
two-level ordinal as exactly its probit model). The "not an argument of stan4bart" warning for `family` goes,
since `family` becomes a stan4bart formal; test-43-family-outcome-only.R's pin of it is replaced by pins of the
fit's family. The weights message in `bartc` that says "fit by probit BART" names the binary fit instead.

## 3. The probit assumptions to change

Each site by symbol; "link" means the fit's `family$link`.

1. `stan4bart()` in R/stan4bart.R: the family choice; becomes `resolve_family(family, y)`.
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
10. `print.stan4bartFit`, `print.summary.stan4bartFit`: the link (call C6).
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
bounded by the weights. No tuning change is planned. The check (S2): the stuck-chain census and the far start,
below; a failure there reopens tuning for logit alone, with probit's settings kept.

## 4. Gates

### Tests (S1, tinytest)

- test-17-gradient.R: the logit block against central finite differences at random positions, every block shape
  the file covers, with and without 0/1 weights, and at |eta| up to 40 (the overflow-safe forms).
- A new test-39-logit-family.R: each spelling in the table resolves to its family and link; each refusal by its
  message; `print` shows the link; the BART sampler's family is "logistic" (read off the fit's sampler model);
  `extract(type = "ev")`, `fitted` and `predict` equal plogis of the linear predictor's draws; the stored
  in-sample RMSE equals the one recomputed in R with plogis; the start's coefficients equal glm's logit
  coefficients on the start's rows (as test-25-initial_fit.R pins probit's); a row of weight 0 leaves the log
  density and its gradient unchanged whatever its y (through the logdensity entry); a logit fit on data whose
  forest has no signal gives coefficient posterior means within 3 posterior sds of glmer's logit estimates (a
  coarse pin on the target); a fit with group intercepts under logit takes the level move where dbarts' version
  supports it (its first sampling draw differs from the option-off fit's at the same seed) and runs without it
  otherwise.
- test-reproducibility.R: unchanged for every existing fit (the gate that probit and gaussian draws are bitwise);
  one logit fit added, its values recorded on the reference build by replaying the whole file.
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
  kept; stan4bart 4 chains of 10000 kept at 4 seeds. Pass rule, the house's equivalence band (walnuts-warmup's
  rng section, compare-posterior.R): every summary's mean within 4 sqrt(mcse_1^2 + mcse_2^2), every posterior sd
  ratio in [0.8, 1.25]; summaries: each beta, each group sd, the intercepts' means, lp__ excluded (constants
  differ). Exercises the new likelihood and gradient under WALNUTS, not the alternation.
- The joint, by simulation-based calibration (Talts et al. 2018, Theorem 1 and Algorithm 1; Modrak et al. 2023
  for the data log-likelihood as a test quantity). Generator: x and groups fixed; k fixed at 2 (bart_args
  `k = 2`) so no hyperprior enters; f at the training rows from `dbarts::samplePriorPredictive` on the spec
  stan4bart builds (family "logistic", n.trees 20), checked first against the spec's leaf scale (the sd of f
  over prior draws); beta, the group sd and the intercepts from stan4bart's prior; y ~ Bernoulli(plogis(f +
  eta)). Fit: one chain, warmup 500, 1000 kept, thinned to L = 99 draws (ranks in 0..99), n 100, 10 groups, one
  fixed covariate. Test quantities: beta, the log group sd, two intercepts, the
  intercepts' mean, f at two rows, the mean of f, and the Bernoulli log-likelihood of y. N = 1000 replicates per
  arm; arms logit and probit (probit is the harness's control: it is the established sampler, so a probit
  failure is a harness defect). Pass rule: per quantity a chi-square test of the ranks in 20 bins, every p above
  0.001 / 18 (Bonferroni over 9 quantities and 2 arms at family-wise 0.1 percent), and the histograms with Talts'
  99 percent binomial bands kept in the record. Power, stated with the result: before the run the builder
  simulates ranks under a posterior shifted by a fraction of its sd, and under one scaled by a factor, and
  reports the smallest shift and scale the rule detects at N = 1000 nine times in ten.
- A long reference run for later builds: a binary_multilevel_logit tier added to record-posterior-baselines.R
  and compare-posterior.R, recorded at the tier's reference seeds as the probit tier is, a MANIFEST row. It is a
  drift gate for later changes, not a correctness check; the two above are.

### Mixing, start and time (S2)

- Stuck chains: the binary_multilevel tier under logit, 32 chains at each of 4 seeds, defaults; a chain is stuck
  when its sampling-phase step size is under a tenth of the median chain's or its lp__ bulk ESS is under 10.
  Pass: 0 of 128 (the one-sided 95 percent upper bound on the rate is then 3 / 128, 2.3 percent, against the 15
  percent the probe gave). Probit run beside it on the same build as the control. The thresholds are the
  project's own.
- Far start: test-31-warmup-far-start.R's design (init_r 30, n 200) at 20 fits per link; pass: logit's count
  of fits ending more than 4 standard errors off is at most probit's on the same build plus 2 (walnuts.md
  recorded 4 of 20 for probit; the margin of 2 is the project's own).
- The level bar: bench-level.R gains a "binary-logit" cell (the binary cell's design, plogis in place of pnorm),
  100 fits on, 100 off, against re-scale-mixing's bar (intercepts' mean, split R-hat over 1.01 in at most 5 of
  100 fits) and its decision rule. The on arm needs S0. This is the dec-B925 flip condition: logit within the
  bar, as probit is. Also reported per summary: the median over the fits of bulk ESS per kept draw, logit against
  probit (call C9 sets when a gap goes to the maintainer).
- Time: bench-perf.R's binary_multilevel fit under logit against probit on the x86 timing box, quiet, per
  iteration wall and ESS per second of the intercepts' mean and lp__. Reported, not gated; a per-iteration ratio
  over 2 goes to the maintainer with the profile (the PG draws against the truncated normals, and the logit block
  against the Gaussian one).

## 5. Slices

Tiers from dbarts docs/plans/README.md, "Process by risk".

- S0, dbarts, engine tier (changes draws for a hook that calls the move on a logistic sampler; none exists).
  `drawSharedLevelShift` accepts a logistic response (`LogisticResponse`, binary or binomial counts), one mean
  forest of constant or monotone leaves, as for probit; the header's support sentence and level-shift-capi's C10
  say so. Proof: a paragraph added to the level-shift proof (dbarts scratch/level-proof/proof.md, revision 3) for
  the PG term, which reads eta_i only, and for the held omega, whose conditional reads eta_i only; one referee.
  Gates: tests/cpp: the move on a logistic sampler with weights and a mask, f + offset unchanged on every row,
  the working response equal to kappa / omega - offset at the held omega after the move, the log-likelihood at
  f + o unchanged, an empty leaf at 0; the status table's "logistic answers -1" row becomes a move; test-capi.R's
  compiled consumer adds a logistic sampler; sanitizers on tests/cpp; the full suite; snapshots. Mutants: the
  move skips the working-response rebuild (stale y_w by S on every row); the move answers unsupported for
  logistic again (stan4bart's on/off test and the level bar's ran-check catch it); the move rebuilds with
  probit's transform. Requires level-shift-capi merged on dbarts main.
- S1, stan4bart, engine tier: sections 2 and 3, sites 1 to 11, and the S1 tests. Gates: the full tinytest suite
  (`NOT_CRAN=true`, at_home), test-reproducibility.R on dbarts' reference build, every draw of one probit
  and one gaussian binary_multilevel and continuous_nc2 fit `identical()` to the pre-change build's at the same
  seed (bitwise, so compare-posterior.R need not run), the logit FD gradient,
  stan4bart's lint workflow as CI runs it, R CMD check in CI. Mutants for the reviewer: g_eta's sign flipped
  (test-17); weights dropped from the logit block (test-17's weighted case, test-39's weight-0 row); the latents
  channel requested and handed to the parametric response under logit (test-39's no-signal pin; the SBC run);
  `Rf_pnorm5` kept in `inSampleRmse` under logit (test-39's RMSE pin); `pnorm` kept in `predict` (test-39); the
  start fit with probit under logit (test-39's start pin); `bart_family` "probit" under logit (test-39's family
  read); the gaussian branch's arithmetic reordered (test-reproducibility).
- S2, stan4bart, gate-only slice (the R-surface tier's review): the rstanarm comparison script, the SBC harness
  (benchmarks/R/sbc-binary.R, both links), the logit tier in the baselines (a recorded file and MANIFEST row),
  bench-level.R's logit cell, the stuck-chain census and far-start runs, the timing row; results recorded in this
  plan's Landing section. Mutants that prove the SBC harness discriminates, each built in the builder's own
  library and each required to fail it: dbarts' `drawAugmentation` skipped on every other sweep (the trees then
  read omega drawn before the WALNUTS step moved eta: the decisive failure of section 1); the hook handing the
  parametric part the fit of the draw before last (conditioning on a stale forest); the BART half run as probit
  under a logit parametric step. A mutant that only scales the gradient is not one: the leapfrog stays
  reversible and volume preserving, so the sampler stays exact.
- S3, bartCause, R-surface tier: the pass-through and the "ordinal" translation for the response and
  `args.trt`, the warning's removal, test-43 rewritten to pin each family's fit on both routes (group.by and
  parametric) and a refused family's stan4bart error (`gaussian(sigma = fixed(1))` included, which must reach
  stan4bart's fixed-sigma refusal and not an R error about an unused argument), the weights message,
  DESCRIPTION's stan4bart floor, NEWS.
  Gates: the bartCause test files touched, then its full suite in CI. Lands after S1 merges into stan4bart main.

Order: S0 and S1 build in parallel (S1's tests take the move off where dbarts answers UNSUPPORTED); S2 after S1;
the level bar's on arm after S0. stan4bart's feature merges once, after S2's records; bartCause after that.

## Left out

- A binomial count response (cbind(successes, failures)) and count weights under logit, which dbarts' logistic
  model supports: a later item if wanted (calls C5, C7).
- Other links (cloglog, cauchit) and families (poisson, negative binomial, Student-t residuals, ordinal).
- Switching probit to the marginal construction (its draws would move; no evidence it is needed).
- An omega-conditioned reference sampler (alternative (b)) built as a test-only route (call C10).
- mvbart, which fits gaussian outcomes only.

## Cost

Agent hours: S0 3 (build 2, review 1) plus 1 for the referee; S1 7 (build 5, review 1.5, fix round 0.5); S2 4
(build and runs 3, review 1); S3 1.5; the blind critique of this plan 0.5. About 17 agent hours.
Core-hours: SBC 2 arms x 1000 fits at about 2 s, about 1.2; the rstanarm comparison about 0.5; the level bar's
logit cell 200 fits of 4 chains at about 5 s wall, about 1.1; the stuck-chain census and far start about 0.3;
baselines at the reference seeds about 0.5; suites and snapshots on three repositories about 1; timing on the
x86 box about 0.3. About 5 core-hours, none of it before S1 is built.

## Calls

- C1. The alternation is a published construction (van Dyk and Jiao 2015, Sections 3.1 and 3.3), so no
  two-referee proof round; the blind critique checks the mapping. S0's extension of the refereed level-move
  proof gets one referee. Alternative: the full two-referee round for the alternation too (about 2 agent hours).
- C2. The marginal (Bernoulli-logit) parametric step, alternative (a) above. Alternatives (b) and (c).
- C3. S0 widens dbarts' level move to logistic. Alternative: ship logit without the move, the bar's off arm
  deciding (the probit cell passed off at 3 of 100); the move then differs by link, which the help would say.
- C4 (maintainer). `family` sits after `data`, as in `stan_glmer(formula, data, family, ...)`; a call that gave
  `subset` third by position would then pass it as the family and be refused. Alternative: last among the
  formals, which moves no position. (No family keeps probit for a 0/1 response, as dec-B925 rules; `binomial`
  gives logit, as glm does: not calls.)
- C5 (maintainer). A cbind response, or any response not 0/1, is refused under binomial. Alternative: fit
  binomial counts under logit through dbarts' trials, with a parametric binomial likelihood (about 40 more lines
  and tests); probit would still refuse them.
- C6 (maintainer). print shows `family: binomial [logit]` (rstanarm's form), so a probit fit's print changes
  from "binomial" to "binomial [probit]". Alternative: print the link only for logit.
- C7. Binomial weights stay 0 or 1 under both links. Alternative: whole-number counts under logit, which dbarts
  takes.
- C8. A two-level "ordinal" becomes `binomial("probit")`, the model dbarts fits for it. Alternative:
  `binomial()` (logit), which reads "the binomial family" in the ruling literally but changes the model.
- C9. "Mixes about as well" (the flip condition) is read as: the level bar passes in the logit cell, and the
  median bulk ESS per draw under logit is at least 0.75 of probit's for every reported summary; a summary under
  that goes to the maintainer with the numbers. 0.75 is the project's own figure, not a published one.
  Alternative: the bar alone.
- C10. No omega-conditioned reference sampler; the rstanarm check and SBC cover the two halves and the joint.
  Alternative: build (b) as a test-only route and compare long runs (about 3 agent hours, 0.5 core-hour).
- C11. A factor response under binomial is refused with the 0/1 message rather than coded as glm codes it
  (bartCause codes its own before calling). Alternative: code a two-level factor as glm does.

## Verification

- S1: `R CMD INSTALL --preclean .` against a dbarts library of known mode; `NOT_CRAN=true
  tinytest::test_package("stan4bart", at_home = TRUE)` all pass; test-reproducibility.R passes unchanged except
  the added logit fit; the two `identical()` draw checks TRUE.
- S2: each script's verdict line and its recorded file, named in Landing with the sha and the library.
- S0: `cd tests/cpp && make && ./test_bartcore` with the new cases; the full dbarts suite; snapshots; sanitizer
  build of tests/cpp.
- S3: bartCause's touched test files pass against the stan4bart built from S1.
