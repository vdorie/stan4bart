# stan4bart-mvbart-shape: mvbart ships in 0.0-14 with a settled shape

Status: plan, revised 2026-12-03 after a blind critique (dbarts scratch/s4b-mvbart/critique.md). Ruled: dbarts
dec-B863 (ship once the shape is settled), dec-B865 (Huang-Wand prior, nu 2, scales at sigest with quantile
0.9, with a study), dec-B897 (after the study: that default kept, the calibrated inverse-Wishart an option the
help recommends; built as `prior = inv_wishart()` beside the default `half_t()` (dec-B899: constructors read inside
the argument, a plain list refused), the update then taking the covariance's
state, `mvbart_draw_covariance(E, state, prior)`, with `mvbart_covariance_start`), dec-B866 (the name stays mvbart; the help names suBART; a later shared-tree model would be an
argument), dec-B867 (rows with a missing predictor kept), dec-B869 (the study at 200 replicates per cell). Design note:
docs/design/mvbart.md.

agent: one opus implementer in this worktree (branch mvbart-shape), library under dbarts
scratch/libs/s4b-mvbart-*; one opus reviewer who runs the mutants under [Verification](#verification). The study
harness is its own gate-only slice with one sonnet review.
rng: POSTERIOR-CHANGING for mvbart (the prior); NEUTRAL, bit for bit, for stan4bart() fits.
window: none; mvbart is in no release. One shipped change: stan4bart() refuses by name the bart_args entries it sets itself or that could not apply, which it used to drop in silence (NEWS, breaking changes).
budget: about 260 lines of package R, 120 of help, 200 of tests ([Size](#size)); the study harness about 350
lines.

## Goal

mvbart ships in stan4bart 0.0-14 with Huang and Wand's prior on the residual covariance, calibrated as BART
calibrates sigma; `seed = NULL` meaning no seed; rows with a missing predictor kept, as in bart(); and
`predict`, `fitted`, `extract` and `residuals` methods that read like stan4bart's own and base R's `mlm`. Its
help and NEWS describe what ships. It merges once, after the maintainer has read the study's report.

## Context

- Code (stan4bart main c1198b5): `mvbart`, `.riwishart` in R/mvbart.R; `mvbart_mixing` in R/mixing.R; tests
  inst/tinytest/test-16-mvbart.R; help man/mvbart.Rd. Methods to mirror: `extract.stan4bartFit`,
  `fitted.stan4bartFit`, `predict.stan4bartFit`, `residuals.stan4bartFit`, `pad_kept_rows`,
  `combine_chains_f` in R/generics.R, documented in man/generics.Rd. dbarts patterns to reuse:
  `runWithBurnIn` in dbarts R/bart.R (keepTrees turned on at the first sampling sweep); `predict.bart`'s
  `na.action`.
- Design: docs/design/mvbart.md (model, sampler, prior with its conditionals and calibration, rows, trees,
  methods); dbarts docs/design/correlated-outcomes.md, section (B).
- Rulings that stand besides the four above: dbarts dec-B137 and dec-A83 (seed: NULL is no seed; `set.seed(s)`
  before an unseeded fit reproduces it), dec-B108 (dbarts keeps rows with a missing predictor), dec-A119
  (dbarts's extract of trees always has a chain column), dec-B797 and dec-A447 (mvbart's summary prints its
  R-hats as values), dec-B559 (a study of a default prior is a short refereed report), dec-B591 (no proof note:
  nothing is our own). Owed elsewhere: stan4bart's own na.action (board item stan4bart-na-keep-predictors).
- Probes: the plan's, dbarts scratch/s4b-mvbart/probes/p1 to p8, and the critique's,
  scratch/s4b-mvbart/probes-critique/c1 to c5, all on scratch/libs/b3-bartcause (dbarts 1.0.0, mode "shipped";
  stan4bart 0.0.14 from main).

## What runs today

- `mvbart(..., seed = NULL)` and `stan4bart(..., seed = NULL)` stop: "argument is of length zero" (p1).
- With 5 of 80 rows missing a predictor, bart() fits 80 rows, stan4bart() and mvbart 75 (p2). mvbart builds its
  frame from `match.call()`, which omits a defaulted `na.action`, so a new default formal alone would not reach
  `model.frame` (critique finding 5).
- `na.keepPredictors` on a two-column response keeps rows missing a predictor and drops rows missing an outcome,
  recorded as "exclude" (p8).
- A sampler called `run(0, 1)` five times under `keepTrees = TRUE, n.samples = 5` holds five kept draws (p3);
  `run(1, 0)` returns NULL, so a burn-in sweep run that way leaves no fit to form residuals from (c1).
- bart() and a sampler's `predict` refuse a test row missing a value in a column that had none in training,
  naming the column (c3).
- `dbartsSpec(data = dbartsData(...))$data@sigma` is dbarts's sigest, bart()'s with missing predictors too; at
  p >= n it is `sd(y)`, silently (critique finding 11). A fixed-sigma sampler's `data@sigma` is its fixed value.
- No `predict`, `fitted`, `extract` or `residuals` method exists for an mvbartFit.

## The surface

```
mvbart(formula, data = NULL, subset, na.action = dbarts::na.keepPredictors, test = NULL,
       n.samples = 1000L, n.burn = 1000L, n.chains = 4L, n.trees = 75L,
       prior = NULL, sigest = NULL, seed = NULL, verbose = FALSE, bart_args = list())
```

- seed: `NULL` (the default) runs from R's generator, so `set.seed(s)` before the call reproduces the fit; one
  integer seeds each chain and equation as today and restores the caller's generator after. `NA`, a non-integer,
  a vector of length other than 1 are refused, naming NULL or one integer (call 1).
- Rows (dec-B867): `mfCall$na.action <- na.action` is set explicitly, so the default reaches `model.frame`. A row
  missing a predictor is kept; a row missing any outcome is dropped, recorded as "exclude"; `na.omit` and
  `na.exclude` are taken. `test` is framed with the fit's terms, factor levels and `na.action`.
- prior (dec-B865, dec-B899): `prior = half_t(df = 2, quant = 0.9)` or `inv_wishart(df = 3, quant = 0.9)`, read inside
  the argument; NULL is `half_t()` and a plain list is refused; `df` must be positive. `sigest = NULL` takes dbarts's rule per outcome
  (above), computed once before the chains; or a positive vector of length q. `fit$prior` records `dist`, `df`, `quant`,
  `sigest`, `sigest.fallback` (per outcome) and the scales `A = sigest / qt((1 + quant) / 2, df)`.
- Trees: `bart_args = list(keepTrees = TRUE)` keeps every sampling draw's forest. Every sweep stays `run(0, 1)`;
  the shared control carries `keepTrees = FALSE` through burn-in and `setControl` turns it on, sized to
  `n.samples`, at the first sampling sweep (bart()'s pattern). Burn-in may skip the test predictions, as
  bart() does. Only under kept trees does the fit hold `fit$samplers` (q x n.chains, states stored); otherwise
  it holds none (call 9).
- `predict(object, newdata, type = c("ev", "ppd"), combine_chains = TRUE, na.action = dbarts::na.keepPredictors,
  ...)`: needs kept trees, else an error naming `bart_args = list(keepTrees = TRUE)`. `newdata` is framed with
  the fit's terms, response deleted, and factor levels, under `na.action` with dbarts's rule (above). Returns
  observations x outcomes x draws (draws = n.samples x n.chains, chains stacked as `combine_chains_f` stacks
  them), or observations x outcomes x n.samples x n.chains; outcome names on dimension 2. "ev" is each draw's
  f_k(x); "ppd" adds one joint N_q(0, Sigma) draw per posterior draw and row.
- `fitted(object, type = c("ev", "ppd", "sigma", "Sigma", "cor", "varcount"), sample = c("train", "test"), ...)`:
  the posterior mean of the matching extract, averaged last: an observations x outcomes matrix with outcome column
  names for "ev" and "ppd", a named vector for "sigma", q x q for "Sigma" and "cor" ("cor" the mean of each draw's
  correlation matrix), predictors x outcomes for "varcount". Padded with NA wherever the row record is "exclude",
  the default included, so a fit to 80 rows with one row missing y2 returns 80 rows, that one NA in both columns.
- `extract(object, type = c("ev", "ppd", "sigma", "Sigma", "cor", "varcount", "trees"), sample = c("train",
  "test"), combine_chains = TRUE, ...)`: "ev", "ppd" as predict; "sigma" outcomes x draws; "Sigma" and "cor"
  q x q x draws; "varcount" predictors x outcomes x draws; each with a trailing chain dimension under
  `combine_chains = FALSE`. "trees" needs kept trees and returns one data frame whose first columns are
  `outcome` and `chain`, the chain column always present as in dbarts (dec-A119; call 12), then dbarts's
  `getTrees` columns.
- `residuals(object, ...)`: the response less `fitted(object, "ev")`, observations x outcomes, padded as fitted.
- The list fields (`Sigma`, `train`, `test`, `mMax`, `y`, `mixing`, `prior`, ...) stay; the methods read them,
  plus `varcount`, stored per sweep.
- Help: man/mvbart.Rd rewritten. Its first paragraph names the model suBART (Esser et al.) and says the outcomes
  do not share trees (dec-B866). The prior in plain words with Esser et al., Huang and Wand and Alvarez et al.
  cited; the sigest fallback; seed; rows; keepTrees for predict; `samplers` in the value list. The "residual
  correlation bias" caveat is rewritten from the study's report. A new man/mvbart-methods.Rd for the four methods,
  laid out as man/generics.Rd.
- NEWS (NEWS.md, inst/NEWS.Rd): one New features item describing mvbart as it ships, methods included. The items
  recording mvbart's pre-release history lose their mvbart clauses (the bart_args refusal items, the unnamed-entry
  item, the family "no observable change" item).

## Constraints

- No dbarts change; no compiled code changes. stan4bart() draws stay bit for bit.
- No switch for another prior enters the package; the study's other arms live in its harness (below).
- Out of scope: weights, offsets, imputing missing outcomes, outcome-specific predictors or tree counts, random
  effects, threads, stan4bart's own na.action, the count-argument names (call 10).
- Tests stay in-process: a reload is `unserialize(serialize(fit, NULL))`, whose samplers have no live engine.
  Heavier statistical checks go under `at_home()`.

## Steps

Order (critique finding 14): the prior and its exact gate first, so the study harness can be built against it;
then the surface; the study runs only after the maintainer approves its design; one merge after his reading.

1. Prior: factor the Sigma-and-a update into an internal `mvbart_draw_covariance(E, a, prior)`, used by the
   sweep; sigest and A computed once before the chains, with the fallback record. Verify: tests 5 and 6.
2. Seed: NULL default and the NA refusal in mvbart; `stan4bart(seed = NULL)` runs unseeded (call 2). Verify:
   test 1; four fixed-seed stan4bart() fits identical before and after.
3. Rows: the explicit `na.action`, the test frame, the padding. Verify: test 2.
4. Trees and samplers: bart()'s burn-in pattern, samplers kept under keepTrees only, `storeState()`; varcount
   stored. Verify: tests 3, 4.
5. Methods and NAMESPACE. Verify: tests 3, 4, 7, 8.
6. Help and NEWS. Verify: CI check-standard's codoc; the NEWS.Rd parse gate.
7. Study harness (separate gate-only slice; [Study](#study)). Verify: its loop under the (b) arm reproduces the
   shipped mvbart bit for bit on three seeds and two cells.
8. Study, once the design is approved; report to the maintainer; help caveat from it; merge.

## Verification

Tests in inst/tinytest/test-16-mvbart.R (always run unless marked):

1. `seed = NULL` runs; `set.seed(s)` before two NULL fits gives identical fits; a number reproduces bitwise and
   two numbers differ; `seed = NA`, `"a"`, `c(1, 2)` are errors naming NULL.
2. Default rows: 80 rows with 5 missing a predictor fit 80; `na.omit` fits 75; with one row missing y2 the
   default fit has 79 rows and `fitted` and `residuals` return 80 with that row NA in both columns; `na.exclude`
   pads the same way.
3. With kept trees: `predict(fit, training rows, "ev")` equals `extract(fit, "ev")` to 1e-10 per draw (burn-in
   not stored); `predict(fit, test)` equals `fit$test`; after `unserialize(serialize(fit, NULL))` predict
   returns the same; without kept trees `fit$samplers` is NULL and predict errors naming bart_args.
4. Shapes and dimnames of every extract type, both `combine_chains`; `fitted` equals the mean of extract;
   `fitted(type = "cor")` equals the mean of per-draw correlations and, on a planted two-draw fit, differs from
   `cov2cor` of the mean Sigma; "trees" has `outcome` and `chain` columns at one chain.
5. Exact gate of the prior, always run (about a second): `mvbart_draw_covariance` iterated with no rows, 20000
   draws, thinned by 10: each P(sd_k < sigest_k) within 4 Monte Carlo standard errors of 0.9 (standard error from
   the thinned draws' effective size), and each correlation uniform by a KS test at p > 0.001, at q = 2 and q = 3.
   Plus `fit$prior$A` against the closed form, and the fallback flagged at p >= n.
6. At home: the oracle (a linear-SUR Gibbs sampler under the same prior, given the linear truth) at test-16's
   scales and at residual sd scale 0.05, where holding a at 1 moves rho from 0.56 to 0.13 (c5).
7. ppd: one draw's `ppd - ev` over 4000 replicated rows, on a fit planted with Sigma at correlation 0.7, has each
   sample covariance entry within 4 standard errors (sigma_j sigma_k sqrt((1 + rho^2) / 4000)) of that draw's.
8. Rows on predict: a test or new row missing a value in a column that had missing values in training is
   predicted; one missing in a column that had none is refused naming the column; under `na.action = na.omit`
   that row is dropped.

Mutants the reviewer runs (each fails a test above; `touch` after reverting): M1 ppd noise independent per
outcome (7); M2 keepTrees on from the first burn-in sweep (3); M3 a held at 1 (5, and 6 at home); M4
`setSigma(v)` for `setSigma(sqrt(v))` (6); M5 `fitted(type = "cor")` as `cov2cor` of the mean (4); M6 the
default formal changed but `mfCall$na.action` not set (2); M7 `storeState()` removed (3); M8 padding only under
`na.exclude` (2).

Gates: `R CMD INSTALL --preclean -l <lib> .`; `NOT_CRAN=true` full suite at home in one process against `<lib>`;
`tools:::.build_news_db_from_package_NEWS_Rd("inst/NEWS.Rd")` non-NULL with its entry count; CI check-standard,
gates and sanitizers on the branch tip. compare-posterior and recompute-exactness do not reach mvbart; step 2's
bitwise fixed-seed check stands for stan4bart().

## Study

The ruling (dec-B865) took the prior with a study; the maintainer designs studies with the agents before any
effort is spent (memory docs-vd-reads), so this design goes to him first, as the message draft in dbarts
scratch/s4b-mvbart/study-design-message.md; he took it at 200 replicates per cell (dec-B869). The report form
is dec-B559's: at most 5 pages, rendered PDF, two referees on a neutral brief, contents taken from the published
studies it follows. The report reaches him whatever it shows; a recommendation in it is a recommendation, never
an automatic flip.

Arms (four): (b) the shipped mvbart; (a) the inverse-Wishart as built; (c) the inverse-Wishart with each variance
given bart()'s prior, chisq(3, 0.9) at sigest; separate bart() fits per outcome. (a) and (c)
run through a harness copy of mvbart's loop that is first shown to reproduce the shipped mvbart under (b) bit for
bit, so no other prior enters the package. Every arm, bart()'s too, runs mvbart's defaults (4 chains, 1000
burn-in, 1000 kept, 75 trees), what users run, so the arms differ only in the model.

Designs (22 cells):

- Esser et al.'s Friedman #1 (their section 5.1 and Table 2 covariances): 2 and 3 outcomes, n_train = n_test in
  250, 500, 1000. 6 cells.
- Esser et al.'s cost-effectiveness design (their section 6.1): their outcome, effect and propensity functions,
  with targeted selection, on a public covariate set, since their trauma-care data are not public: the IHDP
  covariates (Hill 2011; the file stan4bart's ihdp/ scripts read), each of their covariates mapped to one of the
  same kind (continuous to continuous, binary to binary, their three-level education to the mother's
  education coded 1 to 3, momed3), named in the report as this project's adaptation. n = 140 (theirs) at error correlation
  -0.25, 0 and -0.5 (their main value and their Appendix A's), and the 747 rows the ihdp/ scripts use at -0.25. 4 cells. Every arm,
  as their ps-suBART, adds the posterior-mean propensity score from a probit bart() fit as a predictor.
- The project's own probe of where the priors part (named as such): Esser et al.'s two Friedman #1 functions
  scaled so the predictors explain 50, 90 or 99 percent of each outcome, at n = 140 and 1000, correlation 0 and
  0.7. 12 cells.

Readings, each arm against nominal with its Monte Carlo standard error, and no bar:

- each sd and each correlation: bias, RMSE, coverage and mean width of 50 and 95 percent intervals (Esser et al.,
  Table 3, read at 50 percent; Alvarez et al., posterior mean against truth by true sd and n);
- each outcome's mean over test points: RMSE, bias, coverage and width of 50 and 95 percent intervals; for y,
  CRPS and 50 percent prediction-interval coverage (Esser et al., Figures 2 and 3);
- the cost-effectiveness design: each treatment effect (the sample average effect, their equation 1) and the
  incremental net benefit at their lambda of 20k and 50k, by bias, SD, RMSE, coverage and width of 50 and 95
  percent intervals (their Tables 5 to 7);
- split R-hat of each sd and correlation, read as a mixing check.

Size: 200 replicates per cell (dec-B869). By Morris, White and Crowther (2019, section 5.3, equation 1; read), a
coverage near 95 percent then has a Monte Carlo standard error of 1.5 points, and near 50 percent 3.5 points, the
worst case. Esser et al. ran 100 (section 5) and 1000 (section 6.1). Replicates are paired across arms (one data
set, four fits), as Morris et al. section 5.4 advises for comparisons. A pilot of 10 replicates per cell measures
time first.

Cost: the critique's laptop timing (c4) is 1.1 to 1.5 ms per sweep per chain at q = 2 and 75 trees, so a
default mvbart fit (8000 sweeps) takes about 9 to 12 seconds, 1.5 times that at q = 3; with bart()'s arm about
36 seconds per replicate and cell. 22 cells x 200 replicates is about 45 CPU-hours, about 11 hours on
dbarts-x86's 4 cores (x86 speed unmeasured; the pilot measures it). The harness's laptop smoke run, one
replicate of three q = 2 cells at n 140 and 250, took 18 to 26 seconds per replicate and cell. Never on the shared laptop. Harness about 350
lines in benchmarks/R/mvbart-prior-study.R, a gate-only slice.

## Size

- Package R: about 260 lines (seed 10, rows 15, prior 35, burn-in and samplers 20, varcount 5, extract 70, fitted
  25, predict 55, residuals 8, trees 20).
- Help about 120 Rd lines; tests about 200; NEWS about 20; this plan and docs/design/mvbart.md.
- Study: harness about 350 lines; about 45 CPU-hours on dbarts-x86; a report of at most 5 pages; two referees.
- Process: the draw-changing tier (this plan's critique, done; an implementer; one opus review with the mutants);
  the harness on the gate-only tier.

## Calls made in planning

Agent calls for the close-out batch, each with its alternative.

1. `seed = NA` is refused, naming NULL or one integer, as dbarts refuses NA where NA never shipped (dec-B137;
   mvbart never shipped). Alternative: NA read silently as no seed, matching stan4bart()'s documented default.
2. `stan4bart(seed = NULL)`, which stops today, runs unseeded in the same slice; its usage default stays
   `NA_integer_`. Alternative: a separate board item, or moving stan4bart's default to NULL (a usage change of a
   shipped function, for the maintainer).
3. predict on new data needs `bart_args = list(keepTrees = TRUE)`, as in bart() and stan4bart(). Alternative:
   always keep trees.
4. Observations x outcomes x draws (x chains), outcome names on dimension 2; `fitted` an observations x outcomes
   matrix as for an `mlm`. Alternative: draws first, as dbarts's `extract.bart`.
5. "ppd" is a joint draw from N_q(0, Sigma) per posterior draw. Alternative: independent noise per outcome, not
   this model's predictive distribution.
6. extract and fitted take "sigma", "Sigma", "cor", "varcount" (extract also "trees"); "cor" so a correlation's
   mean is averaged last. Alternative: no "cor".
7. `residuals` is added, as stan4bart and `mlm` have it. Alternative: only the three methods ruled.
8. Burn-in follows bart()'s pattern: every sweep `run(0, 1)`, keepTrees switched on at the first sampling sweep,
   so burn-in draws do not move. Alternative: `run(1, 0)` then `getFitsWithoutOffset()` (equal to 5.6e-17, c1).
9. Samplers are kept, states stored, only under kept trees. Alternative: always keep them (q x n.chains copies of
   the data, serving nothing without trees).
10. n.samples, n.burn, n.chains, n.trees keep bart()'s names (memory count-arguments-n-prefix). Alternative:
    stan4bart()'s iter, warmup, chains.
11. `predict` takes `na.action = dbarts::na.keepPredictors`, as `predict.bart` does. Alternative: none, as
    `predict.stan4bartFit` has none.
12. extract(type = "trees") always carries a chain column, as dbarts does (dec-A119). Alternative: stan4bart's
    rule, a chain column only for several chains.
13. sigest's fallback at no residual degrees of freedom is dbarts's (the outcome's sd), recorded per outcome and
    stated in the help. Alternative: Esser et al.'s LASSO estimate.
14. Pre-release mvbart items are pruned from NEWS (memory news-scope-main). Alternative: keep them.
15. The study's cost-effectiveness design is placed on the IHDP covariates. Alternative: drop it, or simulate
    covariates to Esser et al.'s Table 1 margins. The design message puts this to the maintainer.

## Critique findings and how they are taken

Findings 1 to 11, 13 and 14 are taken as the critique states them, with two changes. Finding 8 is settled as
call 1 by the coordinator's call (refuse NA), not brought to the maintainer. Finding 14's order holds except that
the study starts only after the maintainer approves its design, not while the surface is built. Finding 12 is
call 12 (always a chain column). Two choices that were open in the first draft are now ruled and settled:
Esser et al.'s df 2 against their package's 3, and `sigest` as a top-level argument (dec-B865).
