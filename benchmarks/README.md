# C0 baselines (docs/plans/walnuts.md)

Nothing here ships with the package (add to .Rbuildignore before C5 if not
already covered). Everything runs against the *installed* stan4bart; install
first with `R CMD INSTALL .`.

## PREREQUISITE: the bart_util.hpp structSize fix

At C0 recording time the tree as of 967a1c6 was found BROKEN against
dbarts 1.0.0: `IterableBartResults::current` (a `dbarts_results`) never set
`structSize`, so `dbarts_sampler_run` skipped every output field
(`DBARTS_RESULTS_HAS` false for all of them), the train-fit buffers stayed
zero, and init.cpp fed Stan `stanOffset = 0 - parametricMean`. The Gibbs
coupling then decoheres: beta random-walks hundreds of prior sds out
(observed z_beta ~ 200 on a y = 2x + noise fixture), the stored "BART" fits
are exactly `-X*beta`, `predict`-vs-`extract` tests fail (test-02, test-06),
and chains progressively lock into permanently-divergent zero-acceptance
states. Zero-initializing alone makes the skip deterministic but does NOT
restore output - the constructor must also set
`current.structSize = sizeof(dbarts_results);`. Both land in the commit
these baselines are named after; on the fixed build the full testthat suite
is green (including the NOT_CRAN accuracy tests) and every chain in every
tier mixes cleanly at the default parametric arguments.

## R/record-posterior-baselines.R - the C0(b) distributional oracle

Records fixef/ranef/sigma/Sigma posterior means, sds, and MCSEs from the
Stan-era sampler on five reference datasets spanning the WALNUTS gradient's
tiers: continuous nc=1, nc=2, nc>=3 (the decov "onion"), weighted
continuous, and binary two-block multilevel. Data regenerate
deterministically from fixed seeds (see `TIERS`); no external data files.
MCSEs are hand-rolled (no coda dependency): the max of pooled batch means
(b = n^(2/3)) and the between-chain estimator - the latter is essential
here because the slow BART-vs-parametric tradeoff carries autocorrelation
far past any within-chain batch (observed 3-8x the sqrt(n)-batch estimate
on ranef summaries).

    STAN4BART_BENCH_CORES=2 Rscript benchmarks/R/record-posterior-baselines.R \
      record benchmarks/baselines/posterior-baselines-<commit>.rds

Each tier is fit at every sampler seed of `REF_SEEDS` (192 seeds, disjoint
from the gate's test seeds; the kept continuous_nc1 has the first 96), and
its reference is taken over them: per summary, the median over seeds of
each seed's posterior mean (the center), 1.4826 times its MAD over seeds
(the spread, one run's sd under normality), and the median over seeds of each seed's posterior sd; the
mean, sd over seeds and per-seed summaries are stored too. Medians because
now and then one chain carries the shared intercept level far away, and
one such seed must not move the reference. A one-run reference sits
wherever its seed fell, and the 83e0c1a baseline's continuous_nc2 run fell
in its tail, so a dependency that moved the random stream failed that tier
on one stream in five with the posterior unmoved.
`STAN4BART_BENCH_CORES` caps the cores a fit uses; a seeded fit draws one
seed per chain, so the draws do not depend on it.

The file is named for the commit it is recorded on, which the recorder writes
into its manifest. The first recording, 75d7970, is the Stan-era oracle;
83e0c1a is the first from the package's own sampler, one run per tier;
c1198b5 is the first over many seeds; the MANIFEST marks the current one. A
change that moves the posterior on purpose is re-recorded, and its row in
baselines/MANIFEST says why and what the comparison against the previous
baseline read.

`compare-posterior.R` is the gate: it fits each tier at R = 4 test seeds
(its CI seed and 9001 to 9003) and requires, for every summary,
|median of the 4 posterior means - center| <= 4 * spread * sqrt(a + b / S),
with a = 0.2982 the variance of the median of 4 standard normals, b = pi / 2
and S the reference's number of seeds (its median's large-sample variance),
and the median of the 4 posterior sds within [0.80, 1.25] of the
reference's. Under no change each test run is one more draw from the distribution the reference
measured, so the band is that distribution's: one run's MCSE is noisy in its
tails and is reported (with each run's mean, printed for every failure),
not used, and a build that mixes worse gets no wider
band. A one-run baseline (75d7970, 83e0c1a) has no spread and is refused;
the default is the baseline the MANIFEST marks current. Calibration and
power are in baselines/MANIFEST, the c1198b5 row.

    STAN4BART_BENCH_CORES=2 Rscript benchmarks/R/compare-posterior.R compare-all

Recording saves after every tier and merges into an existing outfile, so a
subset can be re-recorded. `rerun-check` is the C0 stability gate: refits
one tier's SAME data at a different MCMC seed and reports every gated
summary's mean shift against k=2 times its sd under no change (the
gate's scale for one run against a multi-seed reference, the two runs'
combined MCSE against a one-run one). With ~100
summaries a handful of ratios in (2, 3) is the expected tail of calibrated
MCSEs, not instability; the verdict line prints the expected exceedance
count.

    Rscript benchmarks/R/record-posterior-baselines.R rerun-check \
      continuous_nc3 4242 benchmarks/baselines/posterior-baselines-<commit>.rds

Gate results at the first recording (2026-07-15): continuous_nc3 at seed
4242 - 94/98 within 2x (expected ~4.5 exceedances, max ratio 2.85);
binary_multilevel at seed 5151 - 53/55 (expected ~2.5, max 2.33). PASS.
At the re-recording (2026-10-11): continuous_nc3 at seed 4242 - 89/98 (max
2.92); binary_multilevel at 5151 - 55/55 (max 1.62); continuous_nc1 at 4444 -
21/23 (max 2.58); continuous_nc2 at 4343 - 38/45 (max 3.02);
weighted_continuous at 4545 - 41/45 (max 3.24). No ratio reaches the
comparison's k = 4; the continuous tiers exceed 2x more often than
calibrated MCSEs would, so read a comparison's 4x band as the gate and not
the 2x count.

## R/compare-rstanarm-shrinkage.R - the shrinkage priors against rstanarm

Fits hs, hs_plus, laplace, lasso and product_normal, and normal as the
control, with the forest's part fixed by `offset_type = "bart"`, so that
stan4bart and rstanarm have one posterior. In 13 cells the scales are read as
written: continuous and binary under logit, one with `QR = TRUE` and one with
weights, some 0. In 11 more, named `-scaled`, they are scaled by the data,
sigma's prior too in 2 of them, and rstanarm is given the scaled numbers by
hand. The script's head states the references that are not a plain rstanarm
fit, the rule and its size.

    Rscript benchmarks/R/compare-rstanarm-shrinkage.R run <outdir>
    Rscript benchmarks/R/compare-rstanarm-shrinkage.R mixing <out.csv>

A run needs no rstanarm: the references, with their data, priors and versions,
are `baselines/shrinkage-reference.rds`. The `record` mode refits them, and needs
rstanarm, its CRAN source and, for hs_plus, a compiler for
`stan/hs_plus.stan`; a new release of rstanarm that changes no density or
default is no reason to.

Run of 2026-12-26 (the first build with the scale from the data, arm64 macOS,
seeds 1 and 2): PASS. 48 fits, all valid; 0 of 1288 differences outside 4
standard errors, the largest 3.6 (lasso) and 2.9 among the scaled cells, and no
repeat was needed. Over the fits R-hat was at most 1.0006 and every effective
size at least 5117 of 40000. With hs's global scale multiplied by the response's
sd as well, and each factor of product_normal by the whole unit, 34 of the 56
differences of hs-scaled and product_normal-scaled at one seed were outside; with
sigma's prior left unscaled, 55 of the 56 of the two sigma cells.

`mixing`, the same day: the constructors' default priors as rstanarm reads them,
with `autoscale = FALSE` (the mode now runs them scaled by the data), 1000 rows, 5
coefficients, 20 groups, the forest fixed, 4 chains of 1000 kept draws, seeds 1
to 4. The effective size is that of the worst coefficient, its range and median
over the seeds; R-hat is the worst of any seed; steps and seconds are medians.
The laptop had other jobs, so read the seconds as rough.

| prior | adapt_delta | steps per draw | effective size of 4000 | R-hat | seconds | effective size per second |
|---|---|---|---|---|---|---|
| normal | 0.8 | 10 | 3653 to 3956 (3738) | 1.005 | 0.8 | 4647 |
| normal | 0.95 | 15 | 5632 to 6028 (5924) | 1.003 | 0.9 | 6282 |
| hs | 0.8 | 23 | 109 to 174 (121) | 1.039 | 1.5 | 81 |
| hs | 0.95 | 62 | 515 to 970 (766) | 1.007 | 3.0 | 253 |
| hs_plus | 0.8 | 26 | 58 to 198 (159) | 1.064 | 1.7 | 89 |
| hs_plus | 0.95 | 63 | 263 to 704 (428) | 1.013 | 3.2 | 132 |
| laplace | 0.8 | 19 | 140 to 819 (603) | 1.029 | 1.2 | 520 |
| laplace | 0.95 | 39 | 420 to 637 (554) | 1.016 | 1.8 | 300 |
| lasso | 0.8 | 19 | 90 to 654 (225) | 1.042 | 1.1 | 191 |
| lasso | 0.95 | 37 | 484 to 1865 (969) | 1.011 | 1.9 | 501 |
| product_normal | 0.8 | 21 | 1593 to 1821 (1714) | 1.004 | 1.2 | 1406 |
| product_normal | 0.95 | 55 | 3519 to 3664 (3588) | 1.004 | 2.4 | 1444 |

laplace's and lasso's rows are of the target that drew each coefficient's variance
beside it. Later the same day that variance was integrated out
(docs/design/walnuts.md, "The shrinkage priors"). In this mode, now with the priors
scaled by the data, on x86 Linux, laplace then had a worst effective size of 3639 to
4245 at 0.8 and 5662 to 6206 at 0.95, at 10 and 14 steps per draw, as normal has,
and lasso 933 to 1379 at 0.8 and 1580 to 3202 at 0.95, at 19 and 29. The four cells
of each and the control were run again against rstanarm, seeds 1 and 2: PASS twice,
0 of 264 and 0 of 272 differences outside 4 standard errors, the largest 2.9 and
2.8.

## R/compare-rstanarm-logit.R - the logit fit's parametric part against rstanarm

Fits the binary_multilevel tier's design under the logit link with the forest
replaced by an offset, by stan4bart at four seeds, and compares each fit with
rstanarm's, recorded once in baselines/logit-reference.rds with its data, priors,
settings and versions. rstanarm was given each column as stan4bart's autoscaled
priors read it, so this is also the check of `decov()`'s reading of a group slope's
predictor against another package.

    Rscript benchmarks/R/compare-rstanarm-logit.R run <outdir>
    Rscript benchmarks/R/compare-rstanarm-logit.R priors
    Rscript benchmarks/R/compare-rstanarm-logit.R record <reference.rds> <rstanarm tarball>

`run` takes about a minute on one core and is a step of gates.yaml's nightly
posterior job. `priors` checks only that stan4bart reads the columns and scales the
coefficients as rstanarm did, takes a second, and is a step of the pull requests'
exactness job. Only `record` needs rstanarm: about 20 minutes on one core and 3 GB.

Run of 2026-12-27 (stan4bart 0abe3d1, dbarts 34b0aa0ac, arm64 macOS, seeds 1 to 4):
PASS, 8 of 8 summaries at each seed, the largest |z| 2.46. Two faults put in, each
stopped by `priors` and, with that check left out, failed by the comparison at each
seed: `decov(autoscale = FALSE)`, 6 of 8 summaries, the largest |z| 88 to 105; the
slope's predictor over its sd but not from its mean, 6 or 7 of 8, 93 to 103.

A correct build fails by chance for under 1% of sets of draws: 64 differences, each
beyond 4 standard errors with probability 6e-5, make 0.4%, and the reference's own
error, common to every run, adds to it. Forty more seeds gave 640 differences of root
mean square 0.98, the largest 3.04. The seeds are fixed, so the same
build on the same kind of machine gives the same verdict every night, and the chance
is taken anew only when the code, the compiler or the machine changes the draws. A
failure then is settled by a run at other seeds.

## R/bench-perf.R - the C0(a) perf baselines (written, not yet run)

Measures wall-clock `R CMD INSTALL --preclean` time, peak sampling RSS, and
per-iteration sampling wall-time (differencing two `iter` values to remove
fixed setup cost) on three of the same reference fits (continuous_nc2,
binary_multilevel, weighted_continuous). NOT YET RUN - needs a quiet
machine, a later grant. Re-run identically at C4 and diff by hand.

    Rscript benchmarks/R/bench-perf.R record benchmarks/baselines/bench-perf-75d7970.csv

## baselines/ - recorded output

`posterior-baselines-<commit>.rds`: `$manifest` (commit, package_state,
date, package/R versions, MCMC control, chain-health thresholds and, from
c1198b5, the format "multi-seed" and the reference seeds) and `$tiers`
(per-tier simulated data, formula shape, CI seed `mcmc_seed`, and the
summary data frame). A multi-seed tier holds `ref_seeds`, a summary with
center/spread/mean/se/sd/sd_seeds/mcse_median/n_seeds per gated quantity,
and `per_seed`, each seed's summarize_fit() rows with the seed and its
healthy-chain count.
A one-run tier (75d7970, 83e0c1a) holds the healthy-chain mask and a summary
with mean/sd/mcse/mcse_bm/mcse_bc. See baselines/MANIFEST for provenance.

## mixing-group-sd.R - the dbarts group-sd bar

dbarts 1.0-0 retired its own grouped random-intercept fit on the condition
that this package's random-intercept standard deviation mixes to lag-one
autocorrelation below 0.8 and an effective sample size of at least 100 per
1000 kept draws. This script measures that, on four grouped designs at three
seeds each, at the package defaults, reporting the BART-side residual sd and
one fixed effect alongside for contrast. It needs no baseline file and runs
in well under a minute.

    Rscript benchmarks/mixing-group-sd.R

The result is written up in `docs/mixing-group-sd.md`: the bar is met on every
seed in three of the four designs, the one it was set on among them. The fourth,
`weak_signal`, misses the effective sample size on about half of all seeds, so a
FAIL there is no news by itself; judge a change by many seeds of it.

## R/mvbart-prior-study.R - the study of mvbart's covariance prior

Fits four arms to the same simulated data sets, paired by replicate: mvbart's
prior, the inverse-Wishart it was first built with, an inverse-Wishart giving
each variance bart()'s prior, and separate bart() fits. The two older priors
run through a copy of mvbart's loop; `check` shows the copy reproduces
mvbart() bit for bit under the shipped prior on three seeds and two cells, and
the calibrated arm reproduces mvbart(prior = inv_wishart())
on two seeds at 2 and 3 outcomes; the first-built prior is in the harness
alone. 22 cells: Esser et al.'s Friedman #1, their
cost-effectiveness design on the IHDP covariates, and the project's own probe
of where the priors part. Never on the shared laptop; see
docs/plans/stan4bart-mvbart-shape.md, Study.

    Rscript benchmarks/R/mvbart-prior-study.R check
    Rscript benchmarks/R/mvbart-prior-study.R run all 1 10 <outdir> 4   # pilot
    Rscript benchmarks/R/mvbart-prior-study.R summarize <outdir>
