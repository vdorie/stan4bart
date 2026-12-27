# Mixing of the group standard deviation

dbarts 1.0-0 removes its own grouped random-intercept fit and points users at
this package instead. The condition attached to that removal is a bar on the
chain for the random-intercept standard deviation - the group spread, the
parameter dbarts called tau: its lag-one autocorrelation must be below 0.8 and
its effective sample size at least 100 per 1000 kept draws. This note records
where stan4bart stands against that bar. The script is
`benchmarks/mixing-group-sd.R`; it runs in well under a minute and reproduces
everything below.

Four designs, each n = 2000, all gaussian, with a Friedman mean function for the
BART part, one linear fixed effect with coefficient 2, group intercepts drawn
from a normal, and residual standard deviation 1. `bar_reference` is the design
the bar was set on: twenty groups of a hundred, true group sd 1. `many_small` is
fifty groups of forty, `few_large` five groups of four hundred, and
`weak_signal` twenty groups of a hundred with a true group sd of 0.2 - the
corner where dbarts's own review of this parameter found mixing worst. Three
seeds per design, each seed driving both the simulated data and the sampler.
The posterior means track the truth in every fit - the residual standard
deviation within two percent of 1, the fixed effect within six percent of
2, and the group sd within its posterior uncertainty - so what follows is about
mixing and not about a fit going wrong.

Every fit uses the package defaults: four chains, iter 2000 with warmup at half
of that, so 1000 warmup and 1000 kept draws per chain and 4000 kept draws in
all, with `bart_args` and the parametric arguments untouched. The one argument set away from
its default is `cores`, raised to four, which divides the same chains across
processes and changes wall time only. Effective sample size and R-hat are
computed in the script rather than taken from a dependency: the multi-chain
autocorrelation estimator with Geyer's initial positive and monotone sequences,
and split R-hat, both on half-chains. On autoregressive test chains they
reproduce the standard split implementations to within half a percent.
Lag-one autocorrelation is the mean over the four chains.

The table describes the build that carries the random-effect scale's ridge move,
which is on by default: once per sweep the scale of each grouping factor is
drawn by an exact slice move along the curve that rescales it and divides that
factor's standardized effects by the same amount, leaving the linear predictor
and the likelihood untouched. That move is what changed the verdict below, and
it is what the group sd's mixing now rests on; its derivation and its own
acceptance bar are in `docs/design/re-scale-and-grouped-cost.md`. The level the
forest shares with the group intercepts is drawn by an exact move too
(`docs/plans/re-scale-mixing.md`). The figures are of stan4bart 0abe3d1 with dbarts
34b0aa0ac, on arm64 macOS, 2026-12-27. The earlier
figures this note carried, on a build without the move, are in
`docs/plans/re-scale-mixing.md`, which also records that the WALNUTS refresh
before it moved every draw and none of the verdicts.

| case | seed | group sd lag-1 | group sd ESS/1000 | group sd R-hat | sigma lag-1 | sigma ESS/1000 | fixed effect lag-1 | fixed effect ESS/1000 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| bar_reference | 20260913 | 0.08 | 644 | 1.00 | 0.49 | 20 | 0.36 | 16 |
| bar_reference | 20260914 | 0.10 | 757 | 1.00 | 0.60 | 35 | 0.48 | 25 |
| bar_reference | 20260915 | 0.09 | 771 | 1.00 | 0.53 | 8 | 0.41 | 5 |
| many_small | 20260913 | 0.05 | 891 | 1.00 | 0.28 | 17 | 0.17 | 11 |
| many_small | 20260914 | 0.07 | 762 | 1.01 | 0.43 | 25 | 0.33 | 4 |
| many_small | 20260915 | 0.07 | 799 | 1.00 | 0.36 | 84 | 0.24 | 12 |
| few_large | 20260913 | 0.34 | 469 | 1.00 | 0.63 | 9 | 0.56 | 14 |
| few_large | 20260914 | 0.21 | 615 | 1.00 | 0.78 | 7 | 0.68 | 12 |
| few_large | 20260915 | 0.31 | 508 | 1.00 | 0.66 | 31 | 0.56 | 70 |
| weak_signal | 20260913 | 0.19 | 18 | 1.05 | 0.14 | 4 | 0.11 | 5 |
| weak_signal | 20260914 | 0.21 | 334 | 1.01 | 0.20 | 18 | 0.10 | 12 |
| weak_signal | 20260915 | 0.23 | 23 | 1.03 | 0.22 | 42 | 0.15 | 12 |

## The verdict

The bar is met on every seed in three of the four designs, `bar_reference`, the
one it was written against, among them: lag-one at most 0.34 against a ceiling of
0.8, and 469 to 891 effective draws per thousand against a floor of 100. The
lag-one half is met by every fit. `weak_signal` misses the effective-sample-size
floor on two seeds of three, at 18 and 23 per thousand.

That miss is not new and is not chance at these seeds. Over 60 further seeds of
`weak_signal`, 1 to 60, each again for the data and the sampler, 32 fits are
under the floor (53 percent, 95 percent interval 40 to 66), with quartiles of 29,
63 and 314 per thousand. The build that first carried the ridge move (9d26d53,
with dbarts 0b522a9cd) has 38 of the same 60 under it, with quartiles of 23, 51
and 209, so the design has not come to mix worse (Wilcoxon's test on the paired
logs, p = 0.23). At a rate near one half, which of the three seeds miss changes
with the platform and with any change of the draws, and all three pass about one
time in ten.

The slow part is the forest's. With the forest replaced by the true mean function
(`offset_type = "bart"`), the group sd has 636 to 824 effective draws per thousand
over seeds 1 to 20 of the same design. The reading of this, not measured further:
chains whose forests fit the noise differently see different group means, whose
standard error here is 0.1, which counts against a group sd of 0.2 and hardly
against one of 1. A change to the parametric block cannot mend that.

The prior is the package's default, under which the group sd of `(1 | g)` over the
residual sd is Gamma(1, 1), exponential with mean 1. Reading a group slope's
predictor in standard deviations, the default since December 2026, changes no term
without a slope: the draws of `weak_signal` at the three seeds are the same to the
bit before and after it.

Read the two halves of the bar with different weight. The lag-one column is stable.
The effective sample size of `weak_signal` moves by a factor of ten between seeds,
so judge a change by many seeds of it and not by the script's three.

The group sd is no longer the hard parameter. Across the three designs with a
group sd of 1 its lag-one sits at 0.05 to 0.34, while the residual standard
deviation runs 0.28 to 0.78 and the fixed effect 0.17 to 0.68, and the two that mix
worst are the two that pay the BART-versus-parametric alternation rather than the
parametric block's own geometry. Their effective sample sizes are depressed by
disagreement between chains and a longer run repairs them. The script's `bias`
mode, which fits each design and seed twice on the same data and the same MCMC
seed with the ridge move off and on, finds all 36 posterior-mean differences within
twice their combined Monte Carlo error: the mixing is not bought with bias.

## What remains, and the remedies not taken

What is left is the two-block alternation, not the parametric block. The group
sd's own conditional is drawn exactly, and so is the level the forest shares with
the group intercepts, which was the sharpest case; the residual standard deviation,
the fixed effect and, where it is small, the group sd still wait on the forest's
fit, and no move inside the parametric block crosses that.

dbarts's own work on this parameter left two candidates on the table, both
recorded in its `docs/design/retire-grouped-random-effects.md` and
`docs/plans/tau-slice-review.md`; neither is needed now for the quantity the bar
names. The first is an interweaving move, alternating the centered draw of the
group effects with an ancillary one in which the effects are rescaled by the
group sd, which measured roughly an elevenfold drop in autocorrelation on the
isolated pair of the group sd and its effects - the same pair the ridge move
now draws in closed form, and at no wall-time cost. The second is the fallback
dbarts named when the bar was set: an R-level grouped intercept that draws the
group effects and their spread itself and drives a plain dbarts sampler through
`setOffset` each sweep, which buys the conjugate draw whose lag-one dbarts
measured at 0.14 to 0.15, but gives up everything this package's formula
interface offers beyond a single random intercept - slopes, crossed and nested
factors - and puts the sampler's inner loop back in R.
