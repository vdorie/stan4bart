# Group slopes that do not depend on a predictor's unit or its zero

rng: posterior-changing for a group term with a numeric predictor, unless its only
values are 0 and 1; bitwise as before for every other term, and for all under
`decov(autoscale = FALSE)`.

**The fault.** `decov` has one scale for a term, times the residual sd. In
`(1 + x | g)` it is the size of the intercepts' sd and of the slopes' sd both, so the
prior of the slopes depends on the unit of `x`, and that of the intercepts, the
groups' levels at `x = 0`, on its zero. For a calendar year the intercepts are the
levels in year 0, with a sd over 100 that the prior forbids, and the slopes are
shrunk to nothing. In chains on dollars the intercepts were lost.

**The rule** (`group_column_units`). Each column of a term's design is read by the prior
as

| column | read as |
|---|---|
| intercept; a factor's, logical's or character's coding, under any contrasts | itself |
| a number, alone or in an interaction | from its mean, over one sd |
| the same with two values | 0 and 1 |
| the same with one value | over that value |

The mean and sd are over every row kept, those of weight 0 with them, as for the fixed
slopes. A column is moved to its mean (or its lower value) only where the columns left
in place hold a constant: an intercept, or a factor's indicators. Elsewhere the move
would change the model, and the column is divided alone. Two values are read as 0 and 1,
not over the sd as the fixed slopes are, so that a 0/1 treatment keeps its prior:
dividing by the sd would double the prior sd of its effect. Whether a column is a number
is read from the term's variables, since contr.sum and contr.poly codings cannot be told
from numbers by their values.

**Why one sd.** Others who scale the predictor of a group slope divide it by one sd:
Bambi, rstanarm's `lkj`, which takes two values by their difference as here, and the
R2D2M2 prior of Aguilar and Buerkner. So does our `prior`, for the average slopes. The
cost is a wide prior where the slopes are small for a change of one sd. A predictor
uniform on 0 to 1 has an sd of 0.29, so the prior of its slopes is 3.5 times as wide as
in raw units, and in two simulated problems of 80 rows, 200 data sets each, the error of
the groups' slopes was 18 percent larger. A user who knows the size of the slopes writes
a smaller `scale`, or the prior in raw units.

**The engine.** The data list carries a square matrix `A` for each block, with the
design the prior reads being `R A`. Then `b_level = A T z`, and `b` and `theta_L` leave
the target in the user's units, so nothing downstream converts: the stored rows, warmup
summaries, traces, callbacks and predictions. With `M = A T` the adjoints are
`g_M = sum_j g_b z'`, `g_T = A' g_M` and `g_z = M' g_b`. The level move's direction `v`
solves `R A v = 1`, and its change of `z` is `T^-1 v` as before. An `A` of the identity
leaves each product exact, and so the draws to the bit. `A` is not folded into the sds
inside `T`: at three or more columns the onion construction, kept as rstanarm has it,
uses the second column's sd in the third row.

**The first fits.** `bart_range_route` and `binary_start` give lme4 `Z` times the maps
(`standard_reTrms`). On a raw year lme4's optimizer ends at a wrong optimum, and the
forest's range would move with the unit. Under `autoscale = FALSE` they read the
columns as written.

**As written.** `autoscale` is the argument of `normal()` and of rstanarm's `lkj()`; one
value for each term lets one be literal beside others that are not. A written
`decov(scale = 2)` with no `autoscale` is per sd. `autoscale = FALSE` is for a user who
means it, so no warning speaks of units there. A `decov()` list with no `autoscale`,
which rstanarm's own function makes, is read as rstanarm reads it, as written; it says
nothing of scaling, so `warn_units_as_written` speaks there, as it does for the fixed
predictors of sd under 0.001 that a `prior` with a written scale and no `autoscale`
reads in their units. It stands in for lme4's advice to rescale.

**What a fit shows.** `print()` and `summary()` give each term's prior as the call that
makes it, and each predictor as that prior read it. `fit$prior_covariance` holds the
list, with the values taken off and divided by.

**Not mended.** `(0 + x | g)` and `(x || g)` still depend on the zero of `x`, as the
model itself does. In `year * tr` the effect of `tr` is the effect in year 0. One wild
value sets the sd of its column.

**Gates.** test-49-group-scale.R: the rule column by column, and the level's direction; `x`, `1000 x` and
`2020 + 5 x` to 1e-7 in every reading where `bart_range` is given, and to 1e-3 under the
default, where lme4's optimizer ends about 1e-7 apart from one unit to another and the
chains grow it; `1024 x` to the bit for a binary response; unmoved terms; the first fit
on a year. test-17-gradient.R, part (f): finite differences,
the moves and the stored row under centering maps. test-reproducibility.R pins the draws
under `autoscale = FALSE` that were there before the change. Nightly,
benchmarks/R/compare-rstanarm-logit.R: a logit fit with the forest known, against
the recorded fit of rstanarm given the column less its mean and over its sd; its
prior check alone, at each pull request.
