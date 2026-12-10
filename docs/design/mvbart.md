# mvbart: correlated continuous outcomes, one forest each

Status: proposal, 2026-12-03. Rulings: dbarts dec-B863 (mvbart ships in 0.0-14 once its shape is settled),
dec-B865 (the prior below), dec-B897 (that default kept, the calibrated inverse-Wishart an option), dec-B866
(the name stays mvbart), dec-B867 (rows with a missing predictor are kept). Plan: docs/plans/stan4bart-mvbart-shape.md. Background: dbarts docs/design/correlated-outcomes.md,
section (B), and its July landing note, which built the composition this note keeps.

## The model

For q >= 2 continuous outcomes sharing one predictor set,

    y_ik = f_k(x_i) + e_ik,   e_i = (e_i1, ..., e_iq) ~ N_q(0, Sigma),

each f_k a sum of trees of its own. The outcomes do not share trees; they are tied only through Sigma. This is
the seemingly unrelated BART (suBART) of Esser, Maia et al. (2025, Annals of Applied Statistics; arXiv
2404.02228v3) for continuous outcomes, and the model of Chakraborty (2016, Handbook of Statistics 35), which
this project has not read. In the BART literature "multivariate BART" more often names a model whose outcomes
share trees with a vector in each leaf (Um et al. 2023; McJames et al. 2024). If that model comes to this
package it comes as an argument of mvbart, today's model the default (dec-B866); nothing of it is built.

## The sampler

Unchanged from the July build. Conditional on the other outcomes' current residuals, outcome k's step is an
ordinary univariate BART step with a per-row offset and a scalar variance (Esser et al., equation 11):

    y_ik | . ~ N(f_k(x_i) + m_ik, v_k),  m_ik = Sigma_{k,-k} Sigma_{-k,-k}^-1 e_{i,-k},
    v_k = Sigma_kk - Sigma_{k,-k} Sigma_{-k,-k}^-1 Sigma_{-k,k}.

Each outcome has its own dbarts sampler with `family = gaussian(sigma = fixed())`; every sweep sets
`setOffset(m_k)` and `setSigma(sqrt(v_k))` (an sd; `fixed()` takes a variance) and runs one sweep. Then the
covariance block below is drawn from the structural residuals E. The response handed to each sampler never
moves, so its creation-time scale stays anchored; `mMax` keeps recording the offset's reach.

## The prior on Sigma

As built, Sigma had an inverse-Wishart prior with q + 2 degrees of freedom and mean the diagonal of the
outcomes' marginal variances. That puts each noise variance's prior around the outcome's total variance, as if
the trees explained nothing, with 80 percent probability below it, and ties the variances to the correlations.
Alvarez, Niemi and Simpson (2014; read) show that an inverse-Wishart prior whose scale is large against the true
variance biases the variance up and the correlation toward 0, still at 250 rows. Here that happens when the
predictors explain most of an outcome: in a laptop probe at 140 rows, 99 percent explained and true correlation
0.7, full fits read the correlation as 0.12 and 0.21 (two seeds) and each sd at 1.5 to 1.9 times its truth.

The prior now is Huang and Wand's (2013, Bayesian Analysis 8(2); read, section 4), as Esser et al. use it
(their equations 7 to 9), with nu = 2:

    Sigma | a ~ IW(nu + q - 1, 2 nu diag(1/a_1, ..., 1/a_q)),   a_k ~ IG(1/2, 1/A_k^2),

where IW(kappa, B) has density proportional to |Sigma|^-(kappa+q+1)/2 exp(-tr(B Sigma^-1)/2). Marginally each sd
is half-t(nu, A_k) and, at nu = 2, each correlation is uniform on (-1, 1) (Huang and Wand, Properties 2 and 4;
Esser et al., equation 8). The full conditionals (Huang and Wand section 4.1; Esser et al., equations 13 and 14):

    Sigma | E, a ~ IW(nu + q - 1 + n, 2 nu diag(1/a) + E'E),
    a_k | Sigma ~ IG((nu + q)/2, nu (Sigma^-1)_kk + 1/A_k^2).

Calibration follows BART: A_k is set so that P(sd_k < sigest_k) = 0.9 under the half-t, which has the closed
form A_k = sigest_k / qt(0.95, nu) (Esser et al. solve their equation 9 numerically; the closed form is the
same equation, and their package's `phalft` computes the same probability). sigest_k is dbarts's own estimate
for outcome k on the rows the fit keeps, read once before the chains from
`dbartsSpec(data = dbartsData(...))$data@sigma`, the route that matches bart() with missing predictors (a
sampler's own `data@sigma` holds its fixed value instead). Where the regression leaves no residual degrees of
freedom dbarts falls back to the outcome's sd; mvbart records that per outcome in `fit$prior` and says so in
its help, as bart() records `sigest.fallback`. Esser et al. use the LASSO there; dbarts's rule is kept so that
one outcome reads as bart() reads it. The calibration is equivariant under rescaling an outcome, so calibrating
on the original scale equals calibrating on dbarts's internal [-0.5, 0.5] scale.

Nothing here is the project's own construction, so no proof note is owed (dec-B591). The choices that are ours:
nu = 2 (the paper's recommendation; their package defaults to 3, which gives the as-built correlation prior,
density proportional to (1 - rho^2)^(1/2)); the 0.9 quantile (bart()'s and their package's; the paper's text
gives 0.95 as an example); and dbarts's sigest rule.

What it costs a user: one more small draw per sweep (q inverse-gamma variates), nothing measurable. What moves:
every mvbart posterior, most where the trees explain nearly all of an outcome. The same probe as above read the
correlation as 0.53 and 0.56 and each sd at 0.95 to 1.12 times its truth; the outcomes' means were as accurate
as before, but their 95 percent intervals covered 78 to 94 percent of test points, against 92 to 99 as built and
63 to 98 for separate bart() fits. Two seeds of one setting show the direction, not the size; the study in the
plan measures it, and its report reaches the maintainer before the merge.

The exact check of this block: run with no rows, the Sigma-and-a update must keep the prior, each
P(sd_k < sigest_k) at 0.9 and each correlation uniform. That checks the stationary distribution against the
published marginals, not against a re-derivation of the conditionals, and holding a_k fixed fails it.

### The calibrated inverse-Wishart, an option (dec-B897)

The study (200 data sets per setting, 22 settings; two referees) found the inverse-Wishart that gives each
variance bart()'s prior better than the half-t on the means and the correlation's coverage, and worse where the
predictors explain about 99 percent of each outcome. With no published work behind it the default stays the
half-t, which Esser et al. argue for, and the inverse-Wishart is selectable as `prior = inv_wishart()` (the default
spelled `half_t()`, constructors read inside the argument as stan4bart's priors are; dec-B899), the help recommending
it from our simulations:

    Sigma ~ IW(nu + q - 1, diag(sigest_1^2, ..., sigest_q^2) qchisq(1 - quant, nu)),   nu = 3 by default,

so each variance is scaled inverse chi-square with nu degrees of freedom and P(sd_k < sigest_k) = quant, bart()'s
sigdf and sigquant, and at q = 1 it is bart()'s prior (dbarts computes its scale from 1 - quant too). Each
correlation has density proportional to (1 - r^2)^((nu - 2)/2) (Barnard, McCulloch and Meng 2000, eq. 7). Its
conditional is IW(nu + q - 1 + n, S + E'E), with no auxiliary scales. It starts from (E'E + S) / (n + nu + q - 1)
after the uncoupled sweep, as the study's harness did, where the half-t starts from a draw; its exact check is
the same no-rows run, each draw independent.

## Rows, trees and methods

- Rows: `na.action = dbarts::na.keepPredictors` (dec-B867), passed to the model frame explicitly; a row missing a
  predictor is kept and its missing value modeled by each outcome's trees, a row missing any outcome is dropped
  and recorded as "exclude", so `fitted` and `residuals` return one row per input row. Test and new rows follow
  dbarts's rule: a missing value in a column that had missing values in training is predicted, one in a column
  that had none is refused unless `na.action` drops the row.
- Trees: kept only under `bart_args = list(keepTrees = TRUE)`, as in bart() and stan4bart(). Every sweep is
  `run(0, 1)`; the shared control turns `keepTrees` on, sized to `n.samples`, at the first sampling sweep, as
  bart()'s `runWithBurnIn` does, so burn-in draws are not stored and do not move. The fit then keeps its q x
  n.chains samplers with their states stored, so a reloaded fit predicts.
- `predict`, `fitted`, `extract`, `residuals`: results are observations x outcomes x draws, as stan4bart's
  methods put observations first and draws last and as an `mlm`'s fitted values are observations x outcomes.
  The predictive draw ("ppd") is one joint N_q(0, Sigma) draw per posterior draw and row. Summaries average last:
  the posterior mean correlation is the mean of each draw's correlation.

## References

- Esser, Maia, Parnell, Bosmans, van Dongen, Klausch, Murphy (2025). Seemingly unrelated Bayesian additive
  regression trees for cost-effectiveness analyses in healthcare. Annals of Applied Statistics; arXiv
  2404.02228v3.
- Barnard, McCulloch, Meng (2000). Modeling covariance matrices in terms of standard deviations and
  correlations, with application to shrinkage. Statistica Sinica 10, 1281-1311.
- Huang, Wand (2013). Simple marginally noninformative prior distributions for covariance matrices. Bayesian
  Analysis 8(2), 439-452, doi:10.1214/13-BA815.
- Alvarez, Niemi, Simpson (2014). Bayesian inference for a covariance matrix. Annual Conference on Applied
  Statistics in Agriculture, 71-82; arXiv 1408.4050.
- Chakraborty (2016). Bayesian additive regression tree for seemingly unrelated regression with automatic tree
  selection. Handbook of Statistics 35, 229-251, doi:10.1016/bs.host.2016.07.007 (not read).
- Um, Linero, Sinha, Bandyopadhyay (2023). Bayesian additive regression trees for multivariate skewed
  responses. Statistics in Medicine 42(3), 246-263 (cited through Esser et al.).
